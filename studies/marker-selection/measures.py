"""Tests of selection after cell annotation. Independent unit is the person."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from read_inputs import PROJECT, require, chicago, uk

MAIN = ("pass_I", "pass_E", "ratio_shift")
DESCRIPTIVE = ("author_log_ratio", "kept_log_ratio", "calls_log_ratio")
PAIRS = ("score_I", "score_E", "target_I", "target_E", "score_up_I", "score_up_E",
         "score_down_I", "score_down_E", "mean_depth_I", "mean_depth_E")
PRIMARY = MAIN + PAIRS[:2]
OPTIONS = ("base", "one", "three", "no_qc", "after_qc", "minimum20", "source_only", "depth_matched")
CLASSES = ("I", "E")
ATLAS = ("UK", "Chicago")


def interval(b, se, n):
    if n < 20 or not np.isfinite(se) or se <= 1e-12:
        return {}
    radius = se * stats.t.ppf(.975, n - 1)
    return dict(estimate=b, se=se, lo=b-radius, hi=b+radius, p=2 * stats.t.sf(abs(b / se), n - 1))


def less_than_log(a, b):
    """Finite ratio for sparse strata, with half a count on both sides."""
    return np.log2((a + 0.5) / (b + 0.5))


def weight_groups(use, depth, passed, bins):
    a = use & passed
    b = use & ~passed
    if not bins:
        return a.astype(float), b.astype(float)
    require(use.sum() > 0, "Empty stratum")
    edges = np.quantile(depth[use], np.arange(1, bins)/bins)
    ix = np.searchsorted(edges, depth, side="right")
    k, m = [np.bincount(ix[mask], minlength=bins) for mask in (a, b)]
    common = np.minimum(k, m)
    result = []
    for z, counts in ((a, k), (b, m)):
        weights = np.zeros(len(z), dtype=float)
        weights[z] = common[ix[z]] / counts[ix[z]]
        np.testing.assert_allclose(np.bincount(ix, weights, minlength=bins), common, atol=1e-8)
        result.append(weights)
    return result


def compare(x, depth, weights, arms):
    def one(w):
        y = np.einsum("i,ij->j", w, x, dtype=np.float64)
        total = np.dot(w, depth)
        z = np.log2(0.5 + 1.e6*y[7:]/total)
        up, down = z[:arms[0]].mean(), z[arms[0]:].mean()
        return np.array([up-down, less_than_log(y[0], y[1]), up, down, np.log2(total / w.sum())])
    if min(w.sum() for w in weights) < 19.999999:
        return {}
    outcomes = one(weights[0]) - one(weights[1])
    require(np.isfinite(outcomes).all(), "Undefined RNA score")
    return dict(zip(["score", "target", "score_up", "score_down", "mean_depth"], outcomes, strict=True))


def classify(y, depth, features, mode):
    cutoff = {"one": 1, "three": 3}.get(mode, 2)
    ok = (depth >= 1000) & (features >= 500)
    base = ok if mode == "after_qc" else np.ones(len(y), bool)
    visible = np.ones(len(y), bool) if mode == "no_qc" else ok
    ga = np.sum(y[:, 2:5], axis=1, dtype=np.int64)
    gl = np.sum(y[:, 5:7], axis=1, dtype=np.int64)
    called = {"I": visible & (ga >= cutoff) & (gl == 0), "E": visible & (gl >= cutoff) & (ga == 0)}
    require(not (called["I"] & called["E"]).any(), "Contradictory calls")
    return base, called


def aggregate(meta, y, arms, mode):
    depth = meta.umi.to_numpy(dtype=float)
    labels = meta["alternative" if mode == "alternate" else "label"].to_numpy()
    base, called = classify(y, depth, meta.features.to_numpy(), mode)
    groups = []
    for (who, region), ix in meta.groupby(["who", "region"], sort=True, observed=True).indices.items():
        first = meta.iloc[ix[0]]
        row = dict(who=who, region=region, group=first.group, sex=first.sex, delay=first.delay, age=first.age,
                   multi=float(meta.multi.to_numpy()[ix][base[ix]].mean()) if base[ix].any() else np.nan)
        d = depth[ix]
        for c in CLASSES:
            use = base[ix] & (labels[ix] == c)
            passes = called[c][ix]
            n = int(use.sum())
            same = int((passes & use).sum())
            row.update({"n_" + c: n, "kept_" + c: same, "calls_" + c: int(passes.sum()),
                        "depth_" + c: d[use].mean() if n else np.nan,
                        "pass_" + c: 100.0 * same / n if n else np.nan})
            if same >= 20 and n - same >= 20:
                nw = weight_groups(use, d, passes, 4 if mode == "depth_matched" else 0)
                changes = compare(y[ix], d, nw, arms)
                row.update({name + "_" + c: val for name, val in changes.items()})
        groups.append(row)
    result = pd.DataFrame(groups)
    for count, name in zip(("n", "kept", "calls"), DESCRIPTIVE, strict=True):
        result[name] = less_than_log(result[count + "_I"], result[count + "_E"])
    result["ratio_shift"] = result.kept_log_ratio - result.author_log_ratio
    for name in PAIRS:
        if name not in result:
            result[name] = np.nan
    return result


def design(d, source, minimal):
    cols = [np.ones(len(d)), *pd.get_dummies(d.region, drop_first=True, dtype=float).to_numpy().T]
    if source == "Chicago":
        cols.append(d.group.eq("earlyAD").to_numpy(float))
    if not minimal:
        cols.extend([d.age.to_numpy(float), d.delay.to_numpy(float),
                     *pd.get_dummies(d.sex, drop_first=True, dtype=float).to_numpy().T])
        for pop in CLASSES:
            cols.extend([np.log(d["n_" + pop].to_numpy(float)), np.log(d["depth_" + pop].to_numpy(float))])
        if source == "Chicago":
            cols.append(d.multi.to_numpy(float))
    a = np.column_stack(cols)
    # Centre and scale nonconstant nuisance terms before projection.
    for j in range(1, a.shape[1]):
        a[:, j] -= a[:, j].mean()
        s = np.linalg.norm(a[:, j])
        if s > 1e-10:
            a[:, j] *= np.sqrt(len(a))/s
        else:
            a[:, j] = 0.
    return a


def jackknife(d, source, minimal, fields):
    indexes, people = pd.factorize(d.who)
    case, control = ("AD", "CNTRL") if source == "UK" else ("lateAD", "nonAD")
    n = len(people)
    counts = dict(people=n, rows=len(d), cases=d.loc[d.group == case, "who"].nunique(),
                  controls=d.loc[d.group == control, "who"].nunique())
    if n < 20 or min(counts["cases"], counts["controls"]) < 5:
        return {key: counts.copy() for key in fields}
    nuisance = design(d, source, minimal)
    a = d.group.eq(case).to_numpy(float)
    y = d[list(fields)].to_numpy(float)
    root = 1.0 / np.sqrt(np.bincount(indexes)[indexes])
    effects = []
    for missing in range(-1, n):
        subset = indexes != missing
        w = root[subset]
        x = w * a[subset]
        z = w[:, None] * nuisance[subset]
        x_res = x - z @ np.linalg.lstsq(z, x, rcond=1e-12)[0]
        den = np.dot(x_res, x_res)
        if den < 1e-10 or len(x) <= np.linalg.matrix_rank(z) + 1:
            return {key: counts.copy() for key in fields}
        effects.append((x_res * w) @ y[subset] / den)
        if missing == -1:
            direct = np.linalg.lstsq(np.c_[z, x], w[:, None] * y[subset], rcond=1e-12)[0][-1]
            np.testing.assert_allclose(direct, effects[-1], rtol=2e-8, atol=1e-8)
    full = effects[0]
    loo = np.array(effects[1:])
    se = np.sqrt((n-1)/n * np.sum((loo - loo.mean(axis=0))**2, axis=0))
    return {f: {**counts, **interval(full[j], se[j], n), "loo_min": loo[:, j].min(), "loo_max": loo[:, j].max()}
            for j, f in enumerate(fields)}


def describe(source, mode, d):
    rows = []
    for g, u in d.groupby("group"):
        for cell in CLASSES:
            n, k, called = (int(u[v + "_" + cell].sum()) for v in ("n", "kept", "calls"))
            rows.append(dict(source=source, mode=mode, diagnosis=g, population=cell, people=u.who.nunique(),
                             strata=len(u), labelled=n, selected=called, both=k,
                             retained=k/n if n else np.nan, agreement=k/called if called else np.nan))
    return rows


def run(meta, matrix, arms, source):
    out, support = [], []
    for mode in (*OPTIONS, *(("alternate",) if source == "UK" else ())):
        print(source, mode, flush=True)
        a = aggregate(meta, matrix, arms, mode)
        support.extend(describe(source, mode, a))
        if mode != "depth_matched":
            minimum = 20 if mode == "minimum20" else 50
            use = a[(a.n_I >= minimum) & (a.n_E >= minimum)].copy()
            if mode != "source_only":
                use = use.dropna(subset=["age", "sex", "delay", "multi", "depth_I", "depth_E"])
            result = jackknife(use, source, mode == "source_only", (*MAIN, *DESCRIPTIVE))
            for key, row in result.items():
                out.append(dict(source=source, mode=mode, measure=key, **row))
        if mode not in ("minimum20", "source_only"):
            for name in PAIRS:
                series = a.dropna(subset=[name])
                avg = series.groupby("who", observed=True)[name].mean()
                n = len(avg)
                stats0 = interval(avg.mean(), avg.std(ddof=1) / np.sqrt(n), n) if n >= 20 else {}
                out.append(dict(source=source, mode=mode, measure=name, people=n, rows=len(series),
                                positive=int((avg > 0).sum()), **stats0))
    return pd.DataFrame(out), pd.DataFrame(support)


def save(out, tag, frame):
    require(not {"who", "region", "line", "pid", "individual", "group"} & set(frame.columns), "Aggregate output only")
    out.mkdir(exist_ok=True, parents=True)
    file = out / ("r90_marker_" + tag + ".tsv")
    body = frame.to_csv(index=False, sep="\t", lineterminator="\n", na_rep="NA", float_format="%.11g").encode()
    if file.exists():
        require(file.read_bytes() == body, "Existing output differs. Use a fresh directory.")
    else:
        with file.open("xb") as f:
            f.write(body)
    print(file.name, len(frame), hashlib.sha256(body).hexdigest(), flush=True)


def combine(sets, out):
    frames, cov = zip(*sets)
    tests = pd.concat(frames, ignore_index=True)
    keep = tests["mode"].eq("base") & tests.measure.isin(PRIMARY)
    first = tests.loc[keep].copy()
    require(len(first) == 10 and not first.duplicated(["source", "measure"]).any(), "Primary family")
    ps = first.p.fillna(1.).to_numpy()
    order = np.argsort(ps)
    first["holm10"] = np.minimum(1, np.maximum.accumulate(ps[order] * np.arange(10, 0, -1)))[np.argsort(order)]
    save(out, "primary", first)
    save(out, "checks", tests)
    save(out, "support", pd.concat(cov, ignore_index=True))
    print(first[["source", "measure", "people", "estimate", "p", "holm10"]].round(5).to_string(index=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--uk", type=Path, required=True, help="Cache prepared by uk_inputs.py")
    parser.add_argument("--liu", type=Path, required=True, help="Local copy of the public, processed snRNA h5ad")
    parser.add_argument("--out", type=Path, default=PROJECT / "results/selection")
    args = parser.parse_args()
    require(not any(p.resolve().is_relative_to(PROJECT) for p in (args.uk, args.liu)), "Keep inputs outside checkout")
    combine([run(*reader(path), source) for reader, source, path in
             [(uk, "UK", args.uk), (chicago, "Chicago", args.liu)]], args.out)
