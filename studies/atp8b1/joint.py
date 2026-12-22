"""Joint fit of two neighbouring accessibility peaks in two human cortex studies."""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from read_peaks import GENES, PROJECT, chicago, prefrontal, require

MAIN = ("A", "B", "A_minus_B")
TYPES = ("ExN L2/3 IT", "ExN L3/5 IT", "ExN L6 CT / L6B")
SENSITIVITIES = ("quadratic", "remove_peaks", "local", "continuous", "interaction")


def regressions(t, gene="ATP8B1", mode="base", universe=None):
    """Residual cross-products per person. Every deletion refits all slopes."""
    a, b = [t[k].to_numpy(dtype=float) for k in ("A", "B")]
    z = t[gene].to_numpy(float)
    y = (z > 0).astype(float)
    m = t.umi.to_numpy(float)
    peaks = t.peaks.to_numpy(float)
    if mode == "remove_peaks":
        peaks = peaks - a - b
    adjust = np.column_stack([m-z, t.features.to_numpy(float)-y, t.fragments.to_numpy(float), peaks])
    require(np.isfinite(adjust).all() and adjust.min() > 0, "Depth for log adjustment")
    adjust = np.log10(adjust)
    if mode == "quadratic":
        adjust = np.column_stack([adjust, adjust**2])
    if mode == "local":
        adjust = np.column_stack([adjust, t.near.to_numpy(float)])
    if mode == "continuous":
        y = np.log2(1 + 10000*z/m) / 100
    columns = [a, b]
    if mode == "interaction":
        columns.append(a*b)
    design = np.column_stack([*columns, y, adjust])
    strata, unique = pd.factorize(t.stratum, sort=False)
    require(strata.min() >= 0 and t.groupby("stratum").who.nunique().max() == 1, "Non-nested strata")
    # Demeaning once is exact here. Deleting a person also removes all of that person's strata.
    sums = np.zeros((len(unique), design.shape[1]))
    np.add.at(sums, strata, design)
    within = design - (sums / np.bincount(strata)[:, None])[strata]
    ids = t.who.to_numpy()
    require(np.all(ids[:-1] <= ids[1:]), "Sort by person before fitting")
    observed, starts = np.unique(ids, return_index=True)
    order = observed if universe is None else np.asarray(universe)
    pos = pd.Index(order).get_indexer(observed)
    require(pos.min() >= 0 and len(observed) >= 3, "Missing person index")
    blocks = np.zeros((len(order), design.shape[1], design.shape[1]))
    for key, v in zip(pos, np.split(within, starts[1:]), strict=True):
        blocks[key] = v.T @ v
    total = blocks.sum(axis=0)
    moments = np.concatenate([total[None, :, :], total - blocks])
    q = len(columns)
    cross = moments[:, :q+1, q+1:]
    nuisance = moments[:, q+1:, q+1:]
    require(np.linalg.matrix_rank(nuisance).min() == nuisance.shape[1], "Rank of nuisance design")
    residual = moments[:, :q+1, :q+1] - cross @ np.linalg.solve(nuisance, cross.swapaxes(1, 2))
    xx, xy = residual[:, :q, :q], residual[:, :q, q]
    require(np.linalg.eigvalsh(xx).min() > 1e-8, "Collinear or absent peaks")
    coefs = np.linalg.solve(xx, xy[:, :, None]).squeeze(-1) * 100
    if mode == "base" and universe is None:
        direct = np.linalg.lstsq(np.delete(within, q, axis=1), within[:, q], rcond=1e-12)[0]
        np.testing.assert_allclose(direct[:q]*100., coefs[0], atol=2e-8, rtol=2e-8)
    counts = dict(nuclei=len(t), people=len(observed), strata=len(unique),
                  neither=int(((a+b) == 0).sum()), only_A=int((a*(1-b)).sum()),
                  only_B=int((b*(1-a)).sum()), both=int((a*b).sum()), RNA_detected=int((z > 0).sum()),
                  A_RNA=int(a[z > 0].sum()), B_RNA=int(b[z > 0].sum()))
    result = {"A": coefs[:, 0], "B": coefs[:, 1], "A_minus_B": coefs[:, 0]-coefs[:, 1]}
    variable = np.diagonal(blocks, axis1=1, axis2=2)[:, :q+1] > 1e-8
    for j, k in enumerate(["A", "B", *(["interaction"] if q == 3 else []), "outcome"]):
        counts["varying_" + k] = int(variable[:, j].sum())
    counts["varying_all"] = int(variable.all(axis=1).sum())
    if mode == "interaction":
        result["interaction"] = coefs[:, 2]
    else:
        single = {}
        for j, k in enumerate(["A", "B"]):
            result["alone_" + k] = xy[:, j]/xx[:, j, j] * 100
            single[k] = xy[:, j]/np.sqrt(xx[:, j, j] * residual[:, q, q])
            result["r_" + k] = single[k]
        result["r_A_minus_B"] = single["A"] - single["B"]
    return result, counts


def inference(v):
    ref = v[0]
    deleted = v[1:]
    n = len(deleted)
    se = np.sqrt((n-1)/n * np.sum((deleted - deleted.mean())**2))
    require(np.isfinite(v).all() and se > 0, "Degenerate jackknife")
    radius = stats.t.ppf(.975, n-1) * se
    return dict(estimate=ref, se=se, lo=ref-radius, hi=ref+radius, units=n,
                p=2*stats.t.sf(abs(ref/se), n-1), loo_low=deleted.min(), loo_high=deleted.max())


def holm(p):
    p = np.asarray(p)
    ix = np.argsort(p)
    return np.minimum(1, np.maximum.accumulate(p[ix] * np.arange(len(p), 0, -1)))[np.argsort(ix)]


def report(rows, data, study, group="all", gene="ATP8B1", mode="base"):
    fits, support = regressions(data, gene, mode)
    for k, v in fits.items():
        enough = (support["varying_all"] >= 30 and support["RNA_detected"] >= 50 and
                  min(support["only_A"], support["only_B"]) + support["both"] >= 50)
        if mode == "interaction":
            enough = enough and min(support["only_A"], support["only_B"], support["both"], support["neither"]) >= 50
        row = dict(study=study, subset=group, gene=gene, mode=mode, term=k,
                   **support, supported=enough, **inference(v))
        rows.append(row)
    if group == "all" and gene == GENES[0] and mode == "base":
        reference = {"PFC": 2.7766959493684, "Chicago": 2.165436}
        np.testing.assert_allclose(fits["alone_A"][0], reference[study], rtol=0, atol=1e-6)
        if study == "PFC":
            np.testing.assert_allclose([fits["r_A"][0], fits["r_B"][0]],
                                       [.016643671952815, .018374389473647], atol=1e-10, rtol=0)
        print(study, "single peak verified", flush=True)


def differences(d):
    # All eligible people appear in the same order, including those absent in one class.
    all_ids = np.unique(d.who)
    classes, output = {}, []
    for name in TYPES:
        part = d[d.subtype == name]
        coefficients, counts = regressions(part, universe=all_ids)
        classes[name] = coefficients["A"]
        require(counts["varying_all"] >= 30, "Low subtype support")
    for x, y in combinations(TYPES, 2):
        output.append(dict(first=x, second=y, **inference(classes[x] - classes[y])))
    t = pd.DataFrame(output)
    t["holm3"] = holm(t.p)
    return t


def save(table, target):
    require(not set(table.columns).intersection({"who", "stratum", "person", "specimen", "sample", "barcode"}),
            "Only aggregate rows can be written")
    target.parent.mkdir(exist_ok=True, parents=True)
    body = table.to_csv(sep="\t", index=False, lineterminator="\n", float_format="%.12g", na_rep="NA").encode()
    if target.exists():
        require(target.read_bytes() == body, "Use a fresh output directory")
    else:
        with target.open("xb") as file:
            file.write(body)
    print(target.name, len(table), flush=True)


def run(chi, pfc, destination):
    rows = []
    for name, d in [("Chicago", chi), ("PFC", pfc)]:
        report(rows, d, name)
        for m in SENSITIVITIES:
            report(rows, d, name, mode=m)
        for gene in GENES[1:]:
            report(rows, d, name, gene=gene)
    for key, frame in pfc.groupby("subtype", observed=True):
        report(rows, frame, "PFC", group=key)
    for key, frame in pfc.groupby("cohort", observed=True):
        report(rows, frame, "PFC", group=key)
    for flag, frame in pfc.groupby(pfc.age >= 65):
        report(rows, frame, "PFC", group="65_plus" if flag else "under_65")
    contrasts = differences(pfc)
    results = pd.DataFrame(rows)
    select = ((results["mode"] == "base") & (results["subset"] == "all") &
              (results.gene == GENES[0]) & results.term.isin(MAIN))
    primary = results.loc[select].copy()
    require(len(primary) == 6 and not primary.duplicated(["study", "term"]).any(), "Primary tests")
    primary["holm6"] = holm(primary.p.where(primary.supported, 1))
    print(primary[["study", "term", "estimate", "lo", "hi", "holm6"]].to_string(index=False), flush=True)
    for label, table in [("main", primary), ("sensitivities", results), ("subtypes", contrasts)]:
        save(table, destination / ("r84_joint18_" + label + ".tsv"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chicago", type=Path, required=True)
    parser.add_argument("--pfc", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=PROJECT / "results/atp8b1")
    args = parser.parse_args()
    run(chicago(args.chicago), prefrontal(args.pfc), args.out)
