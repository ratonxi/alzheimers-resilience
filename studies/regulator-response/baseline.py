"""Follow-up to PLAN.md. Stream Matrix Market coordinates and separate initial and final levels."""
import argparse
import csv
import gzip
from itertools import product
from pathlib import Path
import tarfile

import numpy as np
import pandas as pd

from response import (CLASSES, GABA, GLUT, HERE, INTERVALS, PROJECT, READOUT, REG, TIMES,
                      label, require, save, sources)

TARGETS = ("VGF", "SCG2")
BASE_VIEWS = ("authors", "filtered", "markers")
EXTRA_VIEWS = ("intersection", "balanced", "balanced_nefm")
FULL = (*BASE_VIEWS, *EXTRA_VIEWS)
CONDS = ("WT", *REG)


def targets(features):
    table = pd.read_csv(PROJECT / "evidence/signature.tsv", sep="\t")
    names = pd.Index(features)
    mapping = {g: i for i, g in reversed(list(enumerate(names))) if g}
    unique = set(mapping) - set(names[names.duplicated(keep=False)])
    names_used = [*TARGETS, *GABA, *GLUT, "NEFM"]
    sides = [[k for k in table[table.sentido == sign].gen if k in unique] for sign in [1, -1]]
    require([len(x) for x in sides] == [99, 98] and set(names_used) <= unique, "Marker names")
    keys = names_used + sides[0] + sides[1]
    require(len(keys) == len(set(keys)) == 205, "Duplicate genes")
    loc = np.full(len(features), -1, dtype=int)
    loc[[mapping[k] for k in keys]] = np.arange(len(keys))
    return loc


def stream_matrix(f, mapping, n):
    header = f.readline()
    require(header.strip() == b"%%MatrixMarket matrix coordinate integer general", "Unexpected matrix")
    dims = next(line for line in f if not line.startswith(b"%"))
    v, m, expected = map(int, dims.split())
    require(v == len(mapping) == 36601 and n == m, "Matrix dimensions")
    cols = int(mapping.max() + 1)
    totals, features = np.zeros(n), np.zeros(n)
    panel = np.zeros((n, cols), dtype=np.int64)
    nnz = 0
    while part := f.read(12 << 20):
        if not part.endswith(b"\n"):
            part += f.readline()
        g, b, x = np.fromstring(part, dtype=np.int64, sep=" ").reshape(-1, 3).T
        require(0 < g.min() <= g.max() <= v and 0 < b.min() <= b.max() <= n and x.min() > 0, "Bounds")
        nnz += len(x)
        b = b - 1
        features += np.bincount(b, minlength=n)
        totals += np.bincount(b, weights=x, minlength=n)
        j = mapping[g - 1]
        ok = j >= 0
        np.add.at(panel, (b[ok], j[ok]), x[ok])
    require(nnz == expected, "Missing coordinates")
    return totals, features, panel


def column_design(series):
    info = {}
    with gzip.open(series, "rt", encoding="utf-8") as src:
        for cols in csv.reader(src, delimiter="\t"):
            if not cols:
                continue
            if cols[0] == "!Sample_geo_accession":
                geo = cols[1:]
            if cols[0] == "!Sample_characteristics_ch1" and cols[1].startswith("genotype:"):
                background = [v.split(":")[1].strip().split("-")[0] for v in cols[1:]]
    for k, condition in zip(geo, background, strict=True):
        require(k not in info and condition in CONDS, "Unexpected genotype or repeated library")
        info[k] = condition
    require(len(info) == 12, "GEO design")
    return info


def matrices(cache):
    tar, annotation, series = sources(cache, False)
    conditions = column_design(series)
    meta = pd.read_csv(annotation, index_col="barcode")
    require(meta.index.is_unique and len(meta) == 89695, "Annotation coverage")
    lines = sorted(set(meta.cell_line))
    data, observed = {}, set()
    reports = []
    with tarfile.open(tar, "r:") as archive:
        members = [r for r in archive if r.isfile()]
        for sid, df in meta.groupby("Sample_ID", sort=True):
            matches = [r for r in members if f"_{sid}_" in r.name]
            gsm, = {r.name.rsplit("/", 1)[-1].split("_")[0] for r in matches}
            require(len(matches) == 3, "Link to matrix")
            condition = conditions[gsm]
            hour, = df.time_point.unique()
            require(hour in TIMES and set(df.cell_line) == set(lines), "Invalid sample")

            def reader(suffix):
                member, = [r for r in matches if r.name.endswith(suffix)]
                return gzip.GzipFile(fileobj=archive.extractfile(member))

            with reader("barcodes.tsv.gz") as f:
                columns = [row.decode().strip() for row in f]
            require(set(df.index) == set(columns) and len(df) == len(columns), "Barcode match")
            require(not observed.intersection(columns), "Repeated cells")
            observed.update(columns)
            df = df.loc[columns]
            with reader("features.tsv.gz") as f:
                mapping = targets([row.decode().split("\t")[1] for row in f])
            with reader("matrix.mtx.gz") as f:
                t, k, g = stream_matrix(f, mapping, len(columns))
            np.testing.assert_array_equal(t, df.nCount_RNA)
            np.testing.assert_array_equal(k, df.nFeature_RNA)
            high = (t >= 1000) & (k >= 500)
            ga, gl = g[:, 2:5].sum(axis=1), g[:, 5:7].sum(axis=1)
            for cell, this, other in [("GABA", ga, gl), ("Glut", gl, ga)]:
                assigned = df.celltype.eq(cell).to_numpy()
                passed = (this >= 2) & (other == 0) & high
                state = np.where(this == 0, 0, np.where(passed, 2, 1))
                overlap = assigned & passed
                reports.append(dict(background=condition, hour=hour, population=cell, annotated=assigned.sum(),
                                    filtered=(assigned & high).sum(), marked=passed.sum(), overlap=overlap.sum(),
                                    retained=overlap.sum()/assigned.sum(), agreement=overlap.sum()/passed.sum()))
                for i, line in enumerate(lines):
                    who = df.cell_line.eq(line).to_numpy()
                    key = (condition, hour, i, cell)
                    require(key not in data, "Duplicated biological stratum")
                    data[key] = (t[who], g[who], state[who], high[who], assigned[who])
            print("Matched", condition, hour, len(df), flush=True)
    require(len(data) == 48 and len(observed) == len(meta), "Cell or line coverage")
    return data, pd.DataFrame(reports).sort_values(["population", "background", "hour"])


def weights(records):
    arrays = [np.column_stack([t - g[:, 0] - g[:, 1], state, g[:, 7] > 0])[use]
              for t, g, state, _, use in records]
    whole = np.vstack(arrays)
    q = np.quantile(whole[:, 0], (.25, .5, .75))
    for detailed, name in [(False, "balanced"), (True, "balanced_nefm")]:
        bins = []
        for m in arrays:
            codes = np.searchsorted(q, m[:, 0], side="right") * 3 + m[:, 1]
            if detailed:
                codes = 2 * codes + m[:, 2]
            bins.append(codes.astype(int))
        counts = [np.bincount(b, minlength=24) for b in bins]
        common = np.min(counts, axis=0)
        for i, (codes, n) in enumerate(zip(bins, counts, strict=True)):
            w = np.zeros_like(records[i][0])
            use = records[i][4]
            w[use] = common[codes] / n[codes]
            np.testing.assert_allclose(np.bincount(codes, w[use], minlength=24), common, atol=1e-8)
            yield name, i, w


def measures(t, g, x):
    m = float(x.sum())
    record = dict(mass=m, **{k: np.nan for k in READOUT})
    if m < 49.999999:
        return record
    v = x @ g
    abundance = np.log2(0.5 + 1.e6 * v / np.dot(x, t))
    up, down = abundance[8:107].mean(), abundance[107:].mean()
    return dict(mass=m, VGF=abundance[0], SCG2=abundance[1], score=up-down, up=up, down=down,
                ratio=np.log2(v[0]/v[1]) if min(v[:2]) > 0 else np.nan)


def aggregate(data):
    results = []
    pairs = list(product(CONDS, TIMES))
    for i, cell in product(range(2), CLASSES):
        records = [data[c, h, i, cell] for c, h in pairs]
        for (c, h), (t, g, state, high, assigned) in zip(pairs, records, strict=True):
            keep = {"authors": assigned, "filtered": assigned & high, "markers": state == 2,
                    "intersection": assigned & (state == 2)}
            if cell == "GABA":
                keep["pooled"] = np.ones(len(t), dtype=bool)
            for view, selected in keep.items():
                tag = "All" if view == "pooled" else cell
                results.append(dict(view=view, population=tag, line=i, background=c, hour=h,
                                    **measures(t, g, selected.astype(float))))
        for view, j, w in weights(records):
            c, h = pairs[j]
            results.append(dict(view=view, population=cell, line=i, background=c, hour=h,
                                **measures(records[j][0], records[j][1], w)))
    x = pd.DataFrame(results)
    require(len(x) == 312 and not x.duplicated(["view", "population", "line", "hour", "background"]).any(),
            "Invalid follow-up grid")
    return x


def follow(data):
    main, final, levels = [], [], []
    for (view, cell), rows in data.groupby(["view", "population"]):
        z = rows.set_index(["background", "hour", "line"]).sort_index()
        require(len(z) == 24, "Missing line")
        def get(c, h):
            return z.loc[(c, h), list(READOUT)].to_numpy()

        for lo, hi in INTERVALS:
            shift = get("WT", hi) - get("WT", lo)
            for name, pair in zip(READOUT, shift.T, strict=True):
                main.append(dict(view=view, population=cell, early=lo, late=hi, measure=name,
                                 lines=int(np.isfinite(pair).sum()), mean=pair.mean(),
                                 concordant=int(np.all(pair > 0)) if np.isfinite(pair).all() else np.nan))
        for c in REG:
            gaps = {}
            for h in TIMES:
                values = get(c, h) - get("WT", h)
                gaps[h] = values
                info = dict(zip(READOUT, values.mean(axis=0), strict=True))
                levels.append(dict(view=view, population=cell, background=c, hour=h,
                                   min_support=min(z.loc[(c, h), "mass"].min(), z.loc[("WT", h), "mass"].min()),
                                   **info))
            for lo, hi in INTERVALS:
                y = gaps[hi] - gaps[lo]
                vals = {k + "_difference": a.mean() for k, a in zip(READOUT, y.T, strict=True)}
                final.append(dict(view=view, population=cell, early=lo, late=hi, background=c,
                                  pairs=int(np.isfinite(y[:, :2]).all(axis=1).sum()),
                                  pattern=label(y[:, :2], 0.25), **vals))
    return pd.DataFrame(main), pd.DataFrame(final), pd.DataFrame(levels)


def validate(ref, main, shifts):
    for tag, table, keys in [("wild", main, ["measure"]), ("changes", shifts, ["background"])]:
        old = pd.read_csv(ref / f"r90_ko_{tag}.tsv", sep="\t")
        if tag == "changes":
            old = old[old.threshold == 0.25]
        keys = ["view", "population", "early", "late", *keys]
        expected = old.set_index(keys).sort_index()
        fresh = table[table["view"].isin(BASE_VIEWS)].set_index(keys).sort_index()
        pd.testing.assert_frame_equal(expected[fresh.columns], fresh, rtol=2.e-10, atol=2.e-10, check_dtype=False)
        print(f"Matched {len(fresh)} {tag} rows using streamed coordinates", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--ref", type=Path, default=HERE / "aggregates")
    parser.add_argument("--out", type=Path, default=PROJECT / "results/regulator")
    args = parser.parse_args()
    require(not args.cache.resolve().is_relative_to(PROJECT), "Separate source cache required")
    data, overlap = matrices(args.cache)
    wt, shifts, levels = follow(aggregate(data))
    validate(args.ref, wt, shifts)
    for name, frame in [("overlap", overlap), ("initial", levels),
                        ("selection", shifts[~shifts["view"].isin(BASE_VIEWS)]),
                        ("sensitivity", wt[~wt["view"].isin(BASE_VIEWS)])]:
        save(args.out, name, frame)


if __name__ == "__main__":
    main()
