"""Reproduce the two-line RNA comparisons from the processed GSE312445 matrices."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
from pathlib import Path
import re
import tarfile
import tempfile
import urllib.request

import numpy as np
import pandas as pd
from scipy.io import mmread

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE312nnn/GSE312445/"
FILES = {
    "GSE312445_RAW.tar": ("suppl", 617676800, "f44c039291ca46367f3b71e11bbe2d2dedf477a5dca51d9dffad644f40f3f949"),
    "GSE312445_cell_metadata.csv.gz": ("suppl", 1934217, "4e8cca6ad5db74d5ec96b1e87cbb0ea1503ed73ad44359f3125bab624fa7492a"),
    "GSE312445_series_matrix.txt.gz": ("matrix", 4928, "b8b11af27d287b08462c370de485cb116f840d9130badd57442d127f44c1bef3"),
}
REG = ("MEF2C", "RORB", "TCF4")
TIMES = (0, 1, 6)
INTERVALS = ((0, 1), (0, 6), (1, 6))
CLASSES = ("GABA", "Glut")
VIEWS = ("authors", "filtered", "markers")
READOUT = ("ratio", "score", "VGF", "SCG2", "up", "down")
GABA = ("GAD1", "GAD2", "SLC32A1")
GLUT = ("SLC17A6", "SLC17A7")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def checksum(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def sources(cache, download):
    paths = []
    for name, (directory, size, expected) in FILES.items():
        dest = cache / name
        if not dest.exists() and download:
            cache.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=cache) as tmp:
                stage = Path(tmp) / name
                with urllib.request.urlopen(BASE + directory + "/" + name, timeout=180) as src, stage.open("xb") as out:
                    for part in iter(lambda: src.read(4 << 20), b""):
                        out.write(part)
                        require(out.tell() <= size, "Source exceeded declared size")
                require(stage.stat().st_size == size and checksum(stage) == expected, "Source change")
                require(not dest.exists(), "Destination changed")
                stage.rename(dest)
        require(dest.is_file(), f"Missing {name}. See README for download options.")
        require(dest.stat().st_size == size and checksum(dest) == expected, f"Source mismatch for {name}")
        paths.append(dest)
    return paths


def libraries(series):
    records = {}
    with gzip.open(series, "rt", encoding="utf-8") as src:
        for row in csv.reader(src, delimiter="\t"):
            if row and row[0].startswith("!Sample_"):
                records.setdefault(row[0][8:], []).append(row[1:])
    genotypes = next(v for v in records["characteristics_ch1"] if v[0].startswith("genotype:"))
    mapping = {}
    for i, title in enumerate(records["title"][0]):
        condition = genotypes[i].split(": ")[-1].split("-")[0]
        require(condition in (*REG, "WT") and title.startswith(condition), "Unexpected condition")
        stamp = title.split(",")[1].strip()
        hour = 0 if stamp == "unstimulated" else int(stamp.split()[0])
        key = (condition, hour)
        require(key not in mapping, "Repeated condition and time")
        names = [records[f"supplementary_file_{i2}"][0][i].rsplit("/", 1)[-1] for i2 in range(1, 4)]
        require(all(name.endswith(suffix + ".gz") for name, suffix in
                    zip(names, ["barcodes.tsv", "features.tsv", "matrix.mtx"], strict=True)), "File types")
        mapping[key] = names
    require(set(mapping) == set(itertools.product((*REG, "WT"), TIMES)), "Incomplete design")
    return mapping


def signature(symbols):
    table = pd.read_csv(PROJECT / "evidence/signature.tsv", sep="\t")
    require(table.gen.is_unique and len(table) == 200 and not set(table.gen) & {"VGF", "SCG2", *REG}, "Gene list")
    result = []
    for k in (1, -1):
        chosen = table.loc[table.sentido.eq(k), "gen"]
        require(len(chosen) == 100, "Score arm")
        hits = np.flatnonzero(symbols.isin(chosen) & ~symbols.duplicated(keep=False))
        require(len(hits) >= 80, "Insufficient signature coverage")
        result.append(hits)
    return result


def library(archive, members, names, meta, condition, hour, track):
    def stream(name):
        return gzip.GzipFile(fileobj=archive.extractfile(members[name]), mode="rb")

    with stream(names[0]) as src:
        barcodes = pd.Index([s.strip().decode("utf-8") for s in src])
    with stream(names[1]) as src:
        genes = pd.read_csv(src, sep="\t", header=None, dtype=str, keep_default_na=False)
    require(genes.shape == (36601, 3) and genes[2].eq("Gene Expression").all(), "Feature space")
    require(genes[0].equals(genes[1]), "Divergent feature symbols")
    if "features" not in track:
        track["features"] = genes.copy()
    require(track["features"].equals(genes), "Different feature definitions")
    symbols = pd.Index(genes[1])
    targets = ("VGF", "SCG2", *GABA, *GLUT)
    ix = {key: int(np.flatnonzero(symbols == key).item()) for key in targets}
    up, down = signature(symbols)
    track["coverage"] = (len(up), len(down))
    require(barcodes.is_unique and barcodes.isin(meta.index).all(), "Unmatched matrix columns")
    require(not track["seen"].intersection(barcodes), "Repeated barcode between libraries")
    track["seen"].update(barcodes)
    frame = meta.loc[barcodes]
    require(frame.time_point.eq(hour).all() and frame.library.nunique() == frame.Sample_ID.nunique() == 1,
            "Column mapping to time and library")
    code = frame.Sample_ID.iat[0]
    require(all("_" + code + "_" in name for name in names), "Library mismatch")
    require(not track["codes"].intersection({code}), "Duplicated library")
    track["codes"].add(code)
    require(set(frame.cell_line) == set(meta.cell_line), "Incomplete line coverage")
    with stream(names[2]) as src:
        counts = mmread(src, spmatrix=True).T.tocsr()
    require(counts.shape == (len(frame), len(genes)) and counts.has_canonical_format, "Sparse counts")
    require(counts.dtype.kind in "iu" and counts.data.min() > 0, "Invalid molecule counts")
    umi = np.asarray(counts.sum(axis=1, dtype=np.int64)).ravel()
    features = np.diff(counts.indptr)
    require(np.array_equal(umi, frame.nCount_RNA), "Molecule totals disagree")
    require(np.array_equal(features, frame.nFeature_RNA), "Feature totals disagree")
    passed = (umi >= 1000) & (features >= 500)

    def marker_total(g):
        return np.asarray(counts[:, [ix[k] for k in g]].sum(axis=1, dtype=np.int64)).ravel()

    ga, gl = marker_total(GABA), marker_total(GLUT)
    marked = {"GABA": passed & (ga >= 2) & (gl == 0), "Glut": passed & (gl >= 2) & (ga == 0)}
    results = []
    for c, line in itertools.product(CLASSES, sorted(frame.cell_line.unique())):
        labels = frame.celltype.eq(c).to_numpy()
        for view, included in zip(VIEWS, [labels, labels & passed, marked[c]], strict=True):
            which = frame.cell_line.eq(line).to_numpy() & included
            row = dict(background=condition, hour=hour, population=c, view=view, line=line, cells=int(which.sum()))
            if row["cells"] >= 50:
                y = np.asarray(counts[which].sum(axis=0, dtype=np.int64)).ravel()
                z = np.log2(0.5 + 1.e6 * y / y.sum())
                v, s = y[ix["VGF"]], y[ix["SCG2"]]
                row.update(ratio=np.log2(v/s) if min(v, s) > 0 else np.nan,
                           VGF=z[ix["VGF"]], SCG2=z[ix["SCG2"]], up=z[up].mean(), down=z[down].mean(),
                           score=z[up].mean() - z[down].mean())
            results.append(row)
    return results


def read_all(cache, download):
    tar, annotation, series = sources(cache, download)
    design = libraries(series)
    meta = pd.read_csv(annotation, index_col="barcode")
    require(len(meta) == 89695 and meta.index.is_unique and meta.cell_line.nunique() == 2, "Metadata support")
    require(set(meta.celltype) == set(CLASSES) and not meta.isna().any().any(), "Metadata labels")
    track = dict(seen=set(), codes=set())
    rows = []
    with tarfile.open(tar, "r:") as archive:
        members = {m.name.rsplit("/", 1)[-1]: m for m in archive if m.isfile()}
        require(len(members) == len(archive.getmembers()) == 36, "TAR membership")
        require(set(members) == {s for names in design.values() for s in names}, "File linkage")
        for (c, h), names in design.items():
            rows.extend(library(archive, members, names, meta, c, h, track))
            print("Checked", c, h, len(track["seen"]), flush=True)
    require(len(track["seen"]) == len(meta) and len(track["codes"]) == 12, "Unassigned annotations")
    print("Retained markers", *track["coverage"], flush=True)
    return pd.DataFrame(rows)


def changes(data):
    q = data.set_index(["view", "population", "line", "background", "hour"])
    require(q.index.is_unique and len(q) == 144, "Expected two lines and twelve libraries")
    counts = data.groupby(["view", "population", "background", "hour"], sort=True)
    total = counts.agg(cells=("cells", "sum"), eligible=("cells", lambda y: int((y >= 50).sum())),
                       ratios=("ratio", "count"), scores=("score", "count")).reset_index()
    require(total[total["view"] == "authors"].cells.sum() == 89695, "Coverage drift")
    contrasts = []
    for lo, hi in INTERVALS:
        left, right = [q.xs(x, level="hour")[list(READOUT)].sort_index() for x in (lo, hi)]
        require(left.index.equals(right.index), "Unpaired measurement")
        delta = (right - left).reset_index()
        delta["early"] = lo
        delta["late"] = hi
        contrasts.append(delta)
    return total, pd.concat(contrasts, ignore_index=True)


def summarize(contrasts):
    main, examples = [], []
    labels = ["view", "population", "early", "late"]
    for group, df in contrasts.groupby(labels, sort=True):
        info = dict(zip(labels, group, strict=True))
        wild = df[df.background.eq("WT")].set_index("line").sort_index()
        require(len(wild) == 2, "Unpaired lines")
        for feature in READOUT:
            shifts = wild[feature].to_numpy()
            valid = np.isfinite(shifts)
            planned = ((group[2:] == (0, 1) and feature == "score") or
                       (group[3] == 6 and feature == "ratio")) and info["view"] == "authors"
            main.append(dict(**info, measure=feature, planned=int(planned), lines=int(valid.sum()),
                             mean=shifts.mean(), concordant=int(np.all(shifts > 0)) if valid.all() else np.nan))
        for cond in REG:
            cmp = df[df.background.eq(cond)].set_index("line").sort_index()
            require(wild.index.equals(cmp.index), "Line labels disagree")
            y = cmp[list(READOUT)] - wild[list(READOUT)]
            v = y[["ratio", "score"]].to_numpy()
            record = {k + "_difference": y[k].to_numpy().mean() for k in READOUT}
            for limit in (0.125, 0.25, 0.5):
                examples.append(dict(**info, background=cond, threshold=limit,
                                     pairs=int(np.isfinite(v).all(axis=1).sum()),
                                     **record, pattern=label(v, limit)))
    return pd.DataFrame(main), pd.DataFrame(examples)


def label(y, limit):
    """Two lines by two readouts, ordered ratio then score."""
    y = np.asarray(y, float)
    require(y.shape == (2, 2) and limit > 0, "Invalid separation rule")
    if not np.isfinite(y).all():
        return "missing"
    pos = (y >= limit).all(axis=0)
    neg = (y <= -limit).all(axis=0)
    present = pos | neg
    small = (np.abs(y) < limit).all(axis=0)
    if present[0] and small[1]:
        return "ratio_only"
    if present[1] and small[0]:
        return "score_only"
    if present.all() and pos[0] != pos[1]:
        return "opposite"
    if present.all():
        return "parallel"
    return "neither"


def ordinary_pairs():
    """Enumerate ordered disjoint pairs, with exchange restricted to the same series within each pair."""
    x = pd.read_csv(HERE.parent / "culture-response/aggregates/counts.tsv", sep="\t")
    x = x[x.nuclei.ge(50) & x.population.isin(CLASSES) & x.VGF.gt(0) & x.SCG2.gt(0)].copy()
    x["ratio"] = np.log2(x.VGF / x.SCG2)
    q = x.set_index(["population", "hour", "series", "pool"])[["ratio", "score"]]
    require(q.index.is_unique and x.pool.nunique() == 20, "Pool design")
    out = []
    for c, (a, b) in itertools.product(CLASSES, INTERVALS):
        left, right = [q.xs((c, h), level=("population", "hour")) for h in (a, b)]
        delta = (right - left).dropna()
        pairs = []
        for _, u in delta.groupby(level="series"):
            for i, j in itertools.permutations(u.index, 2):
                pairs.append(({i, j}, u.loc[i].to_numpy() - u.loc[j].to_numpy()))
        draws = [np.stack((y, z)) for i, y in pairs for j, z in pairs if i.isdisjoint(j)]
        require(len(draws) > 0, "Not enough disjoint pairs")
        for threshold in (0.125, 0.25, 0.5):
            labels = [label(y, threshold) for y in draws]
            row = {k: labels.count(k) for k in ("ratio_only", "score_only", "opposite", "parallel", "neither")}
            require(sum(row.values()) == len(draws), "Unclassified background pairs")
            out.append(dict(population=c, early=a, late=b, pools=len(delta), threshold=threshold, choices=len(draws), **row))
    return pd.DataFrame(out)


def save(out, tag, table):
    require(not set(table.columns) & {"line", "cell_line", "barcode", "Sample_ID", "library"}, "Nonaggregate output")
    out.mkdir(exist_ok=True, parents=True)
    name = "r90_ko_" + tag + ".tsv"
    dest = out / name
    body = table.to_csv(index=False, sep="\t", na_rep="NA", float_format="%.12g", lineterminator="\n").encode()
    if dest.exists():
        require(dest.read_bytes() == body, f"Existing file differs from {name}")
    else:
        with dest.open("xb") as f:
            f.write(body)
    print(name, len(table), hashlib.sha256(body).hexdigest(), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True, help="Local directory outside the project")
    parser.add_argument("--out", type=Path, default=PROJECT / "results/regulator")
    parser.add_argument("--download", action="store_true", help="Download up to 620 MB from NCBI GEO")
    options = parser.parse_args()
    require(not options.cache.resolve().is_relative_to(PROJECT), "Keep source matrices outside the repository")
    total, deltas = changes(read_all(options.cache, options.download))
    baseline, shifts = summarize(deltas)
    controls = ordinary_pairs()
    require(len(total) == 72 and len(baseline) == 108 and baseline.planned.sum() == 6, "Missing comparisons")
    require(len(shifts) == 162 and len(controls) == 18, "Incomplete separation grid")
    for tag, table in [("coverage", total), ("wild", baseline), ("changes", shifts), ("controls", controls)]:
        save(options.out, tag, table)
    print(baseline[baseline.planned == 1].round(5).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
