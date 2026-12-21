"""Rebuild the VGF/SCG2 culture contrasts and the frozen signature from GEO.

Run from the root with Python 3.10+ and --download on the first invocation.
Only the six files in evidence/geo.tsv are read. No private inputs are needed.
"""

import argparse
import csv
import gzip
import hashlib
import itertools
import math
import re
import statistics
import time
import urllib.request
from pathlib import Path

from reproduce import check_files, close, load, require, signature, single

# The previous candidate screen is an exclusion, not a feature search.
PRIOR = set("""
ARC ATP8B1 BACH1 BAG3 BDNF CCK CEP170 COG3 COLEC10 CREB1 EGR1 FAIM2
FMNL3 FOS FOSB GAD1 GAD2 GAPDH HES4 HSPA1A HSPA1B IFT80 IGF1R JUNB
KMT2D LAMP5 MALAT1 NEDD4L NPAS4 NPTX2 NR4A3 NRN1 NRXN3 PVALB RAB3B
RBFOX3 RP11-278H7.1 RP11-973F15.1 RPH3A RUNX2 SCG2 SCG3 SLC17A7
SLC32A1 SST SYP SYT1 TMBIM6 TTR VGF VIP
""".split())
OMIT = PRIOR | set("""
HSPA1A HSPA1B BAG3 HSPB1 DNAJB1 HSP90AA1 HSPH1 DDIT3 ATF3 DDIT4 HMOX1
JUNB FOS JUN FOSB EGR1 XIST TSIX DDX3Y KDM5D UTY RPS4Y1
""".split())
TIMES = {"15m": 15, "1hr": 60, "2hr": 120, "4hr": 240}


def inputs(cache, download=False):
    """Fetch only on request, cache by accession and refuse changed versions."""
    for row in load("geo"):
        name = row["filename"]
        require(Path(name).name == name and row["series"] in ("136656", "196855"), name)
        url = row["url"]
        require(url.startswith("https://ftp.ncbi.nlm.nih.gov/geo/series/") and
                url.endswith("/" + name), "Unexpected GEO URL")
        path = cache / row["series"] / name
        expected = int(row["bytes"])
        require(0 < expected < 10_000_000, name)
        if not path.is_file():
            require(download, f"{path} missing. Try --download or supply --cache.")
            print("Reading", url, flush=True)
            with urllib.request.urlopen(url, timeout=90) as response:
                data = response.read(expected + 1)
            require(len(data) == expected and hashlib.sha256(data).hexdigest() == row["sha256"],
                    f"GEO object differs from pinned release: {name}")
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as write:
                write.write(data)
            time.sleep(1)
        require(path.stat().st_size == expected and
                hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"],
                f"Input checksum mismatch: {path.name}")
        yield path


def contrasts(values):
    """Exact two-sided sign inversion on independent line means."""
    n = len(values)
    require(1 <= n <= 16 and all(map(math.isfinite, values)), "Line means")
    observed = abs(sum(values))
    larger = sum(abs(sum(s * v for s, v in zip(signs, values))) >= observed - 1e-12
                 for signs in itertools.product((-1, 1), repeat=n))
    return statistics.fmean(values), larger / (2 ** n)


def compare(expected, series, kind, start, end, values):
    row = single(expected, serie=series, clase=kind, inicio=str(start), minutos=str(end))
    change, p = contrasts(values)
    close(len(values), row["n"], "Lines")
    close(sum(v > 0 for v in values), row["suben"], "Directions")
    close(change, row["log2"], "Log change")
    close(2 ** change, row["factor"], "Fold change")
    close(p, row["p_signos"], "Sign test")
    print(f"{series:10} {kind:4} {start:3}->{end:3} min  n={len(values)}  "
          f"{2**change:7.3f}x  p={p:.4g}")


def boulting(files, reference):
    """Pair columns by their line prefix. Read the published 4h differential test."""
    four_hours = {}
    seen = set()
    for path in files:
        tag = re.search(r"_KCl-(15m|1hr|2hr|4hr)-vs", path.name)[1]
        require(tag not in seen, tag)
        seen.add(tag)
        with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
            tab = csv.DictReader(stream, delimiter="\t")
            baseline, stimulated = {}, {}
            for col in tab.fieldnames:
                if "_KCl-" in col:
                    group = baseline if "-0hr_" in col else stimulated
                    label = col.split("_KCl-")[0]
                    require(label not in group, "Duplicate column")
                    group[label] = col
            ids = sorted(stimulated)
            require(set(ids) <= set(baseline) and len(baseline) == 4, "4G columns")
            markers = {}
            for row in tab:
                gene = row["Gene"]
                if gene in ("VGF", "SCG2"):
                    require(gene not in markers, "Duplicate marker")
                    markers[gene] = [math.log2(float(row[stimulated[i]]) /
                                              float(row[baseline[i]])) for i in ids]
                if tag == "4hr":
                    require(gene not in four_hours, "Duplicate 4G gene")
                    fc = float(row["FC__4hr/0hr"])
                    sign = 1 if row["UP.or.dn"] == "UP" else -1
                    four_hours[gene] = (sign * math.log2(fc), float(row["p"]))
            values = [v - s for v, s in zip(markers["VGF"], markers["SCG2"], strict=True)]
            compare(reference, "4G", "GABA", 0, TIMES[tag], values)
    require(seen == set(TIMES), "Incomplete 4G time course")
    return four_hours


def sample_map(matrix):
    with gzip.open(matrix, "rt", encoding="utf-8-sig", newline="") as stream:
        lines = csv.reader(stream, delimiter="\t")
        names = next(row[1:] for row in lines if row and row[0] == "!Sample_title")
    result = {}
    for value in names:
        m = re.fullmatch(r"(H1|F2)_(Glu|GABA)_(0hr|45min|4hr)_rep(\d) \[(s\d+)\]", value)
        require(m is not None, "Unexpected culture label")
        line, kind, t, rep, sid = m.groups()
        k = (line, kind, t, int(rep))
        require(k not in result, "Duplicate sample")
        result[k] = sid
    require(len(result) == len(set(result.values())) == 30, "Sample count")
    return result


def two_sided_t4(values):
    """Two-sided t probability for five paired observations (4 df)."""
    require(len(values) == 5, "Five pairs expected")
    se = statistics.stdev(values) / math.sqrt(5)
    if se <= 1e-10:
        return 1.0
    t = abs(statistics.fmean(values)) / se
    h = math.hypot(t, 2)
    # 1 - t/h evaluated without subtracting nearly equal numbers.
    return 0.5 * (4 / (h * (h + t))) ** 2 * (2 + t / h)


def induced(matrix, fpkm, reference):
    samples = sample_map(matrix)
    lines = [("H1", 3), ("F2", 2)]
    times = {0: "0hr", 45: "45min", 240: "4hr"}
    markers, tested = {}, {}
    with gzip.open(fpkm, "rt", encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        header = next(rows)
        if len(header) == 30:  # The gene column is unlabelled in this release.
            header = ["symbol"] + header
        require(len(header) == 31 and set(header[1:]) == set(samples.values()), "FPKM header")
        pos = {(kind, tm): [header.index(samples[line, kind, title, j])
                            for line, nr in lines for j in range(1, nr + 1)]
               for kind in ("Glu", "GABA") for tm, title in times.items()}
        for row in rows:
            name = row[0]
            require(len(row) == len(header) and name not in tested, "FPKM layout")
            if name in ("VGF", "SCG2"):
                markers[name] = {k: [float(row[i]) for i in cols] for k, cols in pos.items()}
            changes = [math.log2(1 + float(row[j])) - math.log2(1 + float(row[i]))
                       for i, j in zip(pos["GABA", 0], pos["GABA", 240], strict=True)]
            agree = statistics.fmean(changes[:3]) * statistics.fmean(changes[3:]) > 0
            tested[name] = (statistics.fmean(changes), two_sided_t4(changes), agree)
    require(len(tested) == 42315, "FPKM gene count")
    for kind in ("GABA", "Glu"):
        def ratios(t):
            return [math.log2(a / b) for a, b in zip(markers["VGF"][kind, t],
                                                      markers["SCG2"][kind, t], strict=True)]
        for t0, t1 in ((0, 45), (0, 240), (45, 240)):
            changes = [a - b for a, b in zip(ratios(t1), ratios(t0), strict=True)]
            compare(reference, "dos_lineas", kind, t0, t1,
                    [statistics.fmean(changes[:3]), statistics.fmean(changes[3:])])
    return tested


def select(a, b):
    """Independent derivation. No reading of the frozen score in this step."""
    ranked = []
    for gene in a.keys() & b.keys():
        x, p = a[gene]
        y, q, same_line = b[gene]
        joint = max(p, q) if x * y > 0 else 1.0
        ranked.append((joint, gene, x, same_line))
    ranked.sort()
    size = len(ranked)
    require(size == 21039, "Gene intersection changed")
    # BH step-up over all shared symbols, before candidate exclusions.
    k = max((i for i, r in enumerate(ranked, 1) if r[0] < 0.05 * i / size), default=0)
    print("Shared genes", size, "BH discoveries", k)
    require(k == 919, "Discovery count changed")
    eligible = [(gene, x) for _, gene, x, same_line in ranked[:k]
                if same_line and gene not in OMIT and not gene.startswith(("RPL", "RPS", "MT-"))]
    return tuple(tuple(gene for gene, x in eligible if x * sign > 0)[:100] for sign in (1, -1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("data/geo"))
    parser.add_argument("--download", action="store_true", help="Download missing GEO files")
    args = parser.parse_args()
    check_files()
    paths = list(inputs(args.cache, args.download))
    require(len(paths) == 6 and len(PRIOR) == 51, "Unexpected input list")
    expected = load("culture")
    a = boulting([f for f in paths if "4G_" in f.name], expected)
    b = induced(next(p for p in paths if "series_matrix" in p.name),
                next(p for p in paths if ".fpkm." in p.name), expected)
    derived = select(a, b)
    target = signature()
    mismatches = [(j, i, x, y) for j in range(2)
                  for i, (x, y) in enumerate(zip(derived[j], target[j], strict=True), 1)
                  if x != y]
    require(not mismatches, f"Signature differences (first five): {mismatches[:5]}")
    print("Rebuilt 10 culture contrasts and all 200 gene ranks from GEO.")


if __name__ == "__main__":
    main()
