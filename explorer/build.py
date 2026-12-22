"""Build the portable bilingual RNA explorer from aggregate tables, entirely offline."""

import argparse
import base64
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import struct
import sys


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
ATLAS = PROJECT / "studies/atlas-replication"
UK = PROJECT / "studies/uk-temporal/aggregates"
sys.path.insert(0, str(ATLAS))
import lookup  # noqa: E402

# A row encodes the contrast number, three display values, p and three FDR values.
# Forty-five bytes occupy 60 ASCII characters, so only the selected gene is decoded.
ROW = struct.Struct("<Bfffdddd")
assert ROW.size == 45
SYMBOL = re.compile(r"[a-zA-Z0-9][a-zA-Z0-9._-]{0,59}(?: ENSG[0-9]{11})?")
LABELS = ["vip", "sst", "pvalb", "lamp5", "inh", "exc"]
COHORTS = {"sea": "seattle", "rna": "chicago"}
PHASE = {"avanzada": "late", "temprana": "early"}


def validate_sources():
    manifest = (ATLAS / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    lookup.require(len(manifest) == 28, "Incomplete manifest")
    paths = set()
    for line in manifest:
        digest, rel = line.split("  ")
        p = ATLAS / rel
        lookup.require(p.resolve().parent == lookup.DATA.resolve() and p not in paths, "Manifest path")
        lookup.require(hashlib.sha256(p.read_bytes()).hexdigest() == digest, "Aggregate checksum")
        paths.add(p)
    lookup.require({p for *_, p in lookup.all_tables()} <= paths, "Missing input")


def pack_atlas():
    validate_sources()
    coverage = {}
    for r in lookup.rows(lookup.DATA / "r90_vip_cobertura.tsv"):
        key = (PHASE[r["fase"]], COHORTS[r["lado"]], r["tipo"].lower())
        coverage[key] = [int(r[k]) for k in ("personas", "referencia", r["fase"], "aceptados")]
    tables, by_gene = [], {}
    for i, (stage, source, cell, file) in enumerate(lookup.all_tables()):
        n, baseline, affected, k = coverage[stage, source, cell]
        tables.append([stage, source, cell, n, baseline, affected, k])
        total = 0
        for line in lookup.rows(file):
            gene = line["gene"]
            lookup.require(SYMBOL.fullmatch(gene), "Unexpected gene label")
            vals = [float(line[f]) for f in ("estimate", "low", "high", "p", "q_local", "q_screen")]
            lookup.require(all(map(math.isfinite, vals)) and vals[1] < vals[0] < vals[2], "Invalid limits")
            lookup.require(all(0 <= p <= 1 for p in vals[3:]), "Probability")
            entry = by_gene.setdefault(gene, {})
            lookup.require(i not in entry, "Repeated symbol")
            entry[i] = vals + [-1.0]
            total += 1
        lookup.require(total == k, "Coverage")
    lookup.require(sum(map(len, by_gene.values())) == 421036, "Number of results")
    manifest = {PHASE[r["fase"]]: r for r in lookup.rows(lookup.DATA / "r90_vip_familias.tsv")}
    for stage in lookup.STAGES:
        pairs = []
        p = []
        for cell in lookup.SHARED:
            i, j = [n for n, (s, atlas, label, *_) in enumerate(tables) if (s, label) == (stage, cell)]
            for values in by_gene.values():
                if i in values and j in values:
                    x, y = values[i], values[j]
                    p.append(max(x[3], y[3]) if x[0]*y[0] > 0 else 1.0)
                    pairs.append((x, y))
        adjusted = lookup.bh(p)
        lookup.require(len(p) == int(manifest[stage]["n"]) == 68583, "Shared pairs")
        lookup.require(lookup.same(min(adjusted), float(manifest[stage]["menor_bh"])), "Shared q")
        for (x,y), q in zip(pairs, adjusted):
            x[-1] = y[-1] = q
    uk = []
    for row in lookup.rows(UK / "r90_uk_results.tsv"):
        if row["check"] == "base" and row["predictor"] == "ad":
            uk.append([row["outcome"], int(row["people"]),
                       *[float(row[k]) for k in ("estimate", "low", "high", "holm6")]])
    lookup.require({x[0] for x in uk} == {"VGF", "CCNT2-AS1"}, "UK block")
    names, offsets, raw = [], [], bytearray()
    for gene, rows in sorted(by_gene.items()):
        names.append(gene)
        offsets.append(len(raw)//ROW.size)
        for i, v in sorted(rows.items()):
            b = ROW.pack(i, *v)
            test = ROW.unpack(b)
            lookup.require(test[0] == i and test[4:] == tuple(v[3:]), "Probability round trip")
            lookup.require(all(math.isclose(a, c, rel_tol=1e-6, abs_tol=1e-8)
                               for a, c in zip(test[1:4], v[:3])), "Coefficient round trip")
            raw.extend(b)
    offsets.append(len(raw)//ROW.size)
    data = base64.b64encode(raw).decode("ascii")
    lookup.require(len(data) == 421036 * 60, "Packed length")
    meta = dict(names=names, offsets=offsets, tables=tables, uk=uk, cells=LABELS)
    return json.dumps(meta, separators=(",", ":"), ensure_ascii=True).replace("<", "\\u003c"), data


# Only the selected gene is decoded by the browser. The optional block immediately
# follows a record when bit 7 of the table number is set. Both block lengths are
# multiples of three for direct addressing of arbitrary base64 slices.
POOLS = PROJECT / "studies/activity-screen"
FIXED = PROJECT / "studies/molecule-retention"
MAIN = struct.Struct("<BBBBfffddd2x")
TRIPLE = struct.Struct("<BBffddd2x")
POPS = ("gaba", "glut", "nefm_detected", "nefm_undetected")
TIME = ("0_1", "0_6", "1_6")


def load_check(home, name):
    """Run each study's integrity checker under a distinct module name."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, home / "audit.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def t_limit(df):
    # One pointwise limit per sample size. Standard-library inversion of a two-sided t tail.
    if not hasattr(t_limit, "check"):
        t_limit.check = load_check(PROJECT / "studies/marker-selection", "selection_statistics")
    lo, hi = 1., 15.
    for _ in range(43):
        mid = (lo + hi) / 2
        if t_limit.check.student(mid, df) < .05:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def float_check(before, after):
    return math.isfinite(before) and math.isclose(before, after, rel_tol=1e-6, abs_tol=1e-8)


def record(index, line, other):
    lookup.require(index < 128, "Table index")
    g = line["gene"]
    lookup.require(re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._/-]{0,78}", g), "Unexpected RNA symbol")
    up, down, quartile = (int(line[k]) for k in ("up", "down", "quartile"))
    numbers = [float(line[k]) for k in ("baseline", "change", "se", "p", "q_local", "q_screen")]
    lookup.require(1 <= quartile <= 4 and 0 <= up+down <= int(line["pools"]), "Pool counts")
    lookup.require(numbers[2] >= 0 and all(0 <= p <= 1 for p in numbers[3:]), "Probability or SE")
    tag = index + (128 if other else 0)
    primary = MAIN.pack(tag, up, down, quartile, *numbers)
    test = MAIN.unpack(primary)
    lookup.require(test[:4] == (tag, up, down, quartile) and test[7:] == tuple(numbers[3:]), "Packed test")
    lookup.require(all(float_check(a, b) for a, b in zip(numbers[:3], test[4:7])), "Coefficient")
    if not other:
        return primary
    lookup.require(all(other[k] == v for k, v in line.items()), "Three-experiment alignment")
    flags = [other[k] for k in ("same_sign", "lines_agree", "baseline_supported")]
    lookup.require(set(flags) <= {"True", "False"}, "Flag")
    bits = sum(1 << i for i, value in enumerate(flags) if value == "True")
    vals = [float(other[k]) for k in ("change_B", "change_F", "p_three", "q_three", "q_three_screen")]
    lookup.require(all(0 <= p <= 1 for p in vals[2:]), "Three-experiment probability")
    triple = TRIPLE.pack(bits, index, *vals)
    check = TRIPLE.unpack(triple)
    lookup.require(check[:2] == (bits, index) and check[4:] == tuple(vals[2:]), "Three-experiment q")
    lookup.require(all(float_check(a, b) for a, b in zip(vals[:2], check[2:4])), "Three-experiment change")
    return primary + triple


def pack_culture(atlas):
    sys.path.insert(0, str(POOLS))
    import screen
    screen.audit()
    by_name = {}
    tables, limits = [], {}
    n = matched = 0
    for population in POPS:
        for period in TIME:
            core = screen.DATA / ("rna_" + population + "_" + period + ".tsv")
            more = screen.DATA / ("three_" + population + "_" + period + ".tsv")
            extra = {r["gene"]: r for r in screen.read(more)} if more.is_file() else {}
            total = 0
            idx = len(tables)
            samples = set()
            for row in screen.read(core):
                name = row["gene"]
                other = extra.pop(name, None)
                matched += int(bool(other))
                r = record(idx, row, other)
                by_name.setdefault(name, bytearray()).extend(r)
                samples.add(int(row["pools"]))
                total += 1
            lookup.require(not extra and len(samples) == 1, "Pool coverage")
            size = samples.pop()
            if size not in limits:
                limits[size] = t_limit(size-1)
            tables.append([population, period, size, total, limits[size]])
            n += total
    lookup.require((n, matched, len(by_name)) == (301928, 70355, 29156), "Culture input size")
    names, offsets, raw = [], [], bytearray()
    for name in sorted(by_name):
        names.append(name)
        offsets.append(len(raw)//3*4)
        raw.extend(by_name[name])
    data = base64.b64encode(raw).decode("ascii")
    offsets.append(len(data))
    lookup.require(len(data) == 56*n + 48*matched, "Culture packed size")
    totals, summaries = load_check(FIXED, "fixed_nuclei").audit()
    thin = [[r["source"], r["label"], round(float(r["rate"])*100),
             *[float(r[k]) for k in ("labelled", "eligible", "original", "lost", "gained", "expected")]]
            for r in totals]
    shift = [[r["source"], round(float(r["rate"])*100), int(r["people"]), float(r["mean"]), int(r["positive"])]
             for r in summaries if r["outcome"] == "log2_IE"]
    lookup.require(len(thin) == 20 and len(shift) == 10, "Thinning grid")
    atlas["culture"] = dict(names=names, offsets=offsets, tables=tables, populations=POPS, periods=TIME)
    atlas["experiment"] = dict(totals=thin, shifts=shift)
    print("Combined labels", len(set(atlas["names"]).union(names)), flush=True)
    return json.dumps(atlas, separators=(",", ":"), ensure_ascii=True).replace("<", "\\u003c"), data


def pack():
    index, brain = pack_atlas()
    meta, culture = pack_culture(json.loads(index))
    return meta, brain, culture


def build(dest):
    meta, data, culture = pack()
    shell = (HERE / "template.html").read_text(encoding="utf-8")
    for marker, text in [("{{STYLE}}", (HERE / "style.css").read_text(encoding="utf-8")),
                         ("{{SCRIPT}}", (HERE / "viewer.js").read_text(encoding="utf-8")),
                         ("{{INDEX}}", meta), ("{{RECORDS}}", data),
                         ("{{CULTURE}}", culture)]:
        lookup.require(shell.count(marker) == 1, "Template marker")
        shell = shell.replace(marker, text)
    blob = shell.encode("utf-8")
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.read_bytes() != blob:
        raise FileExistsError("Use a new output path or move the previous build")
    if not dest.exists():
        dest.write_bytes(blob)
    print(dest.name, len(blob), hashlib.sha256(blob).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=PROJECT / "results/alzheimers-resilience.html")
    build(parser.parse_args().out)
