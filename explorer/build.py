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


def pack():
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


def build(dest):
    meta, data = pack()
    shell = (HERE / "template.html").read_text(encoding="utf-8")
    for marker, text in [("{{STYLE}}", (HERE / "style.css").read_text(encoding="utf-8")),
                         ("{{SCRIPT}}", (HERE / "viewer.js").read_text(encoding="utf-8")),
                         ("{{INDEX}}", meta), ("{{RECORDS}}", data)]:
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
    parser.add_argument("--out", type=Path, default=PROJECT / "results/hacking-alzheimers.html")
    build(parser.parse_args().out)
