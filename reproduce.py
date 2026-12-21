"""Audit aggregate results and compute the frozen activity score. Python 3.10+."""

from __future__ import annotations

import csv
import hashlib
import math
from collections import defaultdict
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "evidence"


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def close(x, y, label):
    require(math.isclose(float(x), float(y), rel_tol=2e-8, abs_tol=1e-10),
            f"{label} changed: {x} != {y}")


def load(name):
    with (DATA / f"{name}.tsv").open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def single(rows, **where):
    hits = [r for r in rows if all(r[k] == v for k, v in where.items())]
    require(len(hits) == 1, f"Expected exactly one row for {where}")
    return hits[0]


def check_files():
    files = set()
    for entry in (DATA / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, filename = entry.split("  ")
        require(Path(filename).name == filename and filename not in files, entry)
        path = DATA / filename
        require(hashlib.sha256(path.read_bytes()).hexdigest() == digest, filename)
        files.add(filename)
    require(files == {p.name for p in DATA.glob("*.tsv")}, "Incomplete manifest")


def holm(values):
    """Holm adjusted p-values, original order. All planned tests must be supplied."""
    ps = [float(p) for p in values]
    require(all(0 <= v <= 1 for v in ps), "Invalid p-value")
    out = [0.0] * len(ps)
    last = 0.0
    for rank, i in enumerate(sorted(range(len(ps)), key=ps.__getitem__)):
        last = min(1.0, max(last, (len(ps) - rank) * ps[i]))
        out[i] = last
    return out


def check_family(rows, key, size):
    require(len(rows) == size, f"Expected {size} tests for {key}")
    adjusted = holm(r["p"] for r in rows)
    for r, p in zip(rows, adjusted, strict=True):
        close(p, r[key], key)


def signature():
    """Two equal-sized, disjoint lists determined in cultures."""
    groups = defaultdict(list)
    for r in load("signature"):
        groups[int(r["sentido"])].append((int(r["puesto"]), r["gen"]))
    require(set(groups) == {-1, 1}, "Expected both directions")
    result = []
    for sign in (1, -1):
        ranks, genes = zip(*sorted(groups[sign]))
        require(list(ranks) == list(range(1, 101)), "Missing or duplicate rank")
        result.append(tuple(genes))
    all_genes = set(result[0] + result[1])
    require(len(all_genes) == 200 and not all_genes & {"VGF", "SCG2", "RUNX2"},
            "Overlapping or leaked marker")
    return tuple(result)


def score(counts, library_size):
    """One pseudobulk. Supply counts for unique symbols only and whole-library depth.

    Missing symbols are omitted. An assayed zero must be represented explicitly.
    The denominator includes genes outside this panel.
    """
    require(math.isfinite(library_size) and library_size > 0, "Invalid depth")
    require(all(math.isfinite(v) and v >= 0 for v in counts.values()), "Invalid counts")
    require(sum(counts.values()) <= library_size, "Counts exceed total depth")
    terms = []
    for genes in signature():
        use = [counts[g] for g in genes if g in counts]
        require(len(use) >= 80, "Need at least 80 unique symbols per direction")
        terms.append(fmean(math.log2(0.5 + 1e6 * x / library_size) for x in use))
    return terms[0] - terms[1]


def audit():
    check_files()
    up, down = signature()
    result = ["Frozen score: 100 up and 100 down. VGF and SCG2 excluded."]
    artificial = {g: 1 for g in up + down}
    close(score(artificial, 1000000), 0.0, "Equal counts")
    cultures = load("culture")
    for row in cultures:
        close(2 ** float(row["log2"]), row["factor"], "Geometric fold change")
        if row["inicio"] == "0" and row["minutos"] == "240":
            n = int(row["n"])
            require(n == int(row["suben"]), "Expected all positive")
            close(2 / (2 ** n), row["p_signos"], "All signs aligned")
            result.append(f'Culture {row["serie"]} {row["clase"]} at 4h: '
                          f'{float(row["factor"]):.2f}x, {n} lines, p={row["p_signos"]}')
    pfc = load("prefrontal")
    check_family(pfc, "holm_completo", 18)
    pv = single(pfc, tipo="InN PVALB", prueba="actividad_razon")
    result.append(f'Prefrontal PVALB: n={pv["n"]}, partial r={float(pv["parcial"]):.3f}, '
                  f'Holm(18)={float(pv["holm_completo"]):.3g}')
    controls = load("specificity")
    for tag in ("proximos", "signos"):
        rows = [r for r in controls if r["control"] == tag]
        for r in rows:
            close((int(r["n_exceden"]) + 1) / (int(r["m"]) + 1), r["p"], tag)
        check_family(rows, "holm36", 36)
        c = single(rows, tipo="InN PVALB", contraste="coef")
        result.append(f'  {tag}: {c["n_exceden"]}/{c["m"]} as extreme, '
                      f'Holm(36)={float(c["holm36"]):.4g}')
    for mode in ("conjunto", "dentro"):
        atlas = [r for r in load("seattle") if r["modo"] == mode]
        check_family(atlas, "holm_plan", 4)
        pv = single(atlas, tipo="Pvalb")
        result.append(f'SEA-AD Pvalb {mode}: {pv["personas"]} people, '
                      f'{pv["regiones"]} regions, partial r={float(pv["r"]):.3f}')
    memory = load("memory")
    check_family(memory, "holm8", 8)
    for row in memory:
        close(1 - float(row["mse_final"]) / float(row["mse_base"]),
              row["ganancia"], "Leave-one-person-out gain")
    passed = sum(float(r["holm8"]) < 0.05 for r in memory)
    result.append(f"Memory: {passed}/8 below 0.05 after Holm adjustment.")
    cognition = load("cognition")
    check_family(cognition, "holm8", 8)
    for mode in ("juntas", "dentro"):
        c = single(cognition, grupo=mode, termino="cognicion", eje="VGF_menos_SCG2")
        result.append(f'Peptide contrast vs cognition {mode}: r={float(c["r"]):.3f}')
    peptides = load("peptides")
    check_family(peptides, "holm16", 16)
    c = single(peptides, escala="todos_autores", contraste="VGF_menos_SCG2", term="media")
    result.append(f'Peptide group contrast: {100 * (2**float(c["b"]) - 1):+.2f}%')
    for measure in ("ARN", "pico"):
        x = single(load("paired"), tipo="PVALB", medida=measure)
        result.append(f'Paired Chicago PVALB {measure}: {float(x["b"]):+.2f} percentage points')
    rec = single(load("reconstruction"), escala="float_separa")
    result.append(f'Published RNA slopes reproduced: {rec["iguales"]}/{rec["filas"]}')
    return result


if __name__ == "__main__":
    print(*audit(), sep="\n")
    print("Aggregate checks passed. Individual-level models were not refit.")
