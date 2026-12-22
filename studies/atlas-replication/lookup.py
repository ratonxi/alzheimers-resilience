"""Explore the aggregate atlas screen offline. Requires only Python 3.10+."""

import argparse
import csv
from pathlib import Path
import math
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "aggregates"
SIDES = ("seattle", "chicago")
SHARED = ("vip", "sst", "pvalb", "lamp5")
STAGES = ("late", "early")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def all_tables():
    for stage in STAGES:
        for atlas in SIDES:
            for cell in SHARED + (("exc", "inh") if atlas == "chicago" else ()):
                yield stage, atlas, cell, DATA / f"r90_screen_{atlas}_{cell}_{stage}.tsv"


def bh(values):
    """Benjamini-Hochberg adjustment, preserving original order and ties."""
    n = len(values)
    result = [1.] * n
    bound = 1.
    for rank, i in enumerate(sorted(range(n), key=values.__getitem__, reverse=True)):
        p = values[i]
        require(0 <= p <= 1, "Invalid probability")
        bound = min(bound, n * p / (n - rank))
        result[i] = bound
    return result


def same(a, b):
    return math.isclose(a, b, rel_tol=2e-9, abs_tol=1e-14)


def inspect(genes, check=False, stage="both", group="all"):
    """Read each table once. In full audit mode recompute both FDR scopes."""
    requested = set(genes)
    found, stack, screen_p, screen_q = [], {}, [], []
    for phase, atlas, cell, path in all_tables():
        if not check and (stage not in ("both", phase) or group not in ("all", cell)):
            continue
        p, q, symbols = [], [], set()
        for row in rows(path):
            gene = row["gene"]
            if gene in requested and stage in ("both", phase) and group in ("all", cell):
                found.append(dict(stage=phase, atlas=atlas, cell=cell, **row))
            if not check:
                continue
            require(gene not in symbols, "Duplicate symbol")
            symbols.add(gene)
            effect, err, pv, local = (float(row[k]) for k in ("estimate", "se", "p", "q_local"))
            require(err > 0 and float(row["low"]) < effect < float(row["high"]), "Invalid interval")
            p.append(pv)
            q.append(local)
            screen_p.append(pv)
            screen_q.append(float(row["q_screen"]))
            if cell in SHARED:
                by_source = stack.setdefault((phase, cell, gene), {})
                by_source[atlas] = (effect, pv, local)
        if check:
            require(all(same(a,b) for a,b in zip(bh(p), q)), f"Local FDR mismatch in {path.name}")
            print(f"{path.stem:34} {len(p):6} tests", file=sys.stderr)
    if check:
        require(len(screen_p) == 421036, "Incomplete screen")
        require(all(same(a,b) for a,b in zip(bh(screen_p), screen_q)), "Screen FDR mismatch")
        compare_atlases(stack)
    return found


def compare_atlases(stack):
    ref = {r["fase"]: r for r in rows(DATA / "r90_vip_familias.tsv")}
    all_p = []
    for phase in STAGES:
        p = []
        agreed = local_both = agree_both = 0
        for (stage, cell, gene), data in stack.items():
            if phase != stage or len(data) != 2:
                continue
            (b1, p1, q1), (b2, p2, q2) = (data[key] for key in SIDES)
            concordant = b1 * b2 > 0
            both = max(q1, q2) < 0.05
            p.append(max(p1, p2) if concordant else 1.0)
            agreed += concordant
            local_both += both
            agree_both += both and concordant
        adjusted = bh(p)
        actual = [len(p), agreed, local_both, agree_both, sum(a < 0.05 for a in adjusted)]
        r = ref[{"early": "temprana", "late": "avanzada"}[phase]]
        fields = ["n", "concordantes", "pasa_local_ambos", "concordantes_locales", "pasa_conjunta"]
        require([int(r[k]) for k in fields] == actual, "Shared screen count mismatch")
        require(same(float(r["menor_bh"]), min(adjusted)), "Joint FDR mismatch")
        print(phase, "shared tests", len(p), "passing conjunction", actual[-1],
              "minimum adjusted p", round(min(adjusted), 6), file=sys.stderr)
        all_p.extend(p)
    require(all(same(float(r["menor_bh_dos"]), min(bh(all_p))) for r in ref.values()),
            "Mismatch across stages")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("genes", nargs="*", help="Exact symbols, e.g. VGF SCG2 CCNT2-AS1")
    parser.add_argument("--stage", choices=("both", *STAGES), default="both")
    parser.add_argument("--cell", choices=("all", *SHARED, "inh", "exc"), default="all")
    parser.add_argument("--audit", action="store_true", help="Recompute all FDR scopes")
    args = parser.parse_args()
    genes = args.genes or ([] if args.audit else ["VGF"])
    data = inspect(genes, args.audit, args.stage, args.cell)
    if data:
        writer = csv.DictWriter(sys.stdout, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
    for symbol in sorted(set(genes) - {r["gene"] for r in data}):
        print(f"No test for {symbol!r} with the selected filters. Check exact case and coverage.",
              file=sys.stderr)


if __name__ == "__main__":
    main()
