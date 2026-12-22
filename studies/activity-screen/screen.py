"""Look up RNA responses and audit the complete paired expression screen. Standard library only."""
import argparse
import csv
from collections import Counter
import hashlib
from itertools import product
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "aggregates"
POPULATIONS = ("gaba", "glut", "nefm_detected", "nefm_undetected")
INTERVALS = ("0_1", "0_6", "1_6")
EXPECTED = {(c, t) for c, t in product(POPULATIONS, INTERVALS)}
BASE = "population early late gene pools baseline change se p q_local up down quartile q_screen".split()
EXTRA = "change_B change_F p_BF q_BF lines_agree baseline_supported same_sign p_three q_three signed_minimum q_three_screen".split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as src:
        d = csv.DictReader(src, delimiter="\t")
        require(d.fieldnames == BASE + (EXTRA if path.name.startswith("three_") else []), "Unexpected schema")
        yield from d


def check_digest():
    paths = set()
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        p = (HERE / name).resolve()
        require(p.is_relative_to(HERE) and p not in paths, "Manifest path")
        require(hashlib.sha256(p.read_bytes()).hexdigest() == digest, f"Changed file {name}")
        paths.add(p)
    require(set(DATA.glob("*.tsv")) == {p for p in paths if p.parent == DATA}, "Unlisted tables")


def close(x, y, field):
    require(math.isclose(float(x), float(y), rel_tol=2e-8, abs_tol=1e-12), f"Invalid {field}")


def check_bh(pairs):
    """Given reported (p, q) pairs, recompute the monotone BH adjusted values."""
    prior = 1.
    total = len(pairs)
    for i, (p, q) in enumerate(sorted(pairs, reverse=True)):
        require(0 <= p <= 1 and 0 <= q <= 1, "Invalid probability")
        prior = min(prior, p * total / (total - i))
        close(prior, q, "Benjamini-Hochberg adjustment")


def audit():
    check_digest()
    tests, shared = [], []
    genes, overlaps = set(), set()
    local, cross = Counter(), Counter()
    for pop, time in sorted(EXPECTED):
        p = DATA / f"rna_{pop}_{time}.tsv"
        rows = list(read(p))
        index = {x["gene"]: x for x in rows}
        require(len(index) == len(rows) and len(rows) > 10000, "Duplicate or missing symbols")
        genes.update(index)
        pairs = []
        for x in rows:
            require(x["population"] == pop and x["early"] + "_" + x["late"] == time, "Unexpected comparison")
            n = int(x["pools"])
            require(6 <= n <= 20 and int(x["up"]) + int(x["down"]) <= n, "Pool counts")
            require(int(x["quartile"]) in range(1, 5) and float(x["se"]) >= 0, "Invalid summary")
            pairs.append((float(x["p"]), float(x["q_local"])))
            tests.append((float(x["p"]), float(x["q_screen"])))
        check_bh(pairs)
        if pop not in ("gaba", "glut") or time == "1_6":
            continue
        extra = DATA / f"three_{pop}_{time}.tsv"
        pairs, seen = [], set()
        for x in read(extra):
            name = x["gene"]
            require(name not in seen and name in index, "Symbol linkage")
            seen.add(name)
            require(all(x[k] == index[name][k] for k in BASE), "Mismatch with the full pool screen")
            effects = [float(x[k]) for k in ("change_B", "change_F", "change")]
            agree = min(effects) > 0 or max(effects) < 0
            require(str(agree) == x["same_sign"], "Sign test")
            p3 = max(float(x["p"]), float(x["p_BF"])) if agree else 1.
            close(p3, x["p_three"], "Conjunction")
            close(min(map(abs, effects)) * (1 if effects[2] > 0 else -1), x["signed_minimum"], "Minimum")
            pairs.append((p3, float(x["q_three"])))
            shared.append((p3, float(x["q_three_screen"])))
            local[pop, time] += float(x["q_three"]) < .05
            cross[pop, time] += float(x["q_three_screen"]) < .05
        overlaps.update(seen)
        print(pop, time.replace("_", " to "), "shared", len(seen), "local q<0.05", local[pop, time],
              "global q<0.05", cross[pop, time])
    check_bh(tests)
    check_bh(shared)
    require((len(tests), len(genes), len(shared), len(overlaps)) == (301928, 29156, 70355, 18145), "Coverage changed")
    print("Verified", len(tests), "RNA tests and", len(shared), "three-experiment comparisons")


def select(symbols, populations, intervals, matched=False):
    """Match complete names, ignoring letter case but never merging labels."""
    keys = {x.casefold() for x in symbols}
    for c, t in product(populations, intervals):
        path = DATA / f"{'three' if matched else 'rna'}_{c}_{t}.tsv"
        if not path.is_file() and matched and (t == "1_6" or c not in ("gaba", "glut")):
            continue
        for row in read(path):
            if row["gene"].casefold() in keys:
                yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("genes", nargs="*")
    parser.add_argument("--population", choices=POPULATIONS)
    parser.add_argument("--hours", choices=INTERVALS)
    parser.add_argument("--three", action="store_true", help="Limit to cross-experiment summaries")
    parser.add_argument("--audit", action="store_true", help="Check all tables and adjusted probabilities")
    args = parser.parse_args()
    if args.audit:
        audit()
    if not args.genes:
        if not args.audit:
            parser.error("Pass one or more symbols or --audit")
        return
    pops = [args.population] if args.population else POPULATIONS
    times = [args.hours] if args.hours else INTERVALS
    if args.three and (args.hours == "1_6" or args.population in POPULATIONS[2:]):
        parser.error("--three covers only gaba and glut at 0_1 and 0_6")
    columns = BASE + (EXTRA if args.three else [])
    writer = csv.DictWriter(sys.stdout, fieldnames=columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    hits = set()
    for row in select(args.genes, pops, times, args.three):
        writer.writerow(row)
        hits.add(row["gene"].casefold())
    for name in sorted(set(args.genes)):
        if name.casefold() not in hits:
            print(f"No measured entry for {name} in the chosen comparisons", file=sys.stderr)


if __name__ == "__main__":
    main()
