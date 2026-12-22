"""Independent aggregate checks for the two-peak analysis. Uses only Python's standard library."""
import csv
import hashlib
from itertools import product
from math import isclose, atan2, exp, fsum, lgamma, log, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(x, y, msg="Inconsistent contrast"):
    require(isclose(float(x), float(y), rel_tol=2e-8, abs_tol=1e-10), msg)


def read(name):
    with (HERE / "aggregates" / (name+".tsv")).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def student(t, df):
    """Two-sided t probability via positive sine-power integral and Simpson quadrature."""
    n = 2048
    width = atan2(sqrt(df), abs(t)) / n
    total = fsum((1 if j in (0, n) else 4 if j % 2 else 2) * sin(j*width)**(df-1)
                 for j in range(n+1)) * width / 3
    normalizer = exp(0.5 * log(pi) + lgamma(df/2) - lgamma((df+1)/2)) / 2
    return min(1., total / normalizer)


def holm(p):
    adjusted = [1.] * len(p)
    floor = 0.
    for i, index in enumerate(sorted(range(len(p)), key=p.__getitem__)):
        floor = max(floor, p[index] * (len(p)-i))
        adjusted[index] = min(1., floor)
    return adjusted


def validate_inference(r):
    n = int(r["units"])
    b, lo, hi, se, p = [float(r[k]) for k in ("estimate", "lo", "hi", "se", "p")]
    close(b, (hi+lo)/2)
    require(lo < b < hi and n >= 3, "Interval")
    close(student((hi-lo)/(2*se), n-1), .05, "t quantile")
    require(isclose(student(b/se, n-1), p, rel_tol=2e-6), "Two-sided probability")


def check():
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        sha, name = line.split("  ", 1)
        p = (HERE / name).resolve()
        require(p.is_relative_to(HERE) and hashlib.sha256(p.read_bytes()).hexdigest() == sha, name)
    main, table, comparisons = [read("r84_joint18_" + key) for key in ("main", "sensitivities", "subtypes")]
    require((len(main), len(table), len(comparisons)) == (6, 192, 3), "Analysis size")
    fields = ("study", "subset", "gene", "mode", "term")
    def key(r):
        return tuple(r[k] for k in fields)
    lookup = {key(r): r for r in table}
    require(len(lookup) == len(table), "Repeated results")
    for r in table:
        validate_inference(r)
        a, b, both, neither = [int(r[k]) for k in ("only_A", "only_B", "both", "neither")]
        require(a+b+both+neither == int(r["nuclei"]), "Disjoint count check")
        require(int(r["A_RNA"]) <= a+both and int(r["B_RNA"]) <= b+both, "Co-detection bounds")
        if r["term"] in ("A_minus_B", "r_A_minus_B"):
            prefix = "" if r["term"] == "A_minus_B" else "r_"
            x, y = [float(lookup[key(r)[:-1] + (prefix+k,)]["estimate"]) for k in ("A", "B")]
            close(x-y, r["estimate"])
    grid = set(product(("Chicago", "PFC"), ("A", "B", "A_minus_B")))
    values = holm([float(r["p"]) if r["supported"] == "True" else 1 for r in main])
    for r, value in zip(main, values, strict=True):
        grid.remove((r["study"], r["term"]))
        require((r["subset"], r["gene"], r["mode"]) == ("all", "ATP8B1", "base"), "Primary subset")
        require(all(lookup[key(r)][k] == v for k, v in r.items() if k != "holm6"), "Primary copy")
        require(isclose(value, float(r["holm6"]), rel_tol=1e-8), "Primary multiplicity")
    require(not grid, "Coverage")
    for r, value in zip(comparisons, holm([float(v["p"]) for v in comparisons]), strict=True):
        validate_inference(r)
        x, y = [float(lookup["PFC", r[k], "ATP8B1", "base", "A"]["estimate"]) for k in ("first", "second")]
        close(x-y, r["estimate"])
        require(isclose(value, float(r["holm3"]), rel_tol=1e-8), "Subtype multiplicity")
    screen = read("screen")
    for r in read("ranks"):
        group = [v for v in screen if v["gen"] == r["gen"]]
        target, = [v for v in group if v["objetivo"] == "True"]
        ref = [float(v["r"]) for v in group if v["objetivo"] == "False" and v[r["control"]] == "True"]
        x = float(target["r"])
        close(x, r["r"])
        require(len(ref) == int(r["con_resultado"]), "Reference coverage")
        require(1 + sum(y >= x for y in ref) == int(r["lugar_positivo"]), "Positive rank")
        require(1 + sum(abs(y) >= abs(x) for y in ref) == int(r["lugar_absoluto"]), "Absolute rank")
    for r in read("initial"):
        group = r["tipo"] if r["tipo"] != "todas" else "all"
        v = lookup.get(("PFC", group, r["gen"], "base", "alone_A"))
        if v:
            close(r["b"], v["estimate"])
    for r in read("coverage"):
        if r["modo"] != "exacta":
            continue
        if r["rs"] == "rs2437035":
            left, right = map(int, r["pico"].split(":")[1].split("-"))
            require(left < int(r["posicion"]) <= right, "Target base")
            overlap = min(int(r["hasta"]), right)-max(left, int(r["desde"]))
            require(overlap == int(r["solape"]) == 198, "Overlap")
        else:
            require(int(r["total"]) == 0, "Other base unexpectedly covered")
    return main, comparisons


def compare_refit(folder):
    """Match the three processed-file refits to the aggregate tables by row and column."""
    for suffix in ("main", "sensitivities", "subtypes"):
        name = "r84_joint18_" + suffix
        published = read(name)
        with (folder / (name + ".tsv")).open(encoding="utf-8", newline="") as src:
            new = list(csv.DictReader(src, delimiter="\t"))
        require(len(published) == len(new), "Row count " + name)
        for i, (a, b) in enumerate(zip(published, new, strict=True), 2):
            require(a.keys() == b.keys(), "Columns " + name)
            for k, v in a.items():
                if b[k] == v:
                    continue
                msg = f"{name}, row {i}, column {k}"
                if k in {"holm3", "holm6", "p"}:
                    require(isclose(float(v), float(b[k]), rel_tol=2e-6), msg)
                elif k in {"lo", "hi", "estimate", "loo_low", "loo_high", "se"}:
                    close(v, b[k], msg)
                else:
                    raise ValueError(msg)
        print(f"Matched {len(new)} rows of {name}.")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refit", type=Path, help="Compare joint.py output to the published tables")
    args = parser.parse_args()
    primary, panel = check()
    if args.refit:
        compare_refit(args.refit)
    print("Verified primary and subtype estimates, deletion intervals, Holm tests and local ranks.")
    for v in primary:
        print(f"{v['study']:8} {v['term']:10} {float(v['estimate']):+.3f} pp  Holm {float(v['holm6']):.5g}")
