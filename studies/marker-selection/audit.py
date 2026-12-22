"""Recheck aggregate coverage and inference without any of the original cell data."""
import csv
import hashlib
from math import atan2, exp, fsum, isclose, lgamma, log, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIMARY = ("pass_I", "pass_E", "ratio_shift", "score_I", "score_E")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def close(x, y, msg="Inconsistent estimate"):
    require(isclose(float(x), float(y), rel_tol=2e-8, abs_tol=2e-10), msg)


def check_hashes():
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        sha, name = line.split("  ", 1)
        p = (HERE / name).resolve()
        require(p.is_relative_to(HERE) and hashlib.sha256(p.read_bytes()).hexdigest() == sha, name)


def rows(key):
    with (HERE / "aggregates" / ("r90_marker_" + key + ".tsv")).open(encoding="utf-8", newline="") as src:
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


def check():
    check_hashes()
    primary, all_rows, support = [rows(k) for k in ("primary", "checks", "support")]
    lookup = {(r["source"], r["mode"], r["measure"]): r for r in all_rows}
    require(len(lookup) == len(all_rows), "Duplicated test")
    keys = {(r["source"], r["measure"]) for r in primary}
    require(keys == {(s, m) for s in ("UK", "Chicago") for m in PRIMARY} and len(primary) == 10, "Primary coverage")
    adjusted = holm([float(r["p"]) for r in primary])
    for r, value in zip(primary, adjusted, strict=True):
        original = lookup[r["source"], "base", r["measure"]]
        require(all(original[k] == v for k, v in r.items() if k != "holm10"), "Primary table copy")
        require(isclose(value, float(r["holm10"]), rel_tol=2e-9), "Holm family")
    for (s, mode, m), row in lookup.items():
        n = int(row["people"])
        if row["p"] == "NA":
            require(n < 20, "Unexpected missing row")
            continue
        b, se, lo, hi, p = [float(row[k]) for k in ("estimate", "se", "lo", "hi", "p")]
        require(n >= 20 and se > 0 and lo < b < hi, "Invalid interval")
        close(hi + lo, 2*b)
        close(student((hi - lo)/(2*se), n-1), .05, "t interval")
        require(isclose(student(b/se, n-1), p, rel_tol=3e-7), "t probability")
        if m == "ratio_shift":
            def est(key):
                return float(lookup[s, mode, key]["estimate"])
            close(est("kept_log_ratio") - est("author_log_ratio"), b, "Paired ratio shift")
        if m in ("score_I", "score_E"):
            a, z = [lookup[s, mode, "score_" + arm + "_" + m[-1]] for arm in ("up", "down")]
            require(a["people"] == z["people"] == row["people"], "Different score denominators")
            close(float(a["estimate"]) - float(z["estimate"]), b, "Score arm difference")
    coverage = set()
    for r in support:
        key = tuple(r[k] for k in ("source", "mode", "diagnosis", "population"))
        require(key not in coverage, "Repeated coverage")
        coverage.add(key)
        n, selected, both = [int(r[k]) for k in ("labelled", "selected", "both")]
        require(0 <= both <= min(n, selected), "Impossible intersection")
        close(both/n, r["retained"])
        close(both/selected, r["agreement"])
    for source, expected in [("UK", 67609), ("Chicago", 1033470)]:
        total = sum(int(r["labelled"]) for r in support if r["source"] == source and r["mode"] == "base")
        require(total == expected, "Total label counts")
    return primary, len(all_rows), len(support)


if __name__ == "__main__":
    main, checks, coverage = check()
    print("Verified", checks, "estimates and", coverage, "overlap rows")
    for r in main:
        print(f"{r['source']:8} {r['measure']:12} people {int(r['people']):3}  "
              f"estimate {float(r['estimate']):+.5f}  Holm {float(r['holm10']):.5g}")
