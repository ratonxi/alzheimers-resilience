"""Verify the thinning math, baseline counts, decomposition and reported percentage changes."""
import csv
import hashlib
from itertools import product
from math import isclose
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from thinning import RATES, enumerate_probability, probability


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(x, y):
    require(isclose(float(x), float(y), rel_tol=2e-10, abs_tol=1e-8), f"Mismatch {x} vs {y}")


def read(path):
    with path.open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def audit():
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        sha, name = line.split("  ", 1)
        p = (HERE / name).resolve()
        require(p.is_relative_to(HERE) and hashlib.sha256(p.read_bytes()).hexdigest() == sha, name)
    for k, m, rate in product(range(7), range(6), (0., *RATES)):
        close(probability(k, m, rate), enumerate_probability(k, m, rate))
    base = read(HERE.parent / "marker-selection/aggregates/r90_marker_support.tsv")
    pooled = read(HERE / "aggregates/r90_marker_thin_totals.tsv")
    paired = read(HERE / "aggregates/r90_marker_thin_people.tsv")
    groups = ("UK", "Chicago")
    expected = set(product(groups, ("I", "E"), RATES))
    for row in pooled:
        s, c, r = row["source"], row["label"], float(row["rate"])
        expected.remove((s, c, r))
        sub = [v for v in base if (v["source"], v["mode"], v["population"]) == (s, "base", c)]
        n, eligible, initial = [int(row[k]) for k in ("labelled", "eligible", "original")]
        before, lost, gained, after, change = [float(row[k]) for k in ("kept", "lost", "gained", "expected", "change")]
        require(0 < initial <= eligible <= n, "Eligibility totals")
        require(0 <= before <= initial and 0 <= gained <= eligible-initial, "Probability bounds")
        close(n, sum(int(x["labelled"]) for x in sub))
        close(initial, sum(int(x["both"]) for x in sub))
        close(before + lost, initial)
        close(before + gained, after)
        close(gained - lost, change)
        close(change*100/n, row["change_pp"])
        if r == 1:
            close(lost, 0)
            close(gained, 0)
    require(not expected, "Count grid incomplete")
    expected = set(product(groups, ("pass_I_pp", "pass_E_pp", "log2_IE"), RATES))
    for row in paired:
        key = (row["source"], row["outcome"], float(row["rate"]))
        expected.remove(key)
        require(int(row["people"]) == sum(int(row[k]) for k in ("positive", "negative", "ties")), "Sign counts")
        close(float(row["after"]) - float(row["before"]), row["mean"])
        if key[-1] == 1:
            close(row["mean"], 0)
            close(row["people"], row["ties"])
    require(not expected, "Participant grid incomplete")
    return pooled, paired


if __name__ == "__main__":
    totals, results = audit()
    print("Verified 252 small cases,", len(totals), "total rows and", len(results), "person summaries.")
    for row in totals:
        if float(row["rate"]) == .5:
            print(row["source"], row["label"], "original", row["original"],
                  "expected losses and gains", round(float(row["lost"])), round(float(row["gained"])))
    for row in results:
        if row["outcome"] == "log2_IE" and float(row["rate"]) == .5:
            print(row["source"], "apparent ratio change", f"{2**float(row['mean'])-1:+.2%}",
                  "positive", row["positive"], "of", row["people"])
