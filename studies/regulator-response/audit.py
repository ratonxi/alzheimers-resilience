"""Verify the frozen signs, baseline identities and aggregate support without reading single-cell data."""
import csv
import hashlib
from itertools import product
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "aggregates"
EFFECTS = ("ratio", "score", "VGF", "SCG2", "up", "down")
METHODS = ("authors", "filtered", "markers")
CATEGORIES = ("ratio_only", "score_only", "opposite", "parallel", "neither")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(name, count):
    with (DATA / f"r90_ko_{name}.tsv").open(encoding="utf-8", newline="") as src:
        items = list(csv.DictReader(src, delimiter="\t"))
    require(len(items) == count, "Missing rows in " + name)
    return items


def check_digest():
    paths = set()
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        path = (HERE / name).resolve()
        require(path.is_relative_to(HERE) and path not in paths, "Invalid manifest path")
        require(path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == digest, f"Changed file {name}")
        paths.add(path)
    require(set(DATA.glob("*.tsv")) == {p for p in paths if p.parent == DATA}, "Unlisted table")


def marked(r):
    return ((r["measure"] == "ratio" and r["late"] == "6") or
            (r["measure"] == "score" and r["early"] == "0" and r["late"] == "1"))


def close(x, y):
    require(math.isclose(float(x), float(y), abs_tol=2e-10), "Inconsistent aggregate")


def validate():
    check_digest()
    main = table("wild", 108)
    extra = table("sensitivity", 126)
    positive = [r for r in main if int(r["planned"])]
    expected = set(product(("GABA", "Glut"), (("0", "1", "score"), ("0", "6", "ratio"), ("1", "6", "ratio"))))
    key = lambda w: (w["population"], (w["early"], w["late"], w["measure"]))
    require(len(positive) == 6 and {key(r) for r in positive} == expected, "Prediction grid")
    require(all(int(r["planned"]) == int(r["view"] == "authors" and marked(r)) for r in main), "Plan flag")
    require(all(int(r["lines"]) == 2 for r in main + extra), "Incomplete coverage")
    coverage = table("coverage", 72)
    require(sum(int(r["cells"]) for r in coverage if r["view"] == "authors") == 89695, "Coverage drift")
    require(all(r[k] == "2" for r in coverage for k in ("eligible", "ratios", "scores")), "Missing estimates")
    overlap = table("overlap", 24)
    index = {(r["background"], r["hour"], r["population"], r["view"]): int(r["cells"]) for r in coverage}
    require(len(index) == len(coverage), "Repeated coverage entries")
    for r in overlap:
        for mode, field in zip(METHODS, ["annotated", "filtered", "marked"], strict=True):
            require(index[r["background"], r["hour"], r["population"], mode] == int(r[field]), "Support mismatch")
        close(int(r["overlap"]) / int(r["annotated"]), r["retained"])
        close(int(r["overlap"]) / int(r["marked"]), r["agreement"])
    levels = {(r["background"], r["population"], r["view"], r["hour"]): r for r in table("initial", 117)}
    require(len(levels) == 117, "Repeated baseline rows")
    changes = [r for r in table("changes", 162) if float(r["threshold"]) == 0.25] + table("selection", 63)
    require(len(changes) == 117, "Change grid")
    for r in changes:
        z = (r["background"], r["population"], r["view"])
        require(r["pairs"] == "2" and r["pattern"] in CATEGORIES, "Unpaired comparisons")
        for marker in EFFECTS:
            gap = float(levels[(*z, r["late"])][marker]) - float(levels[(*z, r["early"])][marker])
            close(gap, r[marker + "_difference"])
        close(float(r["up_difference"]) - float(r["down_difference"]), r["score_difference"])
    for r in table("controls", 18):
        require(sum(int(r[c]) for c in CATEGORIES) == int(r["choices"]), "Control count")
    return positive, overlap, changes


if __name__ == "__main__":
    primary, cells, comparisons = validate()
    for row in primary:
        value = float(row["mean"])
        unit = f"{2**value:.4f}x" if row["measure"] == "ratio" else f"{value:+.4f}"
        print(row["population"], f"{row['early']}->{row['late']} h", row["measure"], unit,
              "both lines positive:", bool(int(row["concordant"])))
    print("WT GABA   retained among author labels / agreement among marker calls")
    for row in cells:
        if row["population"] == "GABA" and row["background"] == "WT":
            print(f"{row['hour']} h   {100*float(row['retained']):.2f}% / {100*float(row['agreement']):.2f}%")
    print(f"Checked {len(comparisons)} paired changes against time-specific gaps.")
