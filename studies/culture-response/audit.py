"""Verify the paired culture estimates with Python's standard library. No downloads."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
import csv
from hashlib import sha256
import itertools
from math import fsum, isclose, log2, sqrt
from pathlib import Path
import re
from statistics import fmean, stdev

HERE = Path(__file__).resolve().parent
DATA = HERE / "aggregates"
TIMES = ((0, 1), (0, 6), (1, 6))
CLASSES = ("GABA", "Glut")
POPULATIONS = (*CLASSES, "All")
SCHEMES = ("unweighted", "depth", "markers")
T975 = {19: 2.10092204024, 20: 2.09302405441}  # indexed by n, degrees of freedom n - 1


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verify_files(root=HERE):
    """Check all sealed study files without traversing outside the study."""
    n = 0
    for line in (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        path = (root / name).resolve()
        require(path.is_relative_to(root.resolve()) and path.is_file(), "Unexpected manifest entry")
        require(sha256(path.read_bytes()).hexdigest() == expected, f"Changed file {name}")
        n += 1
    require(n >= 4, "Missing study files")


def read(name, data=DATA):
    with (data / (name + ".tsv")).open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def close(x, y, field):
    require(isclose(float(x), float(y), abs_tol=2e-10, rel_tol=2e-10), f"{field} mismatch")


def sign_flip(values):
    """Exact two-sided paired sign reversal. Evaluate each half separately."""
    a = tuple(float(v) for v in values)
    require(0 < len(a) <= 20, "Unexpected number of pairs")
    target = abs(fsum(a)) - 1e-10
    if target <= 0:
        return 1.0

    def sums(x):
        return [fsum(v * s for v, s in zip(x, signs)) for signs in itertools.product((-1, 1), repeat=len(x))]

    mid = len(a) // 2
    low, high = sums(a[:mid]), sorted(sums(a[mid:]))
    extreme = sum(bisect_right(high, -target - x) + len(high) - bisect_left(high, target - x) for x in low)
    return extreme / 2 ** len(a)


def holm(ps):
    require(all(0 <= p <= 1 for p in ps), "Invalid probability")
    adjusted, prior = [0.0] * len(ps), 0.0
    for rank, i in enumerate(sorted(range(len(ps)), key=ps.__getitem__)):
        prior = max(prior, min(1.0, ps[i] * (len(ps) - rank)))
        adjusted[i] = prior
    return adjusted


def source_design(sources):
    require(len(sources) == 60 and sum(int(s["bytes"]) for s in sources) == 273145521153, "Archive totals")
    series, keys = {}, set()
    for r in sources:
        name, hour = r["pool"], int(r["hour"])
        require(re.fullmatch(r"P(?:0[1-9]|1[0-9]|20)", name), "Pool name")
        require((name, hour) not in keys and hour in (0, 1, 6), "Replicated archive")
        keys.add((name, hour))
        require(series.setdefault(name, r["series"]) == r["series"], "Series switched during collection")
        require(re.fullmatch(r"https://ftp\.ncbi\.nlm\.nih\.gov/geo/samples/GSM[0-9]+nnn/(GSM[0-9]+)/suppl/"
                             r"\1_[A-Za-z0-9_-]+\.tar\.gz", r["url"]), "Unexpected GEO input")
    for field in ("url", "tar_sha256", "h5_sha256", "fragments_sha256"):
        require(len({row[field] for row in sources}) == 60, "Duplicated " + field)
        if field != "url":
            require(all(re.fullmatch("[a-f0-9]{64}", r[field]) for r in sources), "Digest")
    require(len(series) == 20 and len(set(series.values())) == 5, "Incorrect design")
    return series


def collect(data=DATA):
    series = source_design(read("sources", data))
    balance, counts = {}, {}
    for r in read("balance", data):
        key = (r["pool"], r["population"], int(r["hour"]), r["scheme"])
        require(key not in balance and r["series"] == series[key[0]], "Repeated balanced row")
        n, mass = int(r["nuclei"]), float(r["mass"])
        require(0 <= mass <= int(r["nonzero"]) + 1e-6 <= n + 1e-6, "Invalid common weight")
        if mass >= 50:
            close(r["ratio"], float(r["detection"]) + float(r["amount"]), "RNA decomposition")
            require(all(0 <= float(r[k]) <= 1 for k in ("both", "peak", "reference")), "Probabilities")
        balance[key] = r
    for r in read("counts", data):
        pool, label, hour = r["pool"], r["population"], int(r["hour"])
        key = (pool, label, hour)
        require(key not in counts and series[pool] == r["series"], "Repeated count")
        n = int(r["nuclei"])
        require(0 < int(r["VGF"]) + int(r["SCG2"]) <= int(r["umi"]), "Molecule counts")
        close(float(r["up"]) - float(r["down"]), r["score"], "Score")
        for scheme in SCHEMES:
            require(int(balance[(*key, scheme)]["nuclei"]) == n, "Nucleus total")
        if n >= 50:
            b = balance[(*key, "unweighted")]
            close(log2(int(r["VGF"]) / int(r["SCG2"])), b["ratio"], "Raw ratio")
            close(log2(float(r["detected_VGF"]) / float(r["detected_SCG2"])), b["detection"], "Detection ratio")
        counts[key] = r
    require(len(balance) == 540 and len(counts) == 180, "Coverage")
    require(set(counts) == set(itertools.product(series, POPULATIONS, (0, 1, 6))), "Unpaired rows")
    require(sum(int(r["nuclei"]) for r in counts.values() if r["population"] == "All") == 637428,
            "QC nucleus total")
    for pool, pop in itertools.product(series, POPULATIONS):
        for scheme in ("depth", "markers"):
            b = [balance[pool, pop, t, scheme] for t in (0, 1, 6)]
            require(all(int(r["common"]) == int(b[0]["common"]) for r in b), "Inconsistent support")
            for r in b:
                close(r["common"], r["mass"], "Three-time weights")
    return series, counts, balance


def differences(data, label, lo, hi, feature, scheme="unweighted"):
    series, counts, balance = data
    changes = {}
    for pool in sorted(series):
        def value(hour):
            key = (pool, label, hour)
            z = balance[(*key, scheme)]
            if float(z["mass"]) < 50:
                return None
            if feature == "peak_difference":
                return float(z["peak"]) - float(z["reference"])
            if feature == "score":
                return float(counts[key]["score"])
            if feature == "ratio" and scheme == "unweighted":
                return log2(int(counts[key]["VGF"]) / int(counts[key]["SCG2"]))
            return float(z[feature])
        left, right = value(lo), value(hi)
        if left is not None and right is not None:
            changes[pool] = right - left
    return changes


def batch_means(changes, lookup):
    subset = defaultdict(list)
    for pool, y in changes.items():
        subset[lookup[pool]].append(y)
    return {k: fmean(v) for k, v in sorted(subset.items())}


def verify(rows, data):
    require(len(rows) == 18, "Incorrect number of contrasts")
    results = []
    for measure in ("ratio", "score", "peak_difference"):
        records, pvalues = [], []
        for label, (a, b) in itertools.product(CLASSES, TIMES):
            row, = (r for r in rows if (r["measure"], r["population"], int(r["early"]), int(r["late"])) ==
                    (measure, label, a, b))
            delta = differences(data, label, a, b, measure)
            v = list(delta.values())
            n = len(v)
            require(n == int(row["pairs"]) and sum(t > 0 for t in v) == int(row["positive"]), "Paired signs")
            est = fmean(v)
            radius = T975[n] * stdev(v) / sqrt(n)
            p = sign_flip(v)
            for k, x in [("estimate", est), ("lo", est - radius), ("hi", est + radius), ("p", p)]:
                close(row[k], x, k)
            means = batch_means(delta, data[0])
            require(len(means) == 5, "Batch coverage")
            records.append((row, means))
            pvalues.append(p)
        for (r, means), adj in zip(records, holm(pvalues), strict=True):
            close(r["holm6"], adj, "Holm")
            results.append((r, means))
    return results


def main():
    verify_files()
    data = collect()
    rows = verify(read("contrasts"), data)
    print("60 libraries / 20 pools / 5 series. Verified 18 contrasts and three six-test Holm families.")
    for row, means in rows:
        if row["measure"] == "ratio":
            pop, a, b = row["population"], row["early"], row["late"]
            count = sum(x > 0 for x in means.values())
            print(f"{pop} {a}->{b}h  {row['positive']}/{row['pairs']} pools higher, "
                  f"{2**float(row['estimate']):.4f}x, Holm p={float(row['holm6']):.5g}, "
                  f"{count}/5 series higher, series-level sign-flip p={sign_flip(means.values()):.4f}")
    for label in POPULATIONS:
        changes = differences(data, label, 0, 6, "ratio", "markers")
        print(f"Matched {label} 0->6h  {sum(x > 0 for x in changes.values())}/{len(changes)} pools higher, "
              f"{2**fmean(changes.values()):.4f}x")


if __name__ == "__main__":
    main()
