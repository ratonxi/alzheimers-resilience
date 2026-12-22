"""Do baseline and response point in opposite directions with disjoint vehicle references?"""
import argparse
from collections import Counter
import csv
import io
from itertools import combinations
from pathlib import Path
import re

import numpy as np
from scipy import stats

from inputs import GROUPS, PROJECT, SEXES, worksheets, require


def mean_product(a, b):
    return float(np.mean(a*b))


def dot_terms(w, d, t, a):
    """Inputs have protein rows and replicate columns. No row-wise tests here."""
    W, D, T, A = (x.mean(axis=1) for x in (w,d,t,a))
    noise_w, noise_d = [float(x.var(axis=1, ddof=1).mean()/x.shape[1]) for x in (w,d)]
    shared = -mean_product(D-W, A-D)
    specific = -mean_product(D-W, (A-D)-(T-W))
    energy = mean_product(D-W, D-W)
    return dict(shared=shared, correction_D=noise_d, corrected=shared-noise_d,
                specific=specific, correction_W=noise_w, adjusted_specific=specific-noise_w-noise_d,
                squared_gap=energy, corrected_squared_gap=energy-noise_w-noise_d)


def partitions(v):
    require(v.shape[1] == 5, "Split size")
    for choice in combinations(range(5), 2):
        other = [j for j in range(5) if j not in choice]
        yield v[:,choice].mean(axis=1), v[:,other].mean(axis=1)


def split_check(w, d, t, a, terms):
    """Direct enumeration is separate from the closed-form variance subtraction."""
    W, T, A = (g.mean(axis=1) for g in (w,t,a))
    basic, interaction, signal = [], [], []
    for first, last in partitions(d):
        basic.append(-mean_product(first-W, A-last))
        for left, right in partitions(w):
            interaction.append(-mean_product(first-left, (A-last)-(T-right)))
            signal.append(mean_product(first-left, last-right))
    require((len(basic), len(interaction), len(signal)) == (10,100,100), "Split counts")
    actual = [np.mean(y) for y in (basic, interaction, signal)]
    expected = [terms[k] for k in ("corrected", "adjusted_specific", "corrected_squared_gap")]
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)
    return dict(split10=actual[0], split100_specific=actual[1], split100_gap=actual[2])


def subsets(x):
    """Assign the first five columns of each partition to D. Identity comes first."""
    require(x.shape[1] == 10, "Permutation width")
    for index, ids in enumerate(combinations(range(10), 5)):
        other = [j for j in range(10) if j not in ids]
        yield index, x[:,ids], x[:,other]


def label_tests(w, d, a, fixed_gap):
    W = w.mean(axis=1)
    result = []
    for index, current, treated in subsets(np.column_stack((d,a))):
        D = current.mean(axis=1)
        effect = treated.mean(axis=1)-D
        shared = -mean_product(D-W, effect)
        corrected = shared - current.var(axis=1, ddof=1).mean()/5
        row = dict(index=index, shared=shared, corrected=corrected)
        for partner, (selector, gap) in fixed_gap.items():
            row[partner] = -mean_product(gap, effect[selector])
        result.append(row)
    require(len(result) == 252, "All allocations")
    return result


def tails(vals):
    v = np.asarray(vals, dtype=float)
    require(len(v) == 252 and np.isfinite(v).all(), "Permutation values")
    x = v[0]
    tolerance = 1e-12 * max(1., abs(x))
    low = int((v <= x+tolerance).sum())
    high = int((v >= x-tolerance).sum())
    p = min(1., 2*min(low,high)/len(v))
    q = np.quantile(v, [.025,.5,.975])
    return dict(value=x, lower_tail=low, upper_tail=high, permutations=len(v), p=p,
                null_min=v.min(), null_025=q[0], null_median=q[1], null_975=q[2], null_max=v.max())


def welch(d, a):
    """Return log2 change and pointwise interval, transformed to percentage units."""
    diff = a.mean()-d.mean()
    weights = np.array([g.var(ddof=1)/len(g) for g in (d,a)])
    se = np.sqrt(weights.sum())
    df = weights.sum()**2 / sum(k**2/(len(g)-1) for k,g in zip(weights,(d,a), strict=True))
    margin = stats.t.ppf(.975,df)*se
    delta = (np.exp2([diff, diff-margin, diff+margin])-1)*100
    return dict(log2_change=diff, se=se, df=df, percent=delta[0], low=delta[1], high=delta[2])


def split_columns(x):
    return tuple(np.split(x, 4, axis=1))


def uniques(labels):
    accepted = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")
    tally = Counter(labels)
    single = {v: i for i,v in enumerate(labels) if accepted.fullmatch(v) and tally[v] == 1}
    multiple = sum(1 for v in labels if accepted.fullmatch(v) and tally[v] != 1)
    return single, multiple


def load(workbook, download):
    frames, stats_table = {}, []
    for sex, labels, vals in worksheets(workbook, download):
        x = np.asarray(vals, dtype=float)
        ok = np.isfinite(x) & (x > 0)
        all20 = ok.all(axis=1)
        required15 = ok[:, list(range(10))+list(range(15,20))].all(axis=1)
        use = [v for v, take in zip(labels, all20, strict=True) if take]
        mapping, duplicates = uniques(use)
        require(len(mapping) > 0 and labels.count("Nampt") == 1, "Coverage")
        original = np.log2(x[all20])
        centered = original-np.median(original, axis=0)
        broader = x[required15].copy()
        # The wild-type treated columns are never used in this sensitivity analysis.
        broader[:,10:15] = 1
        z = x[labels.index("Nampt")]
        nampt = np.log2(z[np.r_[5:10,15:20]])
        require(np.isfinite(nampt).all(), "Nampt group coverage")
        frames[sex] = (split_columns(original), split_columns(centered), split_columns(np.log2(broader)),
                       mapping, nampt)
        stats_table.append(dict(sex=sex, rows=len(x), complete20=all20.sum(), complete15=required15.sum(),
                                rows_with_zero=(x == 0).any(axis=1).sum(), zero_cells=(x == 0).sum(),
                                missing_cells=(~np.isfinite(x)).sum(), negative_cells=(x < 0).sum(),
                                unique_symbols=len(mapping), repeated_rows=duplicates,
                                other_labels=len(use)-len(mapping)-duplicates))
    require(tuple(frames) == SEXES, "Sex order")
    return frames, stats_table


def save(folder, key, rows):
    f = folder / ("reference_" + key + ".tsv")
    text = io.StringIO()
    writer = csv.DictWriter(text, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for r in rows:
        require(set(r) == set(rows[0]), "Record layout")
        writer.writerow({k: format(float(v), ".15g") if isinstance(v, (float,np.floating)) else v
                         for k,v in r.items()})
    content = text.getvalue().encode("utf-8")
    folder.mkdir(exist_ok=True, parents=True)
    if f.exists():
        require(f.read_bytes() == content, "Use a fresh output directory")
    else:
        with f.open("xb") as target:
            target.write(content)
    print(f.name, len(rows), flush=True)


def analyse(workbook, folder, download=False):
    frames, support = load(workbook, download)
    matched = sorted(set(frames["female"][3]).intersection(frames["male"][3]))
    require(len(matched) >= 1, "Cross-sex overlap")
    metrics, skipped, tests, nulls, original = [], [], [], [], []
    for sex, opposite in [("female","male"), ("male","female")]:
        raw, centered, broad, mapping, nampt = frames[sex]
        target = [mapping[v] for v in matched]
        ref, _, _, other, _ = frames[opposite]
        other_gap = (ref[1].mean(axis=1)-ref[0].mean(axis=1))[[other[v] for v in matched]]
        for kind, groups in [("all20",raw), ("centered",centered)]:
            main = dot_terms(*groups)
            metrics.append(dict(sex=sex, analysis=kind, rows=len(groups[0]), **main,
                                **split_check(*groups, main)))
        for i, label in enumerate(GROUPS):
            for j in range(5):
                reduced = list(raw)
                reduced[i] = np.delete(raw[i], j, axis=1)
                skipped.append(dict(sex=sex, group=label, replicate=j+1, **dot_terms(*reduced)))
        w,d,t,a = raw
        base = label_tests(w, d, a, {"opposite": (target,other_gap)})
        robustness = [label_tests(v[0],v[1],v[3],{}) for v in (centered,broad)]
        single = [a0.mean()-d0.mean() for _,d0,a0 in subsets(nampt.reshape(1,10))]
        original.append(dict(sex=sex, **welch(nampt[:5], nampt[5:])))
        for i, r in enumerate(base):
            nulls.append(dict(sex=sex, **r, centered=robustness[0][i]["corrected"],
                              complete15=robustness[1][i]["corrected"], Nampt=single[i]))
        require(np.isclose(base[0]["corrected"], metrics[-2]["corrected"], atol=1e-12), "Identity")
        scoped = [v for v in nulls if v["sex"] == sex]
        for measure, n in [("corrected",len(w)), ("opposite",len(matched)), ("Nampt",1),
                           ("shared",len(w)), ("centered",len(w)), ("complete15",len(broad[0]))]:
            tests.append(dict(sex=sex, statistic=measure, rows=n,
                              **tails([v[measure] for v in scoped]), holm2="NA"))
    for name in ("corrected","opposite","Nampt"):
        u,v = sorted([r for r in tests if r["statistic"] == name], key=lambda r:r["p"])
        u["holm2"] = min(1.,2*u["p"])
        v["holm2"] = max(u["holm2"],v["p"])
    for key, records in [("support",support), ("metrics",metrics), ("omissions",skipped),
                         ("tests",tests), ("permutations",nulls), ("nampt",original)]:
        save(folder,key,records)
    for x in support:
        print(x, flush=True)
    for x in tests:
        print(x["sex"],x["statistic"],x["rows"],*(round(float(x[k]),7) for k in
              ("value","null_median","p")),x["holm2"],flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workbook", type=Path, default=PROJECT.parent/"mouse-source"/"Data File.xlsx")
    p.add_argument("--out", type=Path, default=PROJECT/"results/shared-reference")
    p.add_argument("--download", action="store_true", help="Download the pinned provider file if missing")
    args = p.parse_args()
    analyse(args.workbook,args.out,args.download)
