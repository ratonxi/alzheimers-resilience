"""Independent check of the six primary fits, including literal deletion refits."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from uk_read import read_data, signature, require


def calculate(d, x, genes, arms, label, var, target):
    cell = d.cluster_celltype.astype(str)
    select = cell.str.startswith("IN-SST-") if label == "SST" else cell.eq("IN-" + label)
    cols = [genes.get_indexer(arm) for arm in arms]
    rows = []
    for _, idx in d.loc[select].groupby("individual", observed=True).groups.items():
        if len(idx) < 10:
            continue
        sums = np.asarray(x[d.index.get_indexer(idx)].sum(axis=0)).reshape(-1)
        log = np.log2(sums * (1e6 / sums.sum()) + 0.5)
        score = log[cols[0]].mean() - log[cols[1]].mean()
        first = d.loc[idx[0]]
        v = sums[genes.get_loc("VGF")]
        s = sums[genes.get_loc("SCG2")]
        y = log[genes.get_loc(target)] if target != "ratio" else np.log2((v+0.5)/(s+0.5))
        rows.append([first.age, str(first.sex), str(first.dataset), np.log(len(idx)),
                     np.log(sums.sum()/len(idx)), float(first.diagnosis == "AD"), score, y])
    frame = pd.DataFrame(rows, columns=["age", "sex", "source", "n", "depth", "ad", "score", "y"])
    frame["score"] = (frame.score - frame.score.mean()) / frame.score.std()
    adjust = ["sex", "source", "n", "depth", "age"] + (["ad"] if var == "score" else [])
    cov = pd.get_dummies(frame[adjust], columns=["source", "sex"], drop_first=True, dtype=float)
    a = np.column_stack((frame[var].to_numpy(), cov.to_numpy(), np.ones(len(rows))))
    b = frame.y.to_numpy()
    estimate = np.linalg.lstsq(a, b, rcond=None)[0][0]
    loo = np.array([np.linalg.lstsq(np.delete(a, i, 0), np.delete(b, i), rcond=None)[0][0]
                    for i in range(len(rows))])
    # Exact HC3 equals the uncentred sum of squared deletion changes.
    se = float(np.sqrt(np.sum((estimate - loo)**2)))
    df = a.shape[0] - a.shape[1]
    return np.array([len(rows), df, estimate, se, 2 * stats.t.cdf(-abs(estimate/se), df),
                     loo.min(), loo.max()])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("data/uk"))
    parser.add_argument("--signature", type=Path,
                        default=Path(__file__).resolve().parents[2] / "evidence/signature.tsv")
    parser.add_argument("--reference", type=Path, default=Path(__file__).parent /
                        "aggregates/r90_uk_results.tsv")
    args = parser.parse_args()
    t = pd.read_csv(args.reference, sep="\t")
    data = read_data(args.cache)
    arms = signature(args.signature, data[2])
    base = t[t.check == "base"]
    require(len(base) == 6, "Expected six rows")
    for row in base.itertuples(index=False):
        vals = calculate(*data, arms, row.group, row.predictor, row.outcome)
        np.testing.assert_allclose(vals, [row.people, row.df, row.estimate, row.se, row.p,
                                         row.loo_low, row.loo_high], atol=1e-8, rtol=1e-8)
    print("Verified six independent primary fits and their deletion diagnostics.")


if __name__ == "__main__":
    main()
