"""Run the six UK checks in PLAN.md. Only aggregate comparisons leave memory."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from uk_read import CLASSES, aggregate, read_data, require, signature

PRIMARY = [("VIP", "ad", "CCNT2-AS1", 1), ("VIP", "ad", "VGF", -1)] + [
    (label, "score", "ratio", 1) for label in CLASSES]
DESCRIPTIVE = [("VIP", "ad", gene, 0) for gene in ("SCG2", "CCNT2")] + [
    (label, "score", gene, 0) for label in CLASSES for gene in ("VGF", "SCG2")]


def holm(p):
    p = np.array(p, float)
    p[~np.isfinite(p)] = 1.0
    order = np.argsort(p)
    result = np.empty_like(p)
    result[order] = np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    return result


def ols(x, y):
    """The contrast of interest is always the last column."""
    n, k = x.shape
    if n - k < 10 or np.linalg.matrix_rank(x) < k:
        return None
    pinv = np.linalg.pinv(x)
    b = pinv @ y
    h = np.einsum("ij,ji->i", x, pinv)
    if np.max(h) >= 1 - 1e-8:
        return None
    delta = pinv[-1, :] * (y - x @ b) / (1.0 - h)
    se = np.linalg.norm(delta)
    if not np.isfinite(se) or se <= 1e-12:
        return None
    change = se * stats.t.ppf(0.975, n - k)
    return dict(df=n-k, estimate=b[-1], se=se, low=b[-1]-change, high=b[-1]+change,
                p=2 * stats.t.sf(abs(b[-1] / se), n-k), max_h=h.max(),
                loo_low=(b[-1] - delta).min(), loo_high=(b[-1] - delta).max())


def fit(data, predictor, outcome, minimum=10, extra=None, omit=None):
    cols = ["age", "sex_code", "log_n", "log_depth"]
    if predictor == "score":
        cols.append("ad")
    if extra:
        cols.append(extra)
    u = data.loc[data.n >= minimum]
    if omit is not None:
        u = u.loc[u.dataset.astype(str) != omit]
    u = u.dropna(subset=cols + [predictor, outcome, "dataset"])
    n = len(u)
    cases = int(u.ad.sum())
    detected = int(u["has_" + outcome].sum())
    info = dict(people=n, AD=cases, CNTRL=n-cases, nuclei=int(u.n.sum()),
                detected=detected, min_n=minimum)
    if n < 20 or min(cases, n-cases) < 5:
        return dict(**info, status="low_support")
    z = u[cols].to_numpy(dtype=float)
    raw = u[predictor].to_numpy(dtype=float)
    if predictor == "score":
        if np.std(raw) < 1e-12:
            return dict(**info, status="constant_score")
        raw = (raw - raw.mean()) / raw.std(ddof=1)
    # The full-fit score scale also applies to the deletion diagnostics.
    sets = pd.get_dummies(u.dataset.astype(str), drop_first=True, dtype=float)
    design = np.column_stack([np.ones(n), z, sets.to_numpy(), raw])
    model = ols(design, u[outcome].to_numpy(dtype=float))
    if model is None:
        return dict(**info, status="non_estimable")
    return dict(**info, **model, status="ok" if detected * 2 >= n else "low_detection")


def run(groups, sources):
    rows = []
    for label, predictor, outcome, direction in PRIMARY + DESCRIPTIVE:
        primary = direction != 0
        modes = [("base", False, {})]
        if primary:
            modes += [("min5", False, dict(minimum=5)), ("min20", False, dict(minimum=20)),
                      ("alternate", True, {}), ("PMD", False, dict(extra="PMD")),
                      ("pTau", False, dict(extra="pTau"))]
            modes += [(f"exclude_{i+1}", False, dict(omit=source)) for i, source in enumerate(sources)]
        for check, alt, args in modes:
            result = fit(groups[label, alt], predictor, outcome, **args)
            rows.append(dict(group=label, predictor=predictor, outcome=outcome, sign=direction,
                             check=check if primary else "describe", **result))
    table = pd.DataFrame(rows)
    base = table.check.eq("base")
    require(base.sum() == 6, "Wrong correction family")
    valid = table.status.eq("ok")
    table.loc[base, "holm6"] = holm(table.p.where(valid, 1.0).loc[base])
    table.loc[base, "confirmed"] = ((table.estimate * table.sign > 0) & valid &
                                     (table.holm6 < 0.05)).loc[base].astype(int)
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("data/uk"))
    parser.add_argument("--signature", type=Path,
                        default=Path(__file__).resolve().parents[2] / "evidence/signature.tsv")
    parser.add_argument("--output", type=Path, default=Path("results/uk"))
    args = parser.parse_args()
    meta, x, genes = read_data(args.cache)
    arms = signature(args.signature, genes)
    print("Source dimensions", x.shape, x.nnz, "signature arms", *map(len, arms), flush=True)
    require(min(map(len, arms)) >= 80, "Insufficient signature coverage")
    groups = {(label, alt): aggregate(meta, x, genes, arms, label, alt)
              for label in CLASSES for alt in (False, True)}
    result = run(groups, sorted(meta.dataset.astype(str).unique()))
    result["up"] = len(arms[0])
    result["down"] = len(arms[1])
    args.output.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.output / "r90_uk_results.tsv", sep="\t", index=False,
                  na_rep="NA", float_format="%.11g", lineterminator="\n")
    print(result.loc[result.check.eq("base")].round(5).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
