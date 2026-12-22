"""Selection checks proposed after the main results. See FOLLOWUP.md."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from uk_read import read_data, require
from uk_analysis import ols


GENES = ["VGF", "CCNT2-AS1", "SCG2"]


def capture(d, x, genes, alternate):
    keep = (d.anno_lvl_1.astype(str).str.contains("-VIP-", regex=False)
            if alternate else d.cluster_celltype.astype(str).eq("IN-VIP"))
    a = d[["age", "sex", "dataset", "pTau", "diagnosis"]].copy()
    a["n"] = 1
    a["n_vip"] = keep.astype(int)
    a["total"] = d.nCount_RNA.astype(np.int64)
    a["total_vip"] = a.total * keep
    for name in GENES:
        a[name] = x[:, genes.get_loc(name)].toarray().ravel()
        a[name + "_vip"] = a[name] * keep
    sums = [c for c in a.columns if c not in ("age", "sex", "dataset", "pTau", "diagnosis")]
    out = a.groupby(d.individual, observed=True).agg({
        c: ("sum" if c in sums else "first") for c in a.columns}).reset_index(drop=True)
    require(len(out) == 53 and out.n.sum() == 67609, "Incorrect aggregation")
    out["ad"] = out.diagnosis.eq("AD").astype(float)
    out["share"] = 100 * out.n_vip / out.n
    out["share_rna"] = 100 * out.total_vip / out.total
    out["expected"] = stats.binom.sf(9, out.n, out.n_vip.sum() / out.n.sum())
    out["retained"] = out.n_vip.ge(10)
    return out


def contrast(d, y, tag, var, mode, tau=False):
    a = d.copy()
    a["y"] = y
    a = a.dropna(subset=["y"] + (["pTau"] if tau else []))
    z = [np.ones(len(a)), a.age.astype(float),
         pd.get_dummies(a.sex.astype(str), drop_first=True, dtype=float),
         pd.get_dummies(a.dataset.astype(str), drop_first=True, dtype=float)]
    if mode != "basic":
        suffix = "_vip" if mode == "vip" else ""
        n = a["n" + suffix]
        z.extend([np.log(n), np.log(a["total" + suffix] / n)])
    if tau:
        z.append(a.pTau.to_numpy(float))
    z.append(a.ad)
    cases = int(a.ad.sum())
    result = dict(test=tag, target=var, adjustment=mode, people=len(a),
                  AD=cases, CNTRL=len(a)-cases, pTau=int(tau))
    if len(a) < 20 or min(cases, len(a)-cases) < 5:
        return dict(**result, status="low_support")
    m = ols(np.column_stack(z), a.y.to_numpy(float))
    if m is None:
        return dict(**result, status="non_estimable")
    return dict(**result, **m, status="ok")


def study(d):
    fits = []
    for threshold in (0, 500, 1000):
        group = d[d.n >= threshold]
        for share in ("share", "share_rna"):
            fits.append(contrast(group, group[share], f"all_min{threshold}", share, "all"))
        for gene in GENES:
            for tag, column in [("vip_yield", gene + "_vip"), ("all_rna", gene)]:
                y = np.log2(0.5 + 1e6 * group[column] / group.total)
                fits.append(contrast(group, y, f"{tag}_min{threshold}", gene, "all"))
    for gene in GENES:
        vip = d[d.n_vip > 0].copy()
        vip["concentration"] = np.log2(0.5 + 1e6 * vip[gene + "_vip"] / vip.total_vip)
        for threshold in (1, 10):
            group = vip[vip.n_vip >= threshold]
            for mode in ("vip", "basic"):
                fits.append(contrast(group, group.concentration, f"min{threshold}", gene, mode))
        same = vip[(vip.n_vip >= 10) & vip.pTau.notna()]
        for tau in (False, True):
            fits.append(contrast(same, same.concentration, "same_pTau", gene, "vip", tau))
        for depth in (50000, 100000):
            group = vip[vip.total_vip >= depth]
            prob = 100 * stats.hypergeom.sf(0, group.total_vip.to_numpy(np.int64),
                                             group[gene + "_vip"].to_numpy(np.int64), depth)
            fits.append(contrast(group, group.concentration, f"depth{depth}", gene, "vip"))
            fits.append(contrast(group, prob, f"detection{depth}", gene, "vip"))
    return pd.DataFrame(fits)


def summarize(d):
    rows = []
    for dx, a in d.groupby("diagnosis", observed=True):
        rows.append(dict(diagnosis=dx, people=len(a), neuronal_nuclei=int(a.n.sum()),
                         vip_nuclei=int(a.n_vip.sum()), median_neuronal=a.n.median(),
                         median_vip=a.n_vip.median(), mean_pct_vip=a.share.mean(),
                         mean_pct_vip_rna=a.share_rna.mean(), retained=a.retained.sum(),
                         expected_if_common=a.expected.sum(),
                         **{f"min{k}": int((a.n_vip >= k).sum()) for k in (1, 5, 10, 20, 50)}))
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("data/uk"))
    parser.add_argument("--output", type=Path, default=Path("results/uk"))
    args = parser.parse_args()
    data = read_data(args.cache)
    totals, results = [], []
    for alt in (False, True):
        table = capture(*data, alt)
        totals.append(summarize(table).assign(alternate=int(alt)))
        results.append(study(table).assign(alternate=int(alt)))
    args.output.mkdir(parents=True, exist_ok=True)
    for name, tables in [("coverage", totals), ("selection", results)]:
        out = pd.concat(tables, ignore_index=True)
        out.to_csv(args.output / f"r90_uk_{name}.tsv", sep="\t", index=False,
                   na_rep="NA", float_format="%.11g", lineterminator="\n")
    print(pd.concat(totals, ignore_index=True).round(2).to_string(index=False), flush=True)
    print(out[(out.target == "VGF") & (out.alternate == 0)][
        ["test", "adjustment", "people", "estimate", "low", "high"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
