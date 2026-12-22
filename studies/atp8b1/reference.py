"""Reconstruct the initial PFC screen, sensitivity analyses and 14 nearby-gene estimates."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from read_peaks import prefrontal, require, GENES
from comparison_panel import extra, rows
from joint import holm


def regress(t, x, y, z, by_person=False):
    """OLS using person-level cross-products. Outcomes can have multiple columns."""
    d = pd.DataFrame(np.column_stack([x, y, z]))
    idx = t.who.to_numpy()
    keys = idx if by_person else t.stratum.to_numpy()
    r = (d - d.groupby(keys, sort=False).transform("mean")).to_numpy()
    people, points = np.unique(idx, return_index=True)
    require((idx[1:] >= idx[:-1]).all(), "Group order")
    cross = np.array([block.T @ block for block in np.split(r, points[1:])])
    full = cross.sum(axis=0)
    all_fits = np.concatenate([full[None], full[None]-cross])
    k = r.shape[1] - z.shape[1]
    result = all_fits[:, :k, :k].copy()
    if z.shape[1]:
        a = all_fits[:, :k, k:]
        result -= a @ np.linalg.solve(all_fits[:, k:, k:], a.swapaxes(1, 2))
    b = result[:, 0, 1:] / result[:, 0, :1] * 100
    corr = result[0, 0, 1:] / np.sqrt(result[0, 0, 0] * np.diag(result[0])[1:])
    n = len(people)
    pseudo = n*b[0] - (n-1)*b[1:]
    se = pseudo.std(axis=0, ddof=1)/np.sqrt(n)
    delta = se * stats.t.ppf(.975, n-1)
    return dict(nucleos=len(t), personas=n, estratos=len(np.unique(keys)), informativas=int((cross[:, 0, 0] > 1e-8).sum()),
                r=corr, b=b[0], li=b[0]-delta, ls=b[0]+delta, err=se,
                p=2 * stats.t.sf(abs(pseudo.mean(axis=0)/se), n-1), p_b=2 * stats.t.sf(abs(b[0]/se), n-1))


def confirm(record, results):
    for k, v in results.items():
        if k not in record:
            continue
        baseline = np.asarray(record[k], dtype=float)
        if baseline.ndim == 0:
            baseline = float(baseline)
        np.testing.assert_allclose(v, baseline, atol=2e-8, rtol=2e-6, err_msg="Field " + k)


def detection(umi, amount, k):
    """Probability of at least one target molecule in a subsample without replacement."""
    require((umi >= k).all() and (amount == np.floor(amount)).all(), "Subsample bounds")
    p = np.ones(len(umi))
    for j in range(int(amount.max())):
        seen = amount > j
        p[seen] *= np.maximum(0., 1 - k/(umi[seen]-j))
    return 1-p


def design(d, gene, mode="base", controls=None):
    n = d.umi.to_numpy(float)
    reads = d[gene].to_numpy(float)
    x = d.target_count.to_numpy(float) > 0
    y = (reads > 0).astype(float)
    pk = d.peaks.to_numpy(float)
    frag = d.fragments.to_numpy(float)
    if mode in ("sin_pico", "cuenta_sin"):
        pk = pk - x
    if mode == "cuenta":
        frag = d.sum_atac.to_numpy(float)
    if mode == "cuenta_sin":
        frag = d.sum_atac.to_numpy(float)-d.target_count.to_numpy(float)
    z = np.log10(np.column_stack([n-reads, d.features.to_numpy(float)-y, pk, frag]))
    if mode == "simple":
        z = np.empty((len(x), 0))
    if mode == "calidad":
        z = np.column_stack([z, d.pct_counts_mt, d.pct_counts_rb, d.doublet_score])
    if mode == "cuadrado":
        z = np.column_stack([z, z**2])
    if mode == "vecinas":
        z = np.column_stack([z, *[d[k] > 0 for k in GENES if k != gene]])
    if mode == "ambos_controles":
        z = np.column_stack([z, *[d[controls.loc[controls[k], "pico"]].mean(axis=1)
                                  for k in ("externa", "frecuencia")]])
    if mode == "continua":
        y = np.log2(1 + 1e4 * reads/n) / 100
    if mode.startswith("igual"):
        y = detection(n, reads, int(mode[5:]))
    return x, y, z


def check_profile(t, ref, mode="base", controls=None):
    d = t
    if mode.startswith("igual"):
        d = d.loc[d.umi >= int(mode[5:])]
    x, y, z = design(d, ref["gen"], mode, controls)
    ok = np.isfinite(z).all(axis=1)
    result = regress(d.loc[ok], x[ok], y[ok], z[ok], by_person=(mode == "solo_persona"))
    confirm(ref, result)
    return float(result["p"][0])


def verify(t):
    screen = rows("screen")
    controls = screen.drop_duplicates("pico")
    for gene in GENES:
        ref = screen.loc[screen.gen == gene]
        _, present, z = design(t, gene)
        require(len(ref) == 146, "Reference count")
        for first in range(0, len(ref), 18):
            part = ref.iloc[first:first+18]
            # In this table RNA predicts the peak. r is symmetric, the slope is not.
            peak = t[part.pico].to_numpy(float)
            require((present.sum() == part.X).all(), "RNA detection count")
            np.testing.assert_array_equal(peak.sum(axis=0), part.Y)
            np.testing.assert_array_equal(present @ peak, part.ambos)
            confirm(part, regress(t, present, peak, z))
        print("Verified 146 sites", gene, flush=True)
    for record in rows("initial").to_dict("records"):
        d = t if record["tipo"] == "todas" else t.loc[t.subtype == record["tipo"]]
        check_profile(d, record)
    print("Verified 18 original associations", flush=True)
    for record in rows("checks").to_dict("records"):
        d = t
        key = record["estrato"]
        if key == "edad_grupo":
            d = t.loc[(t.age >= 65) == (record["nivel"] == "65_o_mas")]
        if key == "cohort":
            d = t.loc[t.cohort == record["nivel"]]
        check_profile(d, record, record["modelo"], controls)
    print("Verified 51 sensitivity estimates", flush=True)
    neighbors = rows("nearby")
    p = [check_profile(t, record) for record in neighbors.to_dict("records")]
    np.testing.assert_allclose(holm(p), neighbors.holm_tabla, atol=1e-8, rtol=1e-6)
    ref = rows("differences")
    require(ref.gen.to_list() == [*GENES, "ATP8B1-NEDD4L", "ATP8B1-SEC11C", "NEDD4L-SEC11C"],
            "Difference order")
    counts = t[list(GENES)].to_numpy(float)
    present = (counts > 0).astype(float)
    y = np.column_stack([present, present[:, 0]-present[:, 1], present[:, 0]-present[:, 2],
                         present[:, 1]-present[:, 2]])
    z = np.log10(np.column_stack([t.umi-counts.sum(axis=1), t.features-present.sum(axis=1), t.peaks, t.fragments]))
    result = regress(t, t.target_count > 0, y, z)
    confirm(ref, result)
    np.testing.assert_allclose(holm(result["p"]), ref.holm6, atol=1e-8, rtol=1e-6)
    print("Verified 14 genes and six paired estimates", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pfc", type=Path, required=True)
    args = parser.parse_args()
    verify(prefrontal(args.pfc, extra))
