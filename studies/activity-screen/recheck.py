"""Verify the screen from checksummed 10x inputs and the two earlier public studies."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import stats

import screen

PROJECT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(PROJECT), str(PROJECT / "studies/culture-response")]
from cultures import inputs, sample_map
import refit
import audit as pools


def earlier_sources(cache):
    """Use only previously verified local archives and matrices, with no network access."""
    files = list(inputs(cache, False))
    samples = sample_map(next(k for k in files if "series_matrix" in k.name))
    fpkm = pd.read_csv(next(k for k in files if ".fpkm." in k.name), sep="\t", index_col=0)
    screen.require(fpkm.shape == (42315, 30) and fpkm.index.is_unique, "FPKM matrix")
    out = {}
    for hour, bh, fh in [(1, "1hr", "45min"), (6, "4hr", "4hr")]:
        table = next(k for k in files if "KCl-" + bh + "-vs" in k.name)
        b = pd.read_csv(table, sep="\t", low_memory=False, keep_default_na=False, na_values=["", "NA", "NaN"]).set_index("Gene")
        screen.require(b.index.is_unique and b["p"].between(0, 1).all(), "4G source")
        first = pd.DataFrame(dict(B=np.where(b["UP.or.dn"].eq("UP"), 1., -1.) * np.log2(b["FC__" + bh + "/0hr"]),
                                  p_b=b["p"], start_B=b["RPKM_QD.geo.Mean_0hr"]))
        for c, name in (("gaba", "GABA"), ("glut", "Glu")):
            def at(time):
                ids = [samples[k, name, time, j+1] for k, n in [("H1", 3), ("F2", 2)] for j in range(n)]
                return fpkm[ids].to_numpy(dtype=float)
            early = at("0hr")
            delta = np.log2(1 + at(fh)) - np.log2(1 + early)
            avg = delta.mean(axis=1)
            err = delta.std(axis=1, ddof=1) / np.sqrt(5.)
            t = np.divide(avg, err, where=err > 1.e-10, out=np.full_like(avg, np.nan))
            second = pd.DataFrame(dict(F=avg, p_f=2*stats.t.sf(np.abs(t), 4), start_F=early.mean(axis=1),
                                       agreement=delta[:, :3].mean(axis=1)*delta[:, 3:].mean(axis=1) > 0),
                                  index=fpkm.index)
            joint = first.join(second, how="inner", validate="one_to_one")
            same = (joint.B * joint.F) > 0
            valid = np.isfinite(joint.p_b) & np.isfinite(joint.p_f)
            joint["p_BF"] = np.where(valid & same, np.maximum(joint.p_b, joint.p_f), 1.)
            joint["q_BF"] = stats.false_discovery_control(joint.p_BF)
            joint["lines_agree"] = same & joint.agreement
            joint["baseline_supported"] = valid & (joint.start_F >= 1.) & (joint.start_B >= 1.)
            out[c, hour] = joint
    return out


def check_earlier(cache):
    original = earlier_sources(cache)
    for (c, h), prior in original.items():
        path = screen.DATA / f"three_{c}_0_{h}.tsv"
        tab = pd.read_csv(path, sep="\t", index_col="gene", keep_default_na=False)
        joined = prior.loc[tab.index]
        for x, k in [("change_B", "B"), ("change_F", "F"), ("p_BF", "p_BF"), ("q_BF", "q_BF")]:
            np.testing.assert_allclose(tab[x], joined[k], rtol=2e-8, atol=1e-10)
        for k in ("lines_agree", "baseline_supported"):
            np.testing.assert_array_equal(tab[k], joined[k])
        full = pd.read_csv(screen.DATA / f"rna_{c}_0_{h}.tsv", sep="\t", usecols=["gene"], keep_default_na=False)
        screen.require(set(tab.index) == set(prior.index).intersection(full.gene), "Missing cross-study labels")
        print("Checked earlier studies", c, h, len(tab), flush=True)


def pool_vectors(cache):
    sources = pools.read("sources")
    pools.source_design(sources)
    reference = None
    vectors = {}
    for info in sources:
        name = refit.obtain(cache, info, False)
        genes, sums = refit.parse(name, wide=True)
        if reference is None:
            reference = genes
        screen.require(reference == genes, "Nonidentical feature axes")
        p, h = info["pool"], int(info["hour"])
        for c, (n, v) in sums.items():
            if n >= 50:
                vectors.setdefault((c, h), {})[p] = v
        if h == 6:
            print("Read", p, flush=True)
    return pd.Index(reference), vectors


def check_pools(genes, vectors):
    unique = ~genes.duplicated(keep=False)
    for c, time in sorted(screen.EXPECTED):
        a, b = map(int, time.split("_"))
        keep = sorted(set(vectors[c, a]) & set(vectors[c, b]))
        y, z = [np.stack([vectors[c, h][p] for p in keep]) for h in (a, b)]
        ok = unique & (((y >= 2).sum(axis=0) >= len(keep)/2) | ((z >= 2).sum(axis=0) >= len(keep)/2))
        u, v = [np.log2(0.5 + x[:, ok] * (1.e6 / x.sum(axis=1)[:, None])) for x in (y, z)]
        measured = pd.read_csv(screen.DATA / f"rna_{c}_{time}.tsv", sep="\t", keep_default_na=False)
        screen.require(genes[ok].equals(pd.Index(measured.gene)), "Gene support or ordering")
        delta = v - u
        means = u.mean(axis=0)
        effect = delta.mean(axis=0)
        se = delta.std(axis=0, ddof=1) / np.sqrt(len(keep))
        p = 2*stats.t.sf(np.abs(np.divide(effect, se, out=np.zeros_like(effect), where=se > 1e-12)), len(keep)-1)
        for key, x in [("pools", len(keep)), ("up", (delta > 0).sum(axis=0)), ("down", (delta < 0).sum(axis=0)),
                       ("quartile", pd.qcut(means, 4, labels=False) + 1), ("baseline", means), ("change", effect),
                       ("se", se), ("p", p)]:
            np.testing.assert_allclose(measured[key].to_numpy(), x, rtol=2e-8, atol=2e-10)
        print("Verified", c, time, len(measured), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geo", type=Path, help="Cache prepared with cultures.py")
    parser.add_argument("--pools", type=Path, help="Cache of all 60 HDF5 files or original archives")
    args = parser.parse_args()
    if args.geo is None and args.pools is None:
        parser.error("Choose --geo, --pools or both")
    screen.audit()
    if args.geo is not None:
        check_earlier(args.geo)
    if args.pools is not None:
        screen.require(not args.pools.resolve().is_relative_to(PROJECT), "Separate cache required")
        check_pools(*pool_vectors(args.pools))
