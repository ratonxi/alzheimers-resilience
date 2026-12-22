"""Repeat four cross-sex comparisons from the public 5xFAD workbook."""
import argparse
from collections import Counter
import csv
from itertools import combinations
from pathlib import Path
import re
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / "shared-reference"))
from inputs import SEXES, worksheets, require
from products import extract


COLUMNS = dict(W=range(5), D=range(5,10), T=range(10,15), A=range(15,20))
COMPARE = dict(treatment_5xFAD="DA", treatment_WT="WT", genotype_vehicle="WD", genotype_treated="TA")


def original(file, download):
    samples = {}
    for sex, labels, intensities in worksheets(file, download):
        good = []
        for symbol,row in zip(labels,intensities,strict=True):
            if all(x > 0 and np.isfinite(x) for x in row):
                good.append((symbol,row))
        count = Counter(symbol for symbol,_ in good)
        samples[sex] = {k:v for k,v in good if count[k] == 1 and
                        re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", k)}
    keys = sorted(samples["female"].keys() & samples["male"].keys())
    require(len(keys) == 2692, "Matched symbols")
    full = np.log2(np.array([[samples[s][k] for k in keys] for s in SEXES]))
    require(full.shape == (2,len(keys),20), "Intensity layout")
    return keys, full


def cross_products(file, keys):
    """Use a different workbook reader to build a 20 by 20 cross-sex matrix."""
    raw = extract(file)
    require(keys == sorted(set.intersection(*(set(raw[s][3]) for s in SEXES))), "Symbol mismatch")
    values = np.array([raw[s][0][:,[raw[s][3][k] for k in keys]] for s in SEXES])
    for scale, v in (("original",values), ("centered",values-np.median(values,axis=2,keepdims=True))):
        x,y = v-v.mean(axis=1,keepdims=True)
        cross = (x @ y.T)/len(keys)
        for i,j in np.ndindex(cross.shape):
            yield dict(scale=scale, female=int(i), male=int(j), score=cross[i,j])


def delta(x, reference, comparison):
    return x[:,comparison].mean(axis=1)-x[:,reference].mean(axis=1)


def projections(subset, other):
    """Directly recompute the full vector under each of 252 assignments."""
    for k,take in enumerate(combinations(range(10),5)):
        leave = [i for i in range(10) if i not in take]
        yield k, (delta(subset,take,leave)*other).mean()


def adjust(rows):
    bound = 0.
    for rank,row in enumerate(sorted(rows,key=lambda r:r["p_both"])):
        bound = min(1.,max(bound,(len(rows)-rank)*row["p_both"]))
        row["holm4"] = bound


def run(file, out, download):
    keys, full = original(file, download)
    stats, tests, changes, remove = [], [], [], []
    gram = list(cross_products(file, keys))
    for scale, x in (("original",full), ("centered",full-np.median(full,axis=1,keepdims=True))):
        family = []
        for name,(left,right) in COMPARE.items():
            first, second = list(COLUMNS[left]), list(COLUMNS[right])
            vectors = [delta(z,first,second) for z in x]
            a,b = vectors
            effects = a*b
            observed = effects.mean()
            ordered = effects[np.argsort(-np.abs(effects),kind="stable")]
            shared = dict(scale=scale,contrast=name)
            for gene,f,m in zip(keys,a,b,strict=True):
                changes.append(dict(**shared,symbol=gene,female=f,male=m))
            row = dict(**shared,rows=len(keys),score=observed,positive=int((effects>0).sum()),
                       percent_positive=100*(effects>0).mean(),cosine=effects.sum()/(np.linalg.norm(a)*np.linalg.norm(b)),
                       drop1=ordered[1:].mean(),drop10=ordered[10:].mean(),drop50=ordered[50:].mean())
            for h, sex in enumerate(SEXES):
                profile = vectors[1-h]
                near = x[h][:,first+second]
                scores = []
                for index,value in projections(near,profile):
                    tests.append(dict(**shared,sex=sex,index=index,score=value))
                    scores.append(value)
                require(len(scores) == 252 and abs(scores[0]-observed) < 1e-12, "Permutation identity")
                count = int((np.abs(scores) >= abs(observed)-1e-12).sum())
                row["tail_"+sex] = count
                row["p_"+sex] = count/252
                for pos, k in enumerate(first+second):
                    effect = delta(x[h], [j for j in first if j!=k], [j for j in second if j!=k])
                    remove.append(dict(**shared,sex=sex,position=pos,score=np.mean(profile*effect)))
            row["p_both"] = max(row["p_female"], row["p_male"])
            family.append(row)
        adjust(family)
        stats.extend(family)
    for key, rows in (("changes",changes), ("products",gram), ("tests",stats),
                      ("permutations",tests), ("omissions",remove)):
        write(out,key,rows)
    for r in stats:
        print(r["scale"], r["contrast"], *(f"{r[k]:.6g}" for k in
              ("score","percent_positive","drop50","p_female","p_male","holm4")),flush=True)


def write(out, key, rows):
    out.mkdir(exist_ok=True,parents=True)
    path = out / f"agreement_{key}.tsv"
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n", delimiter="\t")
        writer.writeheader()
        for row in rows:
            require(row.keys() == rows[0].keys(), "Output layout")
            writer.writerow({k: format(float(y),".16g") if isinstance(y,(float,np.floating)) else y
                             for k,y in row.items()})
    print(path.name,len(rows),flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workbook", type=Path, default=PROJECT.parent/"mouse-source"/"Data File.xlsx")
    p.add_argument("--out", type=Path, default=PROJECT/"results/mouse-agreement")
    p.add_argument("--download", action="store_true", help="Download the pinned provider file if missing")
    args = p.parse_args()
    run(args.workbook,args.out,args.download)
