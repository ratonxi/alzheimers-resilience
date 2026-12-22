"""Read the source matrices for the adult selection check. No row-level output."""
from pathlib import Path
import hashlib
import sys

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

PROJECT = Path(__file__).resolve().parents[2]
KEYS = ["VGF", "SCG2", "GAD1", "GAD2", "SLC32A1", "SLC17A6", "SLC17A7"]
SIG_HASH = "b0eff87ea59e5cf7c236e25a6d0bfc80d8be55fb35f9b4f132adf06486d35c7a"
LIU_HASH = "cf22e207df3893d888a11293938371acdb56a031c0868c71b49844eee909c33c"
LIU_SIZE = 17798635367


def require(q, msg):
    if not q:
        raise ValueError(msg)


def columns(symbols):
    path = PROJECT / "evidence/signature.tsv"
    require(hashlib.sha256(path.read_bytes()).hexdigest() == SIG_HASH, "Changed score")
    sig = pd.read_csv(path, sep="\t")
    require(len(sig) == 200 and sig.gen.is_unique and not set(KEYS) & set(sig.gen), "Signature overlap")
    names = pd.Index(symbols)
    unique = dict(zip(names, range(len(names)), strict=True))
    for k in set(names[names.duplicated(keep=False)]):
        del unique[k]
    require(set(KEYS) <= unique.keys(), "A required target is missing or ambiguous")
    arms = [[unique[k] for k in sig[sig.sentido.eq(s)].gen if k in unique] for s in (1, -1)]
    lengths = [len(v) for v in arms]
    require(min(lengths) >= 80, "Insufficient signature support")
    return np.array([unique[k] for k in KEYS] + arms[0] + arms[1]), tuple(lengths)


def validate(meta, y, arms):
    require(meta.shape[0] == y.shape[0] and y.shape[1] == len(KEYS) + sum(arms), "Array shape")
    require(not meta[["who", "region", "label", "group"]].isna().any().any(), "Empty labels")
    require(set(meta.label) == {"I", "E"}, "Class names")
    same = meta.groupby("who", observed=True)[["group", "age", "sex", "delay"]].nunique(dropna=False)
    require(same.max().max() == 1, "Inconsistent person-level covariates")
    require((y.sum(axis=1) <= meta.umi).all() and (meta.umi >= meta.features).all(), "Counts exceed depth")
    require((y >= 0).all() and y.dtype.kind in "iu", "Invalid molecules")
    print("Neuronal nuclei", len(y), "people", meta.who.nunique(), "marker coverage", arms, flush=True)
    return meta, y, arms


def values(h, key):
    z = h[key]
    if isinstance(z, h5py.Dataset):
        return z.asstr()[:] if z.dtype.kind in "SO" else z[:]
    return pd.Categorical.from_codes(z["codes"][:], categories=values(z, "categories"))


def chicago(path):
    require(path.is_file() and path.stat().st_size == LIU_SIZE, "Expected the July 2025 MIT RNA matrix")
    with path.open("rb") as stream:
        require(hashlib.file_digest(stream, "sha256").hexdigest() == LIU_HASH, "Unexpected input digest")
    with h5py.File(path, "r", rdcc_nbytes=6 << 20) as h:
        ob = h["obs"]
        labels = values(ob, "RNA.Class")
        select = np.isin(labels, ["Inh", "Exc"])
        require(len(labels) == 2263395 and select.sum() == 1033470, "Neuronal label support")
        def take(k):
            return np.asarray(values(ob, k)[select])

        ids, _ = pd.factorize(take("ROSMAP_IndividualID"))
        require(ids.min() >= 0, "Missing study keys")
        meta = pd.DataFrame(dict(who=ids, label=np.where(labels[select] == "Inh", "I", "E"),
                                 group=take("Pathology"), region=take("BrainRegion"), age=take("age_death"),
                                 sex=take("Sex"), delay=take("pmi"), multi=take("LibType") == "snRNA-seq from 10x multiome",
                                 umi=take("total_counts").astype(float), features=take("n_genes_by_counts")))
        require(set(meta.group) == {"nonAD", "earlyAD", "lateAD"} and meta.region.nunique() == 6, "Chicago labels")
        require(meta.who.nunique() == 110 and not meta.isna().any().any(), "Coverage of annotated neurons")
        names = values(h["var"], "_index")
        idx, arms = columns(names)
        x = h["X"]
        ptr = x["indptr"][:]
        require(len(names) == 36601 and len(ptr) == len(labels) + 1 and ptr[-1] == 7040871008, "Unexpected matrix")
        np.testing.assert_array_equal(np.diff(ptr)[select], meta.features)
        y = np.empty((len(meta), len(idx)), np.uint16)
        done = 0
        for start in range(0, len(labels), 4096):
            end = min(start + 4096, len(labels))
            left, right = ptr[start], ptr[end]
            vals = x["data"][left:right]
            positions = x["indices"][left:right]
            require(np.all(vals > 0) and vals.max() < 65536 and np.all(vals == np.floor(vals)), "Molecules")
            mat = sparse.csr_matrix((vals, positions, ptr[start:end+1] - left), shape=(end - start, len(names)))
            require(mat.has_canonical_format, "Unsorted or duplicate columns")
            keep = select[start:end]
            sel = mat[keep]
            stop = done + sel.shape[0]
            np.testing.assert_array_equal(np.asarray(sel.sum(axis=1, dtype=np.int64)).ravel(), meta.umi.iloc[done:stop])
            y[done:stop] = sel[:, idx].toarray()
            done = stop
            if (start // 4096) % 70 == 0:
                print("Chicago", end, done, flush=True)
        require(done == len(y), "Missing selected data")
    return validate(meta, y, arms)


def uk(root):
    sys.path.insert(0, str(PROJECT / "studies/uk-temporal"))
    from uk_read import read_data

    info, mat, names = read_data(root)
    ix, arms = columns(names)
    labels = info.cluster_celltype.astype(str).str.split("-").str[0]
    alternate = info.anno_lvl_1.astype(str).str.split("-").str[0]
    require(set(labels) == {"IN", "EN"} and set(alternate) == {"Inh", "Exc"}, "Unexpected UK cell classes")
    who, _ = pd.factorize(info.individual)
    meta = pd.DataFrame(dict(who=who, label=np.where(labels == "IN", "I", "E"),
                             alternative=np.where(alternate == "Inh", "I", "E"),
                             group=info.diagnosis.astype(str).to_numpy(), age=info.age.to_numpy(dtype=float),
                             sex=info.sex.astype(str).to_numpy(), region=info.dataset.astype(str).to_numpy(),
                             delay=info.PMD.to_numpy(dtype=float, na_value=np.nan), multi=0.0,
                             umi=info.nCount_RNA.to_numpy(dtype=float), features=info.nFeature_RNA.to_numpy(dtype=float)))
    require(meta.groupby("who").region.nunique().max() == 1, "Conflicting UK dataset assignment")
    require((meta.label == "I").sum() == 16218 and (meta.alternative == "I").sum() == 16385, "UK labels")
    return validate(meta, mat[:, ix].toarray(), arms)
