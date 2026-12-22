"""Read the two processed GEO objects and form class-specific pseudobulks in memory."""

import csv
import hashlib
import mmap

import numpy as np
import pandas as pd
import rdata
from scipy import sparse

from uk_inputs import get_file

SIG = "b0eff87ea59e5cf7c236e25a6d0bfc80d8be55fb35f9b4f132adf06486d35c7a"
CLASSES = ("PVALB", "SST", "VIP", "LAMP5")
TARGETS = ("VGF", "SCG2", "CCNT2-AS1", "CCNT2")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def parse_matrix(path):
    # Extract the slots of an R dgCMatrix without allocating a dense matrix.
    with path.open("rb") as f:
        mem = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
    obj = rdata.parser.parse_data(mem, extension=".rds").object
    attrs = obj.attributes
    slots = {}
    while attrs is not None and attrs.info.type.name not in ("NILVALUE", "NIL"):
        key = attrs.tag
        while key.info.type.name == "REF":
            key = key.referenced_object
        require(key.info.type.name == "SYM", "Unexpected slot key")
        slots[str(rdata.conversion.convert(key))] = attrs.value[0]
        attrs = attrs.value[1]
    require({"Dim", "Dimnames", "i", "p", "x"} <= slots.keys(), "Missing slot")
    shape = tuple(map(int, rdata.conversion.convert(slots["Dim"])))
    names = rdata.conversion.convert(slots["Dimnames"])
    genes, nuclei = (pd.Index(np.asarray(a).astype(str)) for a in names)
    require(shape == (len(genes), len(nuclei)), "Wrong matrix dimensions")
    require(genes.is_unique and nuclei.is_unique, "Duplicated labels")
    ix = np.asarray(slots["i"].value, dtype=np.int32)
    ptr = np.asarray(slots["p"].value, dtype=np.int32)
    raw = slots["x"].value
    require(len(ptr) == shape[1] + 1 and ptr[-1] == len(ix) == len(raw), "Wrong sparse shape")
    data = np.empty(len(raw), dtype=np.int32)
    for first in range(0, len(raw), 4_000_000):
        sl = slice(first, first + 4_000_000)
        data[sl] = raw[sl]
        require(data[sl].min() >= 0 and np.array_equal(data[sl], raw[sl]), "Invalid count")
    # CSC genes by nuclei is CSR nuclei by genes after exchanging the axes.
    mat = sparse.csr_matrix((data, ix, ptr), shape=shape[::-1])
    mat.check_format(full_check=True)
    require(mat.has_canonical_format, "Unsorted or duplicate index")
    mat.eliminate_zeros()
    return mat, genes, nuclei


def read_data(root):
    meta = rdata.read_rds(get_file(root, "metadata"))
    mat, genes, nuclei = parse_matrix(get_file(root, "counts"))
    require(meta.index.is_unique and len(meta) == len(nuclei) == 67609, "Metadata size")
    if not meta.index.equals(nuclei):
        if not nuclei.isin(meta.index).all():
            meta = meta.set_index("barcode", verify_integrity=True)
        require(nuclei.isin(meta.index).all(), "Nucleus label mismatch")
        meta = meta.loc[nuclei]
    require(np.array_equal(mat.sum(axis=1).A1, meta.nCount_RNA), "Count mismatch")
    require(np.array_equal(np.diff(mat.indptr), meta.nFeature_RNA), "Detection mismatch")
    require(meta.individual.nunique() == 53 and meta.individual.notna().all(), "Contributor count")
    require(set(meta.diagnosis.astype(str)) == {"AD", "CNTRL"}, "Diagnosis codes")
    require(meta.sex.nunique() == 2 and meta.dataset.nunique() == 3, "Covariate codes")
    return meta, mat, genes


def signature(path, genes):
    require(hashlib.sha256(path.read_bytes()).hexdigest() == SIG, "Signature checksum")
    with path.open(encoding="utf-8") as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    require(len(records) == len({r["gen"] for r in records}) == 200, "Signature size")
    require(not set(TARGETS[:2]).intersection(r["gen"] for r in records), "Target in score")
    arms = [[r["gen"] for r in records if int(r["sentido"]) == side and r["gen"] in genes]
            for side in (1, -1)]
    return arms


def aggregate(meta, x, genes, arms, label, alt=False):
    if alt:
        keep = meta.anno_lvl_1.astype(str).str.contains(f"-{label}-", regex=False)
    else:
        cell = meta.cluster_celltype.astype(str)
        keep = cell.str.startswith("IN-SST-") if label == "SST" else cell.eq("IN-" + label)
    rows = np.flatnonzero(keep.to_numpy())
    sub = meta.iloc[rows]
    ix, keys = pd.factorize(sub.individual, sort=True)
    count = np.bincount(ix)
    add = sparse.csr_matrix((np.ones(len(ix), np.int64), (ix, rows)), shape=(len(keys), len(meta)))
    depth = np.asarray(add @ meta.nCount_RNA.to_numpy(dtype=float))
    require((depth > 0).all(), "Zero library size")
    names = [name for name in TARGETS if name in genes] + arms[0] + arms[1]
    pos = genes.get_indexer(names)
    require(np.all(pos >= 0) and len(set(names)) == len(names), "Overlapping genes")
    # Reduce to the selected columns only after all-gene depth has been verified.
    counts = (add @ x[:, pos]).toarray()
    log = np.log2(0.5 + 1e6 * counts / depth[:, None])
    info = ["diagnosis", "age", "sex", "dataset", "PMD", "pTau"]
    grouped = sub.groupby("individual", observed=True)
    require((grouped[info].nunique(dropna=False) == 1).all().all(), "Inconsistent metadata")
    out = grouped[info].first().loc[keys].reset_index(drop=True)
    out["n"] = count
    out["log_n"] = np.log(count)
    out["log_depth"] = np.log(depth / count)
    out["ad"] = out.diagnosis.eq("AD").astype(float)
    out["sex_code"] = out.sex.astype(str).eq(sorted(meta.sex.astype(str).unique())[1]).astype(float)
    for name in TARGETS:
        out[name] = log[:, names.index(name)] if name in names else np.nan
        out["has_" + name] = counts[:, names.index(name)] > 0 if name in names else False
    if all(name in names for name in TARGETS[:2]):
        out["ratio"] = np.log2((0.5 + counts[:, names.index("VGF")]) /
                               (0.5 + counts[:, names.index("SCG2")]))
    else:
        out["ratio"] = np.nan
    out["has_ratio"] = out.has_VGF & out.has_SCG2
    if min(map(len, arms)) >= 80:
        up, down = (log[:, [names.index(g) for g in arm]].mean(axis=1) for arm in arms)
        out["score"] = up - down
    else:
        out["score"] = np.nan
    return out
