"""Read the public source files independently and pair assays by exact keys in memory."""
from pathlib import Path
import hashlib

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
GENES = ("ATP8B1", "NEDD4L", "SEC11C")
STARTS = {"Chicago": (57802826, 57801765), "PFC": (57803128, 57801792)}

# Basenames for the processed data. Use the paths indicated in README.md.
FILES = {
    "01.h5ad": (19652181617, "1a8bea9ca589a14b48170913ce8c6d3bae25be807e8232c058d1fd777329949a"),
    "02.h5ad": (17798635367, "cf22e207df3893d888a11293938371acdb56a031c0868c71b49844eee909c33c"),
    "final_atac_data.h5ad": (14508702462, "43f8562faf1e7304a77db82a39358a6e14b0eef6fe4bc299dbfd99a03389422a"),
    "final_rna_data.h5ad": (18439154935, "0c9c23be1b5da253df05608496bc2c01b826eba16fd04f673476fc5eda566970"),
    "neuron_subtype.csv": (59761114, "daed26fb559670348bbf7ab5db431637b539016158da8f43e7b7ce3ab7ae35e7"),
    "TableS1_CohortDemographics.xlsx": (19500, "e49763337eea5f1f4fe8d12f93600447c2fbf798f498fa88b5756cbd926f1a1f"),
}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def checked(folder, key):
    path = (folder / key).resolve()
    size, expected = FILES[key]
    require(not path.is_relative_to(PROJECT) and path.stat().st_size == size, f"Source location or size of {key}")
    with path.open("rb") as f:
        require(hashlib.file_digest(f, "sha256").hexdigest() == expected, f"Input digest of {key}")
    print("Verified", key, flush=True)
    return path


def get(group, column):
    obj = group[column]
    if isinstance(obj, h5py.Dataset):
        return obj.asstr()[:] if obj.dtype.kind in "OS" else obj[:]
    if "categories" in obj:
        return pd.Categorical.from_codes(obj["codes"][:], categories=get(obj, "categories"))
    values = get(obj, "values").astype(object)
    values[obj["mask"][:]] = None
    return values


def encode(*cols):
    index = pd.MultiIndex.from_arrays(cols)
    require(not index.to_frame(index=False).isna().any().any(), "Empty key")
    codes, _ = pd.factorize(index)
    return codes


def windows(atac, study):
    v = atac["var"]
    if study == "Chicago":
        mask = np.asarray(get(v, "Chromosome")) == "chr18"
        ix = np.flatnonzero(mask)
        left = np.asarray(get(v, "Start"), dtype=int)[ix]
        right = np.asarray(get(v, "End"), dtype=int)[ix]
    else:
        pos = [(k, int(name[6:].split("-")[0]), int(name.split("-")[1]))
               for k, name in enumerate(get(v, "_index")) if name.startswith("chr18:")]
        ix, left, right = np.asarray(pos, dtype=int).T
    require((right-left == 500).all() and len(set(left)) == len(ix), "Changing peak coordinates")
    a, b = STARTS[study]
    require(a < 57803261 <= a+500 and b > 57800777 and {a, b} <= set(left), "Coordinates of A and B")
    # Compare midpoints, retaining other peaks within 25 kb of the mean of the two midpoints.
    other = (np.abs(left - (a+b)/2) <= 25000) & ~np.isin(left, [a, b])
    use = [ix[left == a].item(), ix[left == b].item(), *ix[other]]
    require(len(set(use)) == len(use) > 2, "Overlapping peak sets")
    print(study, "additional peaks", len(use)-2, flush=True)
    return np.array(use, dtype=int)


def extract(h, use, cols, study, channel, totals=False):
    """Select rows in matched order and recover true non-zero feature counts in the assay."""
    matrix = h["X"]
    rows, width = matrix.attrs["shape"]
    ptr = matrix["indptr"][:].astype(np.int64)
    require(matrix.attrs["encoding-type"] == "csr_matrix" and len(ptr) == rows+1 and ptr[0] == 0,
            "Expected source CSR layout")
    require(np.all(np.diff(ptr) >= 0) and ptr[-1] == len(matrix["indices"]) == len(matrix["data"]),
            "Sparse row indexing")
    use = np.asarray(use, dtype=np.int64)
    require(len(np.unique(use)) == len(use) and use.min() >= 0 and use.max() < rows, "Repeated rows")
    back = np.full(rows, -1, dtype=np.int32)
    back[use] = np.arange(len(use))
    features = np.full(len(use), -1, dtype=np.int32)
    values = np.empty((len(use), len(cols)), np.float64)
    if totals:
        amounts = np.empty(len(use), np.float64)
    done = 0
    step = 4096
    for i in range(0, rows, step):
        j = min(i+step, rows)
        take = back[i:j] >= 0
        if not take.any():
            continue
        dest = back[i:j][take]
        a, b = ptr[i], ptr[j]
        loc = matrix["indices"][a:b]
        v = matrix["data"][a:b]
        require(np.isfinite(v).all() and (v >= 0).all() and loc.min() >= 0 and loc.max() < width,
                "Invalid sparse coordinate")
        m = sparse.csr_matrix((v, loc, ptr[i:j+1]-a), shape=(j-i, width))[take].astype(np.float64)
        m.sum_duplicates()
        m.eliminate_zeros()
        features[dest] = np.diff(m.indptr)
        if totals:
            amounts[dest] = np.asarray(m.sum(axis=1)).ravel()
        values[dest] = m[:, cols].toarray()
        done += len(dest)
        if i % (80*step) == 0:
            print(study, channel, j, rows, done, flush=True)
    require(done == len(use) and (features >= 0).all(), "Incomplete selection")
    return (values, features, amounts) if totals else (values, features)


def pair(source, rna, atac, frame):
    genes = pd.Index(get(rna["var"], "_index"))
    col = genes.get_indexer(GENES)
    require((col >= 0).all() and genes.is_unique, "Missing or ambiguous target")
    peaks = windows(atac, source)
    vals, counts = extract(rna, frame.rrow, col, source, "RNA")
    frame[list(GENES)] = vals
    require((frame.features.to_numpy() >= (vals > 0).sum(axis=1)).all(), "RNA feature totals")
    if source == "Chicago":
        require(np.array_equal(counts, frame.features), "Chicago RNA counts")
    atac_values, n = extract(atac, frame.arow, peaks, source, "ATAC")
    frame["A"] = (atac_values[:, 0] > 0).astype(float)
    frame["B"] = (atac_values[:, 1] > 0).astype(float)
    frame["near"] = (atac_values[:, 2:] > 0).mean(axis=1)
    frame["peaks"] = n
    frame = frame.drop(columns=["arow", "rrow"]).sort_values(["who", "stratum"], kind="stable").reset_index(drop=True)
    totals = (len(frame), frame.who.nunique(), frame.stratum.nunique(), int(frame.A.sum()),
              int((frame.ATP8B1 > 0).sum()), int(((frame.ATP8B1 > 0) & (frame.A > 0)).sum()))
    ref = {"Chicago": (86613, 38, 674, 3174, 38797, 1928), "PFC": (373139, 356, 1690, 26261, 207806, 17638)}
    require(totals == ref[source], f"Pairing or counts changed in {source}")
    print(source, "verified paired nuclei", totals, flush=True)
    return frame


def prefrontal(root, extra=None):
    demo = pd.read_excel(checked(root, "TableS1_CohortDemographics.xlsx"), engine="calamine")
    labels = pd.read_csv(checked(root, "neuron_subtype.csv"), low_memory=False)
    hb = demo.BrainBank.eq("HBCC")
    demo["key"] = np.where(hb, "HBCC-" + demo.SampleID.astype(str), demo.SampleID.astype(str))
    demo["cohort"] = np.where(hb, "HBCC", "NABEC")
    sample = demo.set_index("key")
    require(sample.index.is_unique, "Ambiguous sample mapping")
    require(labels.SampleID.nunique() == 357 and len(labels) == 1501089, "PFC labels")
    keys = pd.Index(labels.cell_barcode + "_" + labels.SampleID)
    require(keys.is_unique and labels.SampleID.isin(sample.index).all(), "PFC row keys")
    with h5py.File(checked(root, "final_rna_data.h5ad"), "r") as rna, \
         h5py.File(checked(root, "final_atac_data.h5ad"), "r") as atac:
        r, a = rna["obs"], atac["obs"]
        x = pd.Index(get(r, "_index"))
        y = pd.Index(pd.Series(get(a, "barcode"), dtype=str) + "_" + pd.Series(get(a, "sample_id"), dtype=str))
        require(len(keys) == len(x) == len(y) and x.is_unique and y.is_unique, "Ambiguous assay keys")
        ir, ia = x.get_indexer(keys), y.get_indexer(keys)
        require(min(ir.min(), ia.min()) >= 0, "Incomplete pairing")
        for group, order, key in [(r, ir, "SampleID"), (a, ia, "sample_id")]:
            require(np.array_equal(np.asarray(get(group, key)).astype(str)[order], labels.SampleID),
                    "Inconsistent samples")
            ty = pd.Series(np.asarray(get(group, "cell_type"))[order]).astype(str).str.strip().str.lower()
            require(ty.eq(labels.cell_type.str.strip().str.lower()).all(), "Label mismatch")
        keep = labels.cell_type.eq("ExN").to_numpy()
        z = labels.loc[keep].reset_index(drop=True)
        rr, aa = ir[keep], ia[keep]
        q = pd.DataFrame(dict(rrow=rr, arow=aa, who=encode(z.SampleID), subtype=z.ExN_subtype,
                              stratum=encode(z.SampleID, z.ExN_subtype),
                              age=z.SampleID.map(sample.Age), cohort=z.SampleID.map(sample.cohort),
                              umi=np.asarray(get(r, "total_counts"), float)[rr],
                              features=np.asarray(get(r, "n_genes_by_counts"), float)[rr],
                              fragments=np.asarray(get(a, "Unique_nr_frag"), float)[aa]))
        require(not q.isna().any().any() and q.subtype.nunique() == 5, "PFC covariates")
        if extra is not None:
            return extra(rna, atac, q)
        return pair("PFC", rna, atac, q)


def multi(h, mode):
    ob = h["obs"]
    lib = get(ob, "LibType")
    keep = pd.Series(lib).astype(str).str.lower().str.contains("multiome").to_numpy()
    keys = ["Sample", "_index", "Study", "BrainRegion", "ROSMAP_IndividualID", "Sex", "Pathology",
            "age_death", "pmi", mode+".Class", mode+".Subtype"]
    d = pd.DataFrame({k: np.asarray(get(ob, k))[keep] for k in keys})
    d.columns = ["specimen", "key", "study", "area", "person", "sex", "status", "age", "delay", "kind", "subtype"]
    d["row"] = np.flatnonzero(keep)
    d["technology"] = np.asarray(lib)[keep]
    require(not d[["specimen", "key", "person"]].isna().any().any(), "Empty pairing keys")
    return d.loc[~d.duplicated(["specimen", "key"], keep=False)]


def chicago(root):
    with h5py.File(checked(root, "02.h5ad"), "r") as rna, h5py.File(checked(root, "01.h5ad"), "r") as atac:
        r, a = multi(rna, "RNA"), multi(atac, "ATAC")
        pairs = r.merge(a, on=["specimen", "key"], how="inner", suffixes=("_r", "_a"), validate="one_to_one")
        require(len(pairs) == 288480, "Unexpected multiome pairing")
        for field in ("person", "area", "sex", "status"):
            require(pairs[field+"_a"].eq(pairs[field+"_r"]).all(), "Discordance in " + field)
        for field in ("age", "delay"):
            require(np.allclose(pairs[field+"_a"], pairs[field+"_r"], rtol=0, atol=1e-4), "Covariate mismatch")
        citation = (pairs.study_r.eq("Xiong et al., Cell, 2023.") &
                    pairs.study_a.eq("Xiong et al., 2023, Cell") & pairs.area_r.eq("PFC"))
        require(citation.sum() == 97071 and pairs.study_a.ne(pairs.study_r).eq(citation).all(), "Study alias")
        p = pairs.loc[pairs.kind_r.eq("Exc") & pairs.kind_a.eq("Exc")].reset_index(drop=True)
        rr, aa = p.row_r.to_numpy(), p.row_a.to_numpy()
        strata = encode(p.person_r, p.specimen, p.area_r, p.study_r, p.technology_r, p.technology_a, p.subtype_r)
        q = pd.DataFrame(dict(rrow=rr, arow=aa, who=encode(p.person_r), subtype=p.subtype_r, stratum=strata,
                              umi=np.asarray(get(rna["obs"], "total_counts"), float)[rr],
                              features=np.asarray(get(rna["obs"], "n_genes_by_counts"), float)[rr],
                              fragments=np.asarray(get(atac["obs"], "nFrags"), float)[aa]))
        require(not q.isna().any().any(), "Chicago covariates")
        return pair("Chicago", rna, atac, q)
