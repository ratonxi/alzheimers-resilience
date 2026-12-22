"""Read the prefrontal comparison panel for the optional regional follow-up."""
import numpy as np
import pandas as pd

from read_peaks import HERE, get, require, extract

TABLES = HERE / "aggregates"


def rows(tag):
    return pd.read_csv(TABLES / (tag + ".tsv"), sep="\t")


def extra(rna, atac, q):
    ordered = rows("nearby").gen.to_list()
    names = pd.Index(get(rna["var"], "_index"))
    col = names.get_indexer(ordered)
    require(len(ordered) == 14 and (col >= 0).all(), "Local genes")
    controls = rows("screen").drop_duplicates("pico").reset_index(drop=True)
    require(len(controls) == 146 and controls.objetivo.sum() == 1, "Peak count")
    require(controls.externa.sum() == controls.frecuencia.sum() == 50, "Reference panels")
    peaks = pd.Index(get(atac["var"], "_index")).get_indexer(controls.pico)
    require((peaks >= 0).all(), "Reference peak missing")
    for name in ("pct_counts_mt", "pct_counts_rb", "doublet_score"):
        q[name] = np.asarray(get(rna["obs"], name), float)[q.rrow.to_numpy()]
    q[ordered] = extract(rna, q.rrow, col, "PFC", "RNA panel")[0]
    values, n, amounts = extract(atac, q.arow, peaks, "PFC", "ATAC panel", totals=True)
    q["peaks"] = n
    q["sum_atac"] = amounts
    q["target_count"] = values[:, controls.objetivo.to_numpy()].ravel()
    require(np.array_equal((values > 0).sum(axis=0), controls.exn), "Unexpected detection")
    q = q.drop(columns=["arow", "rrow"])
    f = pd.DataFrame(values > 0, columns=controls.pico.to_list())
    return pd.concat([q, f], axis=1).sort_values(["who", "stratum"], kind="stable").reset_index(drop=True)
