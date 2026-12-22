"""Independent check using Calamine and sample similarities across protein rows."""
import argparse
from collections import Counter
import csv
import io
from pathlib import Path
import re
from math import isclose

import numpy as np
from python_calamine import CalamineWorkbook

from inputs import HERE, PROJECT, SEXES, require, source


def extract(file):
    """Read by header strings, without using the XML reader in the main refit."""
    source(file)
    book = CalamineWorkbook.from_path(str(file))
    data = {}
    for sex, nr in zip(SEXES, (1,2), strict=True):
        header, *rows = book.get_sheet_by_name(f"Supplementary Data {nr}").to_python()
        labels = ["".join(str(s).split()).replace("-", "") for s in header]
        ids = [labels.index("Intensity"+g+str(k)) for g in
               ("WTVeh", "5xFADVeh", "WTP7C3A20", "5xFADP7C3A20") for k in range(1,6)]
        gene = labels.index("Genenames")
        symbols = [str(x[gene]).strip() for x in rows]
        x = np.asarray([[r[i] if r[i] != "" else np.nan for r in rows] for i in ids], dtype=float)
        ok = np.isfinite(x) & (x > 0)
        use = np.all(ok, axis=0)
        single = [g for g,v in zip(symbols, use, strict=True) if v]
        freq = Counter(single)
        key = {g:k for k,g in enumerate(single) if freq[g] == 1 and
               re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*",g)}
        clean = np.log2(x[:,use])
        wider = np.delete(x, np.s_[10:15], axis=0)
        wide = np.log2(wider[:,(np.isfinite(wider) & (wider > 0)).all(axis=0)])
        data[sex] = (clean, clean - np.median(clean,axis=1)[:,None], wide, key,
                     np.log2(x[:,symbols.index("Nampt")]))
    return data


def summaries(path):
    all_data = extract(path)
    for sex, other in [("female","male"), ("male","female")]:
        raw, centered, broad, lookup, nampt = all_data[sex]
        x, _, _, second, _ = all_data[other]
        for tag, values in [("all20",raw), ("centered",centered), ("complete15",broad)]:
            # Remove the across-column mean of each protein. All contrasts sum to zero.
            mat = values-values.mean(axis=0)
            gram = (mat @ mat.T)/mat.shape[1]
            for i,j in zip(*np.triu_indices(len(mat)), strict=True):
                yield sex, tag, int(i), int(j), mat.shape[1], float(gram[i,j])
        genes = sorted(lookup.keys() & second.keys())
        anchor = x[:,[second[k] for k in genes]]
        delta = anchor[5:10].mean(axis=0)-anchor[:5].mean(axis=0)
        scored = raw[:,[lookup[k] for k in genes]]
        ten = list(range(5,10))+list(range(15,20))
        scored = scored[ten]
        effects = (scored-scored.mean(axis=0)) @ delta / len(genes)
        for k,v in enumerate(effects):
            yield sex, "opposite", k, 0, len(genes), float(v)
        # Reconstruct the one-target table independently without exporting individual intensities.
        c = nampt[5:10]
        d = nampt[15:20]
        for i,v in enumerate((c.mean(),d.mean(),c.var(ddof=1),d.var(ddof=1))):
            yield sex, "Nampt_summary", i, 0, 1, float(v)


def run(path, dest):
    text = io.StringIO()
    writer = csv.writer(text, delimiter="\t", lineterminator="\n")
    writer.writerow(["sex", "set", "i", "j", "features", "value"])
    for *fields, v in summaries(path):
        writer.writerow([*fields, format(v, ".15g")])
    body = text.getvalue()
    ref = HERE / "aggregates/reference_products.tsv"
    if ref.is_file():
        with ref.open(encoding="utf-8", newline="") as src:
            original = list(csv.reader(src, delimiter="\t"))
        for a,b in zip(original, csv.reader(io.StringIO(body), delimiter="\t"), strict=True):
            require(a[:-1] == b[:-1] and (a[-1] == b[-1] or
                    isclose(float(a[-1]),float(b[-1]),rel_tol=1e-10,abs_tol=1e-12)), "Product mismatch")
        print("Matched all sample products, cross-sex projections and target summaries.")
    dest.mkdir(exist_ok=True, parents=True)
    file = dest / "reference_products.tsv"
    if file.exists():
        require(file.read_bytes() == body.encode(), "Use a fresh output directory")
    else:
        with file.open("xb") as out:
            out.write(body.encode())
    print(file.name, len(body.splitlines())-1)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workbook", type=Path, default=PROJECT.parent/"mouse-source"/"Data File.xlsx")
    p.add_argument("--out", type=Path, default=PROJECT/"results/shared-reference")
    args = p.parse_args()
    run(args.workbook,args.out)
