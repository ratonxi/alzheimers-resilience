"""Independent refit of SEA-AD regional RNA associations and eight memory models.

No identifier or individual outcome is written. See docs/SEATTLE.md for inputs.
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
from python_calamine import CalamineWorkbook
from scipy import stats

from reproduce import close, load, require, score, signature, single
from sea_inputs import DEFAULT, FOUR, prepare

BASIC = ("age", "female", "education", "braak", "cerad")
MRI = ("right", "cortex", "inferior")
MODEL = BASIC + MRI
RNA = ("age", "female", "pmi", "depth", "log_n", "multi", "rin", "ht", "at8", "plaques", "neun")


def table(path, sheet=0):
    workbook = CalamineWorkbook.from_path(str(path))
    data = workbook.get_sheet_by_index(sheet).to_python()
    return [dict(zip(data[0], row, strict=True)) for row in data[1:]]


def number(value):
    try:
        return float(value)
    except (ValueError, TypeError):
        return math.nan


def annotations(files):
    meta = {}
    for d in table(files["metadata.xlsx"]):
        key = d["Donor ID"]
        require(key and key not in meta and d["Sex"] in ("Male", "Female"), "Metadata keys")
        stage = str(d["Braak"]).split()[-1]
        meta[key] = dict(age=number(d["Age at Death"]), female=int(d["Sex"] == "Female"),
                         pmi=number(d["PMI"]), education=number(d["Years of education"]),
                         braak=["0", "I", "II", "III", "IV", "V", "VI"].index(stage),
                         cerad=["Absent", "Sparse", "Moderate", "Frequent"].index(d["CERAD score"]))
    require(len(meta) == 84, "Cohort size")
    for d in table(files["memory.xlsx"]):
        key = d["Donor ID"]
        require(key in meta, "Cognitive metadata mismatch")
        value = number(d["slope_zmem0"])
        if math.isfinite(value):
            if "memory" in meta[key]:
                close(value, meta[key]["memory"], "Memory slope varies across visits")
            meta[key]["memory"] = value
    for d in table(files["mri.xlsx"]):
        key = d["Donor ID"]
        require(key in meta, "Volume metadata mismatch")
        for side in ("Left", "Right"):
            cortex = number(d[side + " Hemisphere Cortex Volume"])
            inferior = number(d[side + " Inferior Temporal Cortex Volume"])
            if math.isfinite(cortex) and math.isfinite(inferior):
                require("right" not in meta[key] and min(cortex, inferior) > 0, "Hemisphere")
                meta[key].update(right=int(side == "Right"),
                                 cortex=math.log(cortex), inferior=math.log(inferior))
    pathology = {}
    for d in table(files["pathology.xlsx"], 1):
        key = (d["Donor ID"], d["brain region"])
        require(key[0] in meta and key not in pathology and d["analysis region"] == "Grey matter",
                "Neuropathology keys")
        pathology[key] = dict(
            at8=math.log1p(100 * number(d["percent AT8 positive area"])),
            plaques=math.log1p(100 * number(d["percent 6e10 positive area"])),
            neun=math.log1p(number(d["number of NeuN positive cells per area"])))
    require(sum("memory" in r for r in meta.values()) == 69, "Memory coverage")
    require(sum("right" in r for r in meta.values()) == 79, "MRI coverage")
    require(len(pathology) == 758, "Pathology coverage")
    return meta, pathology


def vector(group, key):
    a = group[key]
    if isinstance(a, h5py.Group):
        cats = a["categories"]
        labels = cats.asstr()[:] if cats.dtype.kind in "OS" else cats[:]
        codes = a["codes"][:]
        require(codes.min() >= 0, f"Missing category for {key}")
        return labels[codes]
    return a.asstr()[:] if a.dtype.kind in "SO" else a[:]


def collapse(path, meta, pathology):
    """Stream through the dense pseudobulk table. Retain the signature and two targets."""
    up, down = signature()
    with h5py.File(path, "r") as f:
        data, o = f["X"], f["obs"]
        symbols = list(vector(f["var"], "index"))
        n, g = data.shape
        require(len(symbols) == len(set(symbols)) == g == 36601, "Gene annotation")
        index = {x: j for j, x in enumerate(symbols)}
        use = [s for s in up + down + ("VGF", "SCG2") if s in index]
        cols = np.asarray([index[x] for x in use])
        donor = vector(o, "Donor ID")
        zones = vector(o, "Brain Region")
        method = vector(o, "method")
        nuclei = vector(o, "Number of nuclei")
        rin = np.asarray([number(s) for s in vector(o, "RIN")])
        failed = vector(o, "experiment_component_failed")
        require(failed.dtype.kind == "b" and set(donor) <= set(meta), "Sample mapping")
        # First retain each assay separately for the RIN weighted averages.
        groups = sorted(set(zip(donor, zones, method)))
        lookup = {group: j for j, group in enumerate(groups)}
        ids = np.asarray([lookup[k] for k in zip(donor, zones, method, strict=True)])
        summary = np.zeros((len(groups), len(cols) + 1), dtype=np.int64)
        step = data.chunks[0] * max(1, 200 // data.chunks[0]) if data.chunks else 128
        for start in range(0, n, step):
            stop = min(start + step, n)
            block = data[start:stop]
            counts = block.astype(np.uint32)
            require(np.array_equal(counts, block), "Non-integer RNA input")
            totals = counts.sum(axis=1, dtype=np.int64)
            ix = ~failed[start:stop]
            rows = np.column_stack((totals, counts[:, cols]))
            np.add.at(summary, ids[start:stop][ix], rows[ix])
    merged = defaultdict(list)
    for i, (key, zone, assay) in enumerate(groups):
        keep = (ids == i) & ~failed
        if not keep.any():
            continue
        measured = keep & np.isfinite(rin)
        mean = (np.average(rin[measured], weights=nuclei[measured])
                if measured.any() else math.nan)
        merged[key, zone].append((assay, int(nuclei[keep].sum()), mean, summary[i]))
    # No participant data leaves this function except in-memory rows for model fitting.
    out = []
    person_codes = {name: i for i, name in enumerate(sorted(meta))}
    for (key, zone), rows in sorted(merged.items()):
        n = sum(m for _, m, _, _ in rows)
        if n < 50:
            continue
        totals = sum(row[3] for row in rows)
        library = int(totals[0])
        expr = dict(zip(use, totals[1:].tolist(), strict=True))
        nonmissing = [(m, value) for _, m, value, _ in rows if np.isfinite(value)]
        rin_avg = (sum(m * v for m, v in nonmissing) / sum(m for m, _ in nonmissing)
                   if nonmissing else math.nan)
        ratio = math.log2((expr["VGF"] + .5) / (expr["SCG2"] + .5))
        out.append(dict(
            meta[key], **pathology.get((key, zone), {}), person=person_codes[key], zone=zone,
            depth=math.log(library/n), log_n=math.log(n), rin=rin_avg,
            multi=sum(m for a, m, _, _ in rows if a == "10xMulti") / n,
            ht=sum(m for a, m, _, _ in rows if a == "10xV3.1_HT") / n,
            coef=ratio, GABA240_100=score(expr, library)))
    return out


def complete(rows, columns):
    return [row for row in rows if all(np.isfinite(row.get(k, np.nan)) for k in columns)]


def array(rows, cols):
    return np.array([[r[k] for k in cols] for r in rows], dtype=float)


def residualize(z, v):
    return v - z @ np.linalg.lstsq(z, v, rcond=1e-10)[0]


def regional(rows, within):
    sample = complete(rows, RNA)
    if within:
        ids = [r["person"] for r in sample]
        sample = [r for r in sample if ids.count(r["person"]) > 1]
    people, group = np.unique([r["person"] for r in sample], return_inverse=True)
    zones, area = np.unique([r["zone"] for r in sample], return_inverse=True)
    y = array(sample, ("GABA240_100", "coef"))
    z = np.column_stack((array(sample, RNA), np.eye(len(zones))[area, 1:]))
    if within:
        # Removing a whole donor leaves all other within-person means unchanged.
        for i in range(len(people)):
            sel = group == i
            y[sel] -= y[sel].mean(axis=0)
            z[sel] -= z[sel].mean(axis=0)
        z = z[:, np.linalg.norm(z, axis=0) > 1e-9]
    else:
        z = np.column_stack((z, np.ones(len(sample))))
    fits = []
    for omit in range(-1, len(people)):
        keep = group != omit
        x, target = residualize(z[keep], y[keep]).T
        fits.append(x @ target / (x @ x))
        if omit == -1:
            rho = (x @ target) / (np.linalg.norm(x) * np.linalg.norm(target))
    m = len(people)
    pseudo = m * fits[0] - (m-1) * np.asarray(fits[1:])
    se = pseudo.std(ddof=1) / math.sqrt(m)
    crit = stats.t.ppf(.975, m-1)
    return dict(n=len(sample), personas=m, regiones=len(zones), r=rho, b=fits[0],
                li=fits[0] - crit*se, ls=fits[0] + crit*se,
                p=2 * stats.t.sf(abs(fits[0]/se), m-1))


def memory(rows, target, adjust=MODEL, rank=True, predict=True):
    """HC3 inference and a genuinely held-out rank for each prediction."""
    n = len(rows)
    require(n >= 20, "Insufficient people")
    require(len({r["person"] for r in rows}) == n, "Repeated person in memory model")
    x, y = array(rows, (target, "memory")).T
    if rank:
        x = (stats.rankdata(x) - .5) / n
    z = array(rows, adjust)
    z = np.column_stack((np.ones(n), (z - z.mean(axis=0)) / z.std(axis=0)))
    a, b = residualize(z, np.column_stack([x, y])).T
    beta = (a @ b) / (a @ a)
    rho = a @ b / (np.linalg.norm(a) * np.linalg.norm(b))
    design = np.column_stack((z, x))
    df = n - np.linalg.matrix_rank(design)
    q = np.linalg.qr(design, mode="reduced")[0]
    hat = np.sum(q*q, axis=1)
    require(df >= 10 and np.max(hat) < 1 - 1e-10, "Unstable fit")
    robust = np.linalg.norm(a * (b - beta * a) / (1 - hat)) / (a @ a)
    crit = stats.t.ppf(.975, df)
    output = dict(n=n, parcial=rho, beta=beta, hc3=robust,
                  li=beta-crit*robust, ls=beta+crit*robust,
                  p=2 * stats.t.sf(abs(beta/robust), df))
    if not predict:
        return output
    errors = []
    raw = array(rows, (target,)).ravel()
    for i in range(n):
        train = np.arange(n) != i
        # The scaling of nuisance terms uses only the training subset.
        w = array(rows, adjust)
        w = (w - w[train].mean(axis=0)) / w[train].std(axis=0)
        base = np.column_stack((np.ones(n), w))
        xv = raw.copy()
        if rank:
            xv[train] = (stats.rankdata(raw[train]) - .5) / (n - 1)
            xv[i] = (sum(raw[train] < raw[i]) + .5 * sum(raw[train] == raw[i])) / (n - 1)
        full = np.column_stack((base, xv))
        errors.append([d[i] @ np.linalg.lstsq(d[train], y[train], rcond=1e-10)[0] - y[i]
                       for d in (base, full)])
    err = np.array(errors)
    mse = np.mean(err**2, axis=0)
    mae = np.mean(abs(err), axis=0)
    output.update(mse_base=mse[0], mse_final=mse[1], ganancia=1 - mse[1] / mse[0],
                  mae_base=mae[0], mae_final=mae[1], aciertos=sum(abs(err[:, 1]) < abs(err[:, 0])))
    return output


def compare(values, row):
    for k, value in values.items():
        require(math.isclose(float(value), float(row[k]), rel_tol=1e-6, abs_tol=1e-11),
                f"{k} differs. Refit {value}, reference {row[k]}")


def fit_class(label, rows):
    for within, tag in [(False, "conjunto"), (True, "dentro")]:
        result = regional(rows, within)
        print(f'{label:6} {tag:9}  {result["personas"]} people   r={result["r"]:.4f}', flush=True)
        compare(result, single(load("seattle"), tipo=label, modo=tag))
    if label not in ("Pvalb", "Sst"):
        return
    for area in ("MTG", "DFC"):
        region = [r for r in rows if r["zone"] == area]
        keep = complete(region, (*MODEL, "memory"))
        for key in ("GABA240_100", "coef"):
            ref = single(load("memory"), tipo=label, zona=area, variable=key)
            check = memory(keep, key)
            print(f'  {area} {key:11} n={len(keep)}  partial r={check["parcial"]:.4f} '
                  f'p={check["p"]:.5f}  MSE gain={check["ganancia"]:+.2%}', flush=True)
            compare(check, ref)
        # Issue 2 sensitivity. Separate covariate removal from sample inclusion.
        results = []
        for name, sample, cols in (
            ("full model", keep, MODEL),
            ("no MRI, same people", keep, BASIC),
            ("no MRI, all eligible", complete(region, (*BASIC, "memory")), BASIC),
        ):
            value = memory(sample, "GABA240_100", adjust=cols)
            raw = memory(sample, "GABA240_100", adjust=cols, rank=False, predict=False)
            entry = (label, area, name, len(sample), value["parcial"], value["p"],
                     value["ganancia"], raw["parcial"], raw["p"])
            print("  Sensitivity", *[f"{v:.8g}" if isinstance(v, (float, np.floating)) else v
                                      for v in entry], sep="\t", flush=True)
            results.append(entry)
        for j, name in [(0, "principal"), (2, "sin_volumen")]:
            control = single(load("sensitivity"), tipo=label, zona=area, modelo=name,
                             variable="GABA240_100")
            close(results[j][4], control["parcial"], "Sensitivity partial r")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=DEFAULT)
    parser.add_argument("--only", choices=FOUR, help="Refit a single cell class")
    args = parser.parse_args()
    files = prepare(args.cache)
    meta, pathology = annotations(files)
    for label in ([args.only] if args.only else FOUR):
        rows = collapse(files[label + ".h5ad"], meta, pathology)
        fit_class(label, rows)
    print("All requested SEA-AD refits passed.")


if __name__ == "__main__":
    main()
