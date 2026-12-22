"""Reproduce the two sequential readouts from binary decisions. Standard library only."""
import argparse
from collections import Counter
import csv
import hashlib
from itertools import product
from math import comb, isclose
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
SEEDS = (80000, 81000)
DIRECTIONS = ("Q070_menos_Q100", "T80_menos_T20", "posterior130_menos070",
              "fusion130_menos070", "fusion_menos_posterior", "fusion_menos_posterior_Q070_menos_Q100")
SITES = (("fusion", 70), ("fusion", 130), ("efficacy", 70), ("efficacy", 130))
SPACE = [(s, g, q, t) for (s, g), q, t in product(SITES, (70, 100), (20, 80))]
ALL = SPACE + [("reference", 100, q, t) for q, t in product((70, 100), (20, 80))]
OUTCOMES = ("actualiza", "retiene", "ambas", "persevera")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(name):
    with (HERE / "aggregates" / (name + ".tsv")).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def manifest():
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        sha, name = line.split("  ", 1)
        p = (HERE / name).resolve()
        require(p.is_relative_to(HERE) and hashlib.sha256(p.read_bytes()).hexdigest() == sha, "Manifest mismatch")


def read():
    raw = {}
    for r in table("r75_decisions"):
        key = (int(r["first_seed"]), int(r["offset"]), int(r["prior"]),
               (r["site"], int(r["gain"]), int(r["capacity"]), int(r["refill_s"])))
        values = [int(r[k]) for k in ("update", "retain", "persist", "update_tie", "ambiguous_tie",
                                      "update_silent", "ambiguous_silent")]
        require(key not in raw and set(values) <= {0, 1}, "Decision coding")
        u, v, p, a, b, x, y = values
        require(u + p + a + x <= 1 and v + b + y <= 1, "Conflicting decisions")
        raw[key] = dict(zip(OUTCOMES, (u, v, u*v, p), strict=True))
    require(set(raw) == set(product(SEEDS, range(64), (0, 1), ALL)), "Decision coverage")
    return raw


def paired(a, b):
    """a has a prior cue and b omits the prior cue."""
    result = {"ambas_especificas": a["ambas"] * (1-b["retiene"]) * b["actualiza"],
              "mantiene_sin_previa": a["retiene"] * b["retiene"],
              "cambio_solo_sin_previa": (1-a["actualiza"]) * b["actualiza"],
              "cambio_solo_con_previa": a["actualiza"] * (1-b["actualiza"]),
              "persevera_solo_con_previa": a["persevera"] * (1-b["persevera"]),
              "conserva_solo_con_previa": a["retiene"] * (1-b["retiene"])}
    result.update({k + "_diferencia": a[k] - b[k] for k in OUTCOMES})
    return result


def weight(name, cell):
    site, gain, q, refill = cell
    if name == DIRECTIONS[0]:
        return 1 if q == 70 else -1
    if name == DIRECTIONS[1]:
        return 1 if refill == 80 else -1
    sign = 2 if gain == 130 else -2
    if name == DIRECTIONS[2]:
        return sign if site == "efficacy" else 0
    if name == DIRECTIONS[3]:
        return sign if site == "fusion" else 0
    diff = sign if site == "fusion" else -sign
    return diff if name == DIRECTIONS[4] else (2 if q == 70 else -2) * diff


def contrasts(raw):
    for seed in SEEDS:
        arrays = {}
        for i in range(64):
            cells = {}
            for condition in SPACE:
                a = raw[seed, i, 1, condition]
                b = raw[seed, i, 0, condition]
                cells[condition] = {"par": a, "unica": b, "ajuste": paired(a, b)}
            for view, outcomes in cells[SPACE[0]].items():
                for measure, direction in product(outcomes, DIRECTIONS):
                    value = sum(weight(direction, k) * cells[k][view][measure] for k in SPACE)
                    arrays.setdefault((seed, view, measure, direction), []).append(value)
        yield from arrays.items()


def statistics(values):
    """Work in integer eighths. Count both tails, including ties."""
    up = sum(x > 0 for x in values)
    down = sum(x < 0 for x in values)
    n = up + down
    prob = min(1., 2 * sum(comb(n, k) for k in range(min(up, down)+1)) / 2**n)
    bins = Counter({0: 1})
    for x in values:
        if x == 0:
            continue
        next_bins = Counter()
        for v, count in bins.items():
            next_bins[v-x] += count
            next_bins[v+x] += count
        bins = next_bins
    require(sum(bins.values()) == 2**n, "Sign count")
    observed = abs(sum(values))
    exact = sum(count for v, count in bins.items() if abs(v) >= observed) / 2**n
    return dict(diferencia=fmean(values)/8, sube=up, baja=down, igual=len(values)-n,
                p_signos=prob, p_inversion=exact,
                min_sin_una=(sum(values)-max(values))/((len(values)-1)*8),
                max_sin_una=(sum(values)-min(values))/((len(values)-1)*8))


def verify(raw):
    primary = table("r75_cruce_pruebas")
    other = table("r75_cruce_descriptivos")
    reference = {(int(r["semilla"]), r["modo"], r["medida"], r["contraste"]): r for r in primary + other}
    require(len(primary) == 24 and len(reference) == 216, "Contrast family")
    derived = dict(contrasts(raw))
    require(set(reference) == set(derived), "Contrast axes")
    for key, row in reference.items():
        values = statistics(derived[key])
        for k, v in values.items():
            require(isclose(float(row[k]), v, abs_tol=1e-14), "Mismatch in " + k)
    for method in ("signos", "inversion"):
        running = 0.
        for i, row in enumerate(sorted(primary, key=lambda x: float(x["p_" + method]))):
            running = max(running, (24-i) * float(row["p_" + method]))
            require(isclose(float(row["holm24_" + method]), min(1., running), abs_tol=1e-14), "Holm")
    return reference, derived


def portability(raw):
    values = table("portabilidad75_cruce_acuerdos")
    selected = [r for r in values if r["modo"] == "par" and r["ventana"] == "tarde2" and r["medida"] == "ambas"]
    for row in selected:
        a, b, d = row["grupo"].split("_")
        site = {"posterior": "efficacy", "fusion": "fusion", "control": "reference"}[a[:-3]]
        condition = (site, int(a[-3:]), int(b[1:]), int(d[1:]))
        simulated = sum(raw[int(row["semilla"]), i, 1, condition]["ambas"] for i in range(64))
        w, l, w_only, l_only, changed = [int(row[k]) for k in ("windows", "linux", "solo_windows", "solo_linux", "cambian")]
        require(simulated == l and w - w_only == l - l_only and w_only + l_only == changed, "Portability check")
        require(int(row["acuerdos"]) + changed == int(row["n"]) == 64, "Architecture counts")
    return tuple(sum(int(r[k]) for r in selected) for k in ("windows", "linux", "n", "cambian"))


def intervals(reference, derived):
    """Optional reproduction of the fixed percentile bootstrap with NumPy."""
    import numpy as np
    weights = np.random.default_rng(20261221).multinomial(64, np.ones(64)/64, size=19999)/64.
    estimates = np.asarray(list(derived.values()), float).T/8.
    limits = np.quantile(weights @ estimates, [.025, .975], axis=0)
    expected = [[float(reference[key][k]) for key in derived] for k in ("li", "ls")]
    np.testing.assert_allclose(limits, expected, rtol=0, atol=1e-12)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bootstrap", action="store_true", help="Also reproduce interval endpoints with NumPy")
    args = parser.parse_args()
    manifest()
    raw = read()
    reference, results = verify(raw)
    if args.bootstrap:
        intervals(reference, results)
    print("Rebuilt 216 contrasts including 24 primary tests from 5,120 synthetic decisions.")
    w, l, n, changed = portability(raw)
    print(f"Overlapping runs, Windows {w}/{n}, Linux {l}/{n}, individual decisions changed {changed}/{n}")
    for seed in SEEDS:
        print(seed, "fusion gain from 70% to 130%, percentage point changes")
        for view, name in [("par", "actualiza"), ("par", "retiene"), ("par", "ambas"),
                           ("par", "persevera"), ("ajuste", "ambas_especificas")]:
            row = reference[seed, view, name, DIRECTIONS[3]]
            print(f"{name:20} {100*float(row['diferencia']):+7.2f}")


if __name__ == "__main__":
    main()
