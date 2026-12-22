"""Recompute the split-gain simulation results from synthetic spike counts.

The default mode uses Python's standard library. With --bootstrap, NumPy also
checks all 180 pointwise intervals using the original resampling distribution.
"""
import argparse
from itertools import product
from math import gcd

from scores import (BACKGROUNDS, CURRENT, LEVELS, MEASURES, SCALE, SEEDS, SUPPORT, WINDOWS,
                    check_seal, close, grid, require, rows)

TERMS = ("post", "pre", "interaccion")
CONTRASTS = TERMS + ("post_bajo", "post_alto", "pre_bajo", "pre_alto", "post_menos_pre", "conjunto")
GROUP = ("serie", "estado", "ventana", "corriente", "pregunta", "medida")
SIGNS = ("suben", "bajan", "iguales")


def effects(a, b, c, d):
    """Integer numerators in the order of CONTRASTS. First two have divisor two."""
    one, two = (b-a)+(d-c), (c-a)+(d-b)
    require(one + two == 2*(d-a) and one - two == 2*(b-c), "Factorial closure")
    return (one, two, d-b-c+a, b-a, d-c, c-a, d-b, b-c, d-a)


def sign_test(values):
    """Exact two-sided probability under independent sign reversals of networks."""
    freq = {0: 1}
    for size in values:
        if not size:
            continue
        new = {}
        for total, times in freq.items():
            for value in (total+size, total-size):
                new[value] = new.get(value, 0) + times
        freq = new
    bound = abs(sum(values))
    return sum(v for t, v in freq.items() if abs(t) >= bound) / sum(freq.values())


def holm(values):
    order = sorted(values, key=values.get)
    running = 0.
    adjusted = {}
    for j, key in enumerate(order):
        p = values[key]
        require(0 <= p <= 1, "Invalid probability")
        running = max(running, (len(order)-j)*p)
        adjusted[key] = min(1., running)
    return adjusted


def estimates(values):
    n = len(values)
    up = sum(x > 0 for x in values)
    down = sum(x < 0 for x in values)
    return up, down, n - up - down


def check_summary(record, vector, denominator):
    close(record["estimacion"], sum(vector) / (len(vector)*denominator))
    for k, count in zip(SIGNS, estimates(vector), strict=True):
        if k in record:
            close(record[k], count, k)
    if "redes" in record:
        close(record["redes"], len(vector))


def prepare(table):
    def index(row):
        return tuple(row[k] for k in GROUP) + (row["contraste"],)
    per_mask = {(index(r), int(r["mascara"])): r for r in rows("por_estado")}
    profiles = {index(r): r for r in rows("perfiles")}
    require(len(profiles) == 7020 and len(per_mask) == 6048, "Unexpected profile size")
    tests = {}
    for series in SEEDS:
        configs = [("cuatro", BACKGROUNDS)]
        if series != "origen":
            configs.append(("alterada", (0,)))
        for state, masks in configs:
            for win, current, support in product(WINDOWS, CURRENT, SUPPORT):
                for i, outcome in enumerate(MEASURES):
                    key = (series, state, win, current, support, outcome)
                    components = []
                    for mask in masks:
                        data = [table[series, mask, phase, win, current, support][i] for phase in LEVELS]
                        vectors = list(zip(*(effects(*x) for x in zip(*data, strict=True))))
                        components.append(vectors)
                        if outcome in ("margen_doble", "aciertos", "fallos", "silencios"):
                            for j, term in enumerate(CONTRASTS):
                                rec = per_mask.pop((key + (term,), mask))
                                check_summary(rec, vectors[j], SCALE[i] * (2 if j < 2 else 1))
                    for j, term in enumerate(CONTRASTS):
                        full = key + (term,)
                        vector = [sum(v) for v in zip(*(m[j] for m in components), strict=True)]
                        denom = SCALE[i] * len(masks) * (2 if j < 2 else 1)
                        check_summary(profiles.pop(full), vector, denom)
                        if win == "sp_late" and outcome == "margen_doble":
                            factor = gcd(denom, *vector)
                            primary = series != "origen" and state == "cuatro" and term in TERMS
                            tests[full] = ([x//factor for x in vector], denom//factor, primary)
    require(len(tests) == 180 and not profiles and not per_mask, "Incomplete reconstruction")
    return tests


def verify(tests, bootstrap=False):
    lookup = {}
    for r in rows("contrastes"):
        key = tuple(r[k] for k in GROUP + ("contraste",))
        require(key not in lookup, "Repeated comparison")
        lookup[key] = r
    require(set(tests) == set(lookup), "Comparison keys")
    all_p, main_p = {}, {}
    samples = None
    if bootstrap:
        import numpy as np
        samples = np.random.default_rng(8150021).multinomial(128, np.full(128, 1/128), size=9999)
    for key, (x, divisor, primary) in tests.items():
        row = lookup[key]
        n, total = len(x), sum(x)
        require(n == 128 and row["principal"] == str(primary), "Primary contrast or sample size")
        for k, value in zip(SIGNS, estimates(x), strict=True):
            close(row[k], value, k)
        p = sign_test(x)
        all_p[key] = p
        if primary:
            main_p[key] = p
        close(row["suma"], total)
        close(row["divisor"], divisor)
        close(row["redes"], n)
        close(row["diferencia"], total/(n*divisor))
        close(row["minimo_sin_una"], (total-max(x))/((n-1)*divisor))
        close(row["maximo_sin_una"], (total-min(x))/((n-1)*divisor))
        require(abs(float(row["p"]) - p) <= 1e-10*p, "Exact sign probability")
        if samples is not None:
            means = (samples @ np.array(x, dtype=np.int64)) / (divisor*n)
            a, b = np.quantile(means, [.025, .975])
            close(row["li"], a, "Bootstrap lower bound")
            close(row["ls"], b, "Bootstrap upper bound")
    require(len(all_p) == 180 and len(main_p) == 24, "Test families")
    for group, k in [(main_p, "holm24"), (all_p, "holm180")]:
        for key, q in holm(group).items():
            require(abs(float(lookup[key][k]) - q) <= 1e-10*q, k)
    for key in set(all_p) - set(main_p):
        require(lookup[key]["holm24"] in ("NA", ""), "Unexpected primary value")
    return [lookup[k] for k in sorted(main_p)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bootstrap", action="store_true", help="Also check 9,999-resample intervals")
    args = parser.parse_args()
    from transitions import check_transitions
    check_seal()
    print("Verified",check_transitions(),"matched transition cells.")
    result = verify(prepare(grid()), args.bootstrap)
    print("Verified 672 count summaries, 6,048 individual settings, 7,020 profiles,")
    print("180 exact sign tests, Holm corrections and cross-machine comparisons.")
    if args.bootstrap:
        print("Verified all 180 bootstrap intervals.")
    print("Series       Current   Support     Contrast       Estimate (pp)    Holm24   Holm180")
    for r in result:
        print(f"{r['serie']:<12} {r['corriente']:<9} {r['pregunta']:<11} {r['contraste']:<13}"
              f" {float(r['diferencia'])*100:+12.3f} {float(r['holm24']):9.4g} {float(r['holm180']):9.4g}")


if __name__ == "__main__":
    main()
