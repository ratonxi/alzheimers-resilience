"""Reconstruct the synthetic cue, destination and four-parameter controls from spike counts."""
import argparse
import hashlib
import struct
from itertools import permutations
from math import factorial, gcd

from decode import CURRENT, DEST, KEYS, SUPPORT, TAGS, WINDOWS, check_seal, close, counts, require, rows, scores


def sign_probability(vec):
    """Count sign reversals by integer dynamic programming. Zeros cancel from the ratio."""
    counts = [1]
    for x in vec:
        if not x:
            continue
        pad = [0]*abs(x)
        counts = [l+r for l, r in zip(counts+pad, pad+counts)]
    threshold = abs(sum(vec))
    return sum(k for j,k in enumerate(counts) if abs(2*j-len(counts)+1) >= threshold)/sum(counts)


def compare_prob(x, y):
    require(abs(float(x)-y) <= 1e-10*y, "Probability mismatch")


def holm(rows, name="holm"):
    prob = 0.
    for i, row in enumerate(sorted(rows, key=lambda r: float(r["p"]))):
        prob = max(prob, min(1., (len(rows)-i)*float(row["p"])))
        compare_prob(row[name], prob)


def descriptive(r, v, unit):
    count = len(v)
    close(r["redes"], count)
    close(r["diferencia"], sum(v)/(unit*count))
    close(r["suben"], sum(x > 0 for x in v))
    close(r["bajan"], sum(x < 0 for x in v))
    close(r["iguales"], v.count(0))
    if "minimo" in r:
        close(r["minimo"], min(v)/unit)
        close(r["maximo"], max(v)/unit)


def check(r, v, unit, samples):
    require(len(v) == 128, "Network count")
    if "factor" in r:
        factor = gcd(unit, *v)
        close(r["suma_original"], sum(v))
        close(r["divisor_original"], unit)
        close(r["factor"], factor)
        v = [k//factor for k in v]
        unit //= factor
    descriptive(r, v, unit)
    close(r["suma"], sum(v))
    close(r["divisor"], unit)
    close(r["minimo_sin_una"], (sum(v)-max(v))/(127*unit))
    close(r["maximo_sin_una"], (sum(v)-min(v))/(127*unit))
    compare_prob(r["p"], sign_probability(v))
    if samples is not None:
        import numpy as np
        d = samples @ np.array(v, dtype=np.int64)
        lo, hi = np.quantile(d / (128*unit), [.025, .975])
        close(r["li"], lo)
        close(r["ls"], hi)


# Coefficients in the ten-condition order defined by KEYS. A missing position has weight zero.
WEIGHTS = {
    "reducir_dos": {3:1, 0:-1}, "tercera_baja": {1:1, 3:-1}, "tercera_alta": {2:1, 0:-1},
    "interaccion_tercera_alta_menos_baja": {2:1, 0:-1, 1:-1, 3:1},
    "propia_frente_tercera": {4:1, 1:-1}, "estudiada_frente_tercera": {5:1, 1:-1},
    "cambio_por_activar_opuesta": {9:1, 7:-1, 8:-1, 6:1},
    "sin_estimulo_X1": {6:1, 3:-1}, "sin_estimulo_X2": {8:1, 3:-1},
    "con_estimulo_X1": {7:1, 1:-1}, "con_estimulo_X2": {9:1, 1:-1},
    "X2_menos_X1_sin": {8:1, 6:-1}, "X2_menos_X1_con": {9:1, 7:-1}, "total": {1:1, 0:-1},
}


def cue_checks(key, series, samples):
    terms = [v for pair in KEYS for v in pair]
    for suffix, size in (("efectos",14), ("binarias",14), ("controles",28), ("medidas",126)):
        tab = list(rows(f"claves_{series}_{suffix}"))
        seen = set()
        for r in tab:
            c, n = CURRENT.index(r["corriente"]), int(r["opciones"])
            metric = r.get("variable", "margen_doble")
            index = c, n, metric, r["prueba"]
            require(index not in seen and r["serie"] == series, "Key contrast")
            seen.add(index)
            divisor = 4 if metric in ("margen_doble", "Ambas", "Ambas_invertidas", "Dos_fallos") else 8
            weights = WEIGHTS[r["prueba"]]
            v = [sum(w * key[series,"sp_late",n,c,terms[k]][metric][j] for k,w in weights.items())
                 for j in range(128)]
            check(r, v, divisor, samples)
        require(len(seen) == size, suffix)
        holm(tab)
    links = list(rows(f"claves_{series}_enlaces"))
    require(len(links) == 10, "Key link controls")
    for r in links:
        require(r["no_nulos_origen"] == r["no_nulos_final"] and
                r["incorrectos"] == r["inesperados"] == "0", "Link accounting")
        close(r["fraccion"], int(r["cambiados"])/int(r["enlaces"]))


def location_checks(dest, series, samples):
    controls = list(rows(f"destino_{series}_destinos"))
    require(len(controls) == 10, "Destination coverage")
    for r in controls:
        matched = int(r["emparejadas"])
        close(r["fraccion"], matched/int(r["elegibles"]))
        close(r["proporcion_masa"], float(r["masa_elegida"])/float(r["masa_disponible"]))
        require(sum(int(r["tipo"+str(k)]) for k in range(4)) == matched, "Types")
        require(r["incoherencias"] == "0" and float(r["error_max"]) < 1e-8, "Location invariants")
        close(r["cambios_X2"], 0 if r["rama"] == DEST[0] else 2*matched)
    tests = list(rows(f"destino_{series}_pruebas"))
    results = {}
    for r in rows(f"destino_{series}_rotaciones"):
        c, win, test = CURRENT.index(r["corriente"]), r["ventana"], r["prueba"]
        weights = {"sin": (1,0), "con": (0,1), "interaccion": (-1,1)}[test]
        total = [0]*128
        for rotation in (1,2):
            def delta(net, h):
                return dest[series,win,c,2*rotation-1,h][net]-dest[series,win,c,2*rotation,h][net]
            v = [sum(weights[h]*delta(j,h) for h in range(2)) for j in range(128)]
            close(r[f"rotacion{rotation}"], sum(v)/512)
            total = [a+b for a,b in zip(total, v, strict=True)]
        close(r["diferencia"], sum(total)/1024)
        results[c,win,test] = total
    require(len(results) == 18 and len(tests) == 6, "Rotations")
    for r in tests:
        check(r, results[CURRENT.index(r["corriente"]), "sp_late", r["prueba"]], 8, samples)
    holm(tests)


def shapley(values):
    """Sum the increment from each parameter along every one of the 24 orders."""
    contributions = [0]*4
    for order in permutations(range(4)):
        index = 0
        for i in order:
            previous = index
            index += 1 << i
            contributions[i] += values[index] - values[previous]
    require(sum(contributions) == 24*(values[-1]-values[0]), "Shapley identity")
    return contributions


def plasticity_checks(tag, samples):
    def design(r):
        c, h, field = CURRENT.index(r["corriente"]), SUPPORT.index(r["pregunta"]), r["medida"]
        return list(zip(*(tag[c,h,k][field] for k in range(16)), strict=True)), 4 if field == "margen_doble" else 8
    for r in rows("plasticidad_cierre"):
        mat, scale = design(r)
        close(r["inicial"], sum(x[0] for x in mat)/(128*scale))
        close(r["final"], sum(x[-1] for x in mat)/(128*scale))
        close(r["suma"], float(r["final"])-float(r["inicial"]))
        require(r["error_entero"] == "0" and r["ordenes"] == "24", "Closure")
    terms = list(rows("plasticidad_aportacion"))
    interactions = list(rows("plasticidad_interacciones"))
    primary = []
    for r in terms:
        mat, scale = design(r)
        index = TAGS.index(r["variable"])
        v = [shapley(net)[index] for net in mat]
        check(r, v, 24*scale, samples)
        if r["pregunta"] == "con_apoyo" and r["medida"] == "margen_doble":
            require(r["principal"] == "True", "Primary set")
            primary.append(r)
    require((len(terms), len(primary), len(interactions)) == (32,8,48), "Plasticity tests")
    holm(primary)
    holm(terms, "holm_completo")
    for r in rows("plasticidad_marginales"):
        mat, scale = design(r)
        before, after = int(r["inicio"]), int(r["fin"])
        require(before ^ after == 1 << TAGS.index(r["variable"]) and after > before, "Single step")
        close(r["ordenes"], factorial(before.bit_count())*factorial(3-before.bit_count()))
        descriptive(r, [net[after]-net[before] for net in mat], scale)
    for r in interactions:
        mat, scale = design(r)
        i,j = (1 << TAGS.index(r[k]) for k in ("variable1", "variable2"))
        masks = [k for k in range(16) if k & (i+j) == 0]
        require(len(masks) == int(r["contextos"]) == 4, "Interaction settings")
        v = [sum(net[k+i+j]-net[k+i]-net[k+j]+net[k] for k in masks) for net in mat]
        check(r, v, 4*scale, samples)
    holm(interactions, "holm_interacciones")


def product_report():
    tab = list(rows("no_identificable"))
    require(len(tab) == 26 and sum(int(r["elementos"]) for r in tab) == 105984, "Product report")
    for r in tab:
        close(r["producto"], float(r["escala"])*float(r["factor"]))
        close(r["producto"], float(r["origen_escala"])*float(r["origen_factor"]))
        require(r["discrepancias"] == "0", "Recorded discrepancy")
    # The two parameter splits used two different groups of 16 seeds.
    raw = counts("plasticity")
    for start, offset, split in [(88000, 0, (1.,.42)), (89000, 64, (.42,1.))]:
        part = [r for r in tab if int(r["lote"]) == start]
        require(len(part) == len({r["variable"] for r in part}) == 13, "Array coverage")
        for r in part:
            require((float(r["escala"]), float(r["factor"])) == split, "Parameter split")
        for win in WINDOWS:
            recorded, = [r for r in part if r["variable"] == win]
            v = raw["origen",0,win][offset:offset+16]
            packed = b"".join(struct.pack("<128q", *spikes) for spikes in v)
            require(hashlib.sha256(packed).hexdigest() == recorded["sha256"], "Spike digest")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bootstrap", action="store_true", help="Check all percentile intervals with NumPy")
    args = parser.parse_args()
    check_seal()
    samples = None
    if args.bootstrap:
        import numpy as np
        samples = np.random.default_rng(8150021).multinomial(128, np.full(128, 1/128), size=9999)
    key, dest, tag = scores()
    print("Verified 424 response summaries from simulated spike counts.")
    for series in ("inicial", "nueva"):
        cue_checks(key, series, samples)
        location_checks(dest, series, samples)
        print(series, "verified key, alternative, rotation and destination contrasts")
    plasticity_checks(tag, samples)
    product_report()
    print("Verified the 24 orders, 256 marginal effects and recorded product identities.")
    if samples is not None:
        print("Verified all 456 bootstrap intervals.")


if __name__ == "__main__":
    main()
