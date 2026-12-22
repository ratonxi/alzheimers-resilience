"""Read the simulated counts. No external simulator or Python package is required."""

import csv
import hashlib
from itertools import product
from math import isclose, isfinite
from pathlib import Path
import struct

HERE = Path(__file__).resolve().parent
DATA = HERE / "aggregates"
SEEDS = {
    "exigente": (98000, 99000),
    "nueva": (111000, 112000),
    "origen": (88000, 89000),
}
LEVELS = ("bajo", "post", "pre", "alto")
BACKGROUNDS = (27, 24, 25, 26)
CURRENT = ("original", "reducida")
SUPPORT = ("sin_apoyo", "con_apoyo")
WINDOWS = ("sp_late", "sp_early", "sp_cue")
MEASURES = ("margen_doble", "doble", "doble_invertida", "aciertos", "fallos", "silencios",
            "empates", "descargas", "dos_respuestas", "aciertos_A", "fallos_A", "aciertos_C", "fallos_C")
SCALE = (4, 4, 4, 8, 8, 8, 8, 8, 4, 4, 4, 4, 4)
RAW_FIELDS = [f"{letter}{i}" for letter in "ABCD" for i in range(32)]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(x, y, msg="Comparison failed"):
    if y is None:
        require(x in ("", "NA"), msg)
    elif isinstance(y, str):
        require(x == y, msg)
    else:
        require(isfinite(float(x)) and isclose(float(x), y, rel_tol=1e-10, abs_tol=1e-12), msg)


def rows(name, columns=None):
    with (DATA / f"r89_{name}.tsv").open(encoding="utf-8", newline="") as src:
        reader = csv.DictReader(src, delimiter="\t")
        if columns is not None:
            require(reader.fieldnames == columns, f"Unexpected layout in {name}")
        for r in reader:
            require(None not in r and None not in r.values(), f"Malformed {name}")
            yield r


def check_seal():
    unique = set()
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        path = (HERE / name).resolve()
        require(path.is_relative_to(HERE) and path not in unique, "Manifest path")
        require(hashlib.sha256(path.read_bytes()).hexdigest() == digest, name)
        unique.add(path)
    require(set(p.resolve() for p in DATA.glob("*.tsv")) <= unique, "Unlisted file")


def seeds(series):
    return [start + i for start in SEEDS[series] for i in range(64)]


def check_story(values, matched):
    """The input token keys encode physical choices relative to the history mapping."""
    require(len(values) == 128, "Four 32-token histories expected")
    stories = [values[j:j+32] for j in range(0, 128, 32)]
    for v in stories:
        require([v.count(i) for i in range(4)] == [10, 10, 6, 6], "Story balance")
    keys = [[1 if val in (0, 2) else -1 for val in v] for v in stories]
    choices = [[1 if ((val in (0, 3)) == (j < 2)) else -1 for val in v] for j, v in enumerate(stories)]
    for channel in (keys, choices):
        for v in channel:
            require(sum(v) == sum(i*x for i, x in enumerate(v)) == 0, "Input moments")
        if matched:
            require(len({tuple(v[:8] + v[24:]) for v in channel}) == 1, "History edges")
    if matched:
        require(keys[0] == keys[2] and keys[1] == keys[3], "Question matching")
        require(choices[0] == choices[3] and choices[1] == choices[2], "Alternative matching")


def stimuli():
    fields = [f"h{h}_{j}" for h in range(4) for j in range(32)]
    bank = {}
    for r in rows("stimuli", ["series", "seed"] + fields):
        key = r["series"], int(r["seed"])
        require(key not in bank, "Repeated stimulus")
        value = [int(r[k]) for k in fields]
        check_story(value, key[0] != "origen")
        bank[key] = value
    require(set(bank) == {(s, j) for s in SEEDS for j in seeds(s)}, "Stimulus coverage")
    return bank


def read_window(prefix, window):
    group = {}
    for r in rows(prefix + "_" + window, ["series", "mask", "level", "seed"] + RAW_FIELDS):
        key = r["series"], int(r["mask"]), r["level"]
        seed = int(r["seed"])
        part = group.setdefault(key, {})
        require(seed not in part, "Repeated simulation")
        v = tuple(int(r[k]) for k in RAW_FIELDS)
        require(0 <= min(v) and max(v) < 10**6, "Invalid spike counts")
        part[seed] = v
    expected = {(s, m, l) for s in SEEDS for m in BACKGROUNDS + (() if s == "origen" else (0,))
                for l in LEVELS if prefix == "split" or (s != "nueva" and l in ("bajo", "alto"))}
    require(set(group) == expected, "Missing or unexpected combinations")
    for (s, _, _), networks in group.items():
        require(sorted(networks) == seeds(s), "Architecture mismatch")
    return {k: [v[j] for j in seeds(k[0])] for k, v in group.items()}


def score(spikes, current, support):
    """Score both queries for one network, window, current and support condition."""
    correct = [0, 0]
    wrong = [0, 0]
    silence = ties = total = double = inverted = replied_twice = 0
    for history in range(4):
        two_right = two_wrong = two_active = True
        for query in range(2):
            col = 16*current + 4*history + 2*support + query
            b, d = spikes[32 + col], spikes[96 + col]
            total += b + d
            expect_b = (history < 2) == (query == 0)
            if b == d:
                two_right = two_wrong = False
                if b:
                    ties += 1
                else:
                    silence += 1
                    two_active = False
            elif (b > d) == expect_b:
                correct[query] += 1
                two_wrong = False
            else:
                wrong[query] += 1
                two_right = False
        double += two_right
        inverted += two_wrong
        replied_twice += two_active
    hits, errors = sum(correct), sum(wrong)
    require(hits + errors + silence + ties == 8, "Response accounting")
    return (double-inverted, double, inverted, hits, errors, silence, ties, total,
            replied_twice, correct[0], wrong[0], correct[1], wrong[1])


def summarize(measures):
    n = len(measures)
    _, double, inverted, hits, errors, silent, ties, spikes = [sum(v) for v in zip(*measures)][:8]
    total = n*8
    responses = total - silent
    conditional = [(v[3]+v[6]/2) / (8-v[5]) for v in measures if v[5] < 8]
    return dict(redes=n, Oportunidades=total, Respuestas=responses, Aciertos=hits, Fallos=errors,
                Empates=ties, Silencios=silent, Ambas=double, Ambas_invertidas=inverted, Descargas=spikes,
                sin_respuesta=n-len(conditional), algun_doble=sum(v[1] > 0 for v in measures),
                con_respuesta=responses/total, correctas=hits/total, margen=(hits-errors)/total,
                condicion_red=sum(conditional)/len(conditional) if conditional else None,
                condicion_conjunto=(hits+ties/2)/responses if responses else None,
                doble=double/(4*n), doble_inversion=inverted/(4*n), ventaja_doble=(double-inverted)/(4*n))


def grid():
    """Reconstruct counts and compare old and split models at equal gains."""
    bank = stimuli()
    measures = {}
    corner = {}
    portability, diagonal = {}, {}
    digests = {0: {}, 3: {}}
    for window in WINDOWS:
        current = read_window("split", window)
        other = read_window("previous", window)
        for level in digests:
            fields = digests[level]
            v = current["exigente", 27, LEVELS[level]][:16]
            fields[window] = b"".join(struct.pack("<128q", *item) for item in v)
            fields["inputs"] = b"".join(struct.pack("<128i", *bank["exigente", j]) for j in range(98000, 98016))
            fields["seeds"] = struct.pack("<16q", *range(98000, 98016))
        for key, networks in current.items():
            s, mask, phase = key
            if key in other:
                diff = [abs(a-b) for i, j in zip(other[key], networks, strict=True)
                        for a, b in zip(i, j, strict=True)]
                diagonal[s, mask, phase, window] = (
                    len(diff), len(diff) - diff.count(0), max(diff), sum(diff)/len(diff), max(diff) == 0)
            for c, h in product(range(2), range(2)):
                idx = (*key, window, CURRENT[c], SUPPORT[h])
                m = [score(v, c, h) for v in networks]
                measures[idx] = list(zip(*m))
                corner[idx] = summarize(m)
                if key not in other:
                    continue
                prev = [score(v, c, h) for v in other[key]]
                for pos, k in enumerate(("margen_doble", "Ambas", "Ambas_invertidas",
                                         "Aciertos", "Fallos", "Silencios", "Empates")):
                    x = [v[pos] for v in prev]
                    y = measures[idx][pos]
                    delta = [abs(a-b) for a, b in zip(x, y, strict=True)]
                    portability[idx + (k,)] = (len(x), sum(x), sum(y), sum(y)-sum(x),
                                                len(x)-delta.count(0), sum(delta), max(delta))
    for r in rows("control"):
        require(r["iguales"] == "True", "Original control disagrees")
        items = digests[int(r["fase"])]
        field = r["campo"]
        if field in items:
            values = items.pop(field)
            require(hashlib.sha256(values).hexdigest() == r["sha256"], "Equal-gain control")
            require(int(r["elements"])*(4 if field == "inputs" else 8) == len(values), "Control size")
    require(not any(digests.values()), "Missing control checks")
    for r in rows("diagonales"):
        key = (r["serie"], int(r["mascara"]), r["nivel"], r["campo"])
        if r["campo"] not in WINDOWS:
            continue
        n, changed, maximum, mean, equal = diagonal.pop(key)
        for k, val in zip(("n", "diferentes", "maximo", "media", "bytes_iguales"),
                          (n, changed, maximum, mean, str(equal)), strict=True):
            close(r[k], val, k)
    for r in rows("portabilidad"):
        key = (r["serie"], int(r["mascara"]), r["nivel"], r["ventana"],
               r["corriente"], r["pregunta"], r["medida"])
        cols = "redes maquina8 maquina89 cambio cambian abs_total maximo".split()
        for k, val in zip(cols, portability.pop(key), strict=True):
            close(r[k], val, k)
    for r in rows("esquinas"):
        key = (r["serie"], int(r["mascara"]), r["nivel"], r["ventana"], r["corriente"], r["pregunta"])
        for k, v in corner.pop(key).items():
            close(r[k], v, k)
    require(not corner and not portability and not diagonal and len(measures) == 672, "Grid mismatch")
    return measures
