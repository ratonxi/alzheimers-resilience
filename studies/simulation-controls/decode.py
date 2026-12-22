"""Independent decoder for synthetic response counts. Python standard library only."""
import csv
import hashlib
from itertools import product
from math import isclose, isfinite
from pathlib import Path


HERE = Path(__file__).resolve().parent
DATA = HERE / "aggregates"
SEEDS = {"inicial": (98000, 99000), "nueva": (101000, 102000), "origen": (88000, 89000)}
CURRENT = ("original", "reducida")
SUPPORT = ("sin_apoyo", "con_apoyo")
WINDOWS = ("sp_cue", "sp_early", "sp_late")
KEYS = (("binario", "suma"), ("por_grupo", "dos_bajo"), ("misma", "auxiliar"),
        ("sin_otra_X1", "con_otra_X1"), ("sin_otra_X2", "con_otra_X2"))
DEST = ("X2", "mismo_1", "opuesto_1", "mismo_2", "opuesto_2")
TAGS = ("eta_plast", "tau_elig_ms", "w_tag_max", "w_tag_neg")
FIELDS = ("Aciertos", "Fallos", "Empates", "Silencios", "Ambas", "Ambas_invertidas", "Descargas",
          "Otra_pareja", "Distractor", "Dos_fallos", "Dos_distractores", "Alguna_equivocada", "Empate_fallos")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(x, y, msg="Inconsistent number"):
    if y is None:
        require(x == "NA", msg)
    else:
        require(isfinite(float(x)) and isclose(float(x), y, abs_tol=1e-12, rel_tol=1e-10), msg)


def check_seal():
    seen = set()
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        p = (HERE / name).resolve()
        require(p.is_relative_to(HERE) and p not in seen, "Unexpected file")
        require(hashlib.sha256(p.read_bytes()).hexdigest() == digest, name)
        seen.add(p)
    require(set(p.resolve() for p in DATA.glob("*.tsv")) <= seen, "Missing input digest")


def rows(name):
    with (DATA / f"r8_{name}.tsv").open(encoding="utf-8", newline="") as src:
        for record in csv.DictReader(src, delimiter="\t"):
            require(None not in record and None not in record.values(), "Malformed input")
            yield record


def counts(name):
    labels = [letter+str(k) for letter in "ABCD" for k in range(32)]
    table = {}
    for r in rows(name + "_counts"):
        key = r["series"], int(r["variant"]), r["window"]
        seed = int(r["seed"])
        values = tuple(int(r[label]) for label in labels)
        block = table.setdefault(key, {})
        require(seed not in block and 0 <= min(values) and max(values) < 10**6, "Invalid spike counts")
        block[seed] = values
    if name == "plasticity":
        expected = set(product(("origen",), range(16), WINDOWS))
    else:
        expected = set(product(("inicial", "nueva"), range(5), WINDOWS))
    require(expected == set(table), "Run coverage")
    for key in table:
        order = [start + i for start in SEEDS[key[0]] for i in range(64)]
        require(sorted(table[key]) == order, "Incomplete network list")
        table[key] = [table[key][i] for i in order]
    return table


def decode(v, current, mode, choices):
    """Select the winning spike count. The other query can be the third candidate."""
    require(choices in (2, 3) and len(v) == 128, "Layout")
    hits = errors = tied = silent = spikes = 0
    both = inversions = wrong_pair = distractor = 0
    two_errors = two_dist = any_wrong = tied_wrong = 0
    for history in range(4):
        winners = []
        for query in range(2):
            col = 16*current + 4*history + 2*mode + query
            target = 1 if (history < 2) == (query == 0) else 3
            groups = [target, 4-target, 2 if query == 0 else 0]
            options = [v[32*g+col] for g in groups[:choices]]
            top = max(options)
            spikes += sum(options)
            if top == 0:
                result = "silent"
            elif options.count(top) != 1:
                result = "tie"
                tied_wrong += options[0] < top
            else:
                result = ("correct", "other", "third")[options.index(top)]
            winners.append(result)
        hits += winners.count("correct")
        tied += winners.count("tie")
        silent += winners.count("silent")
        wrong_pair += winners.count("other")
        distractor += winners.count("third")
        both += winners == ["correct"]*2
        inversions += winners == ["other"]*2
        two_dist += winners == ["third"]*2
        bad = sum(outcome in ("third", "other") for outcome in winners)
        two_errors += bad == 2
        any_wrong += bad > 0
        errors += bad
    require(hits + errors + silent + tied == 8 and errors == wrong_pair+distractor, "Count identities")
    return (hits, errors, tied, silent, both, inversions, spikes, wrong_pair, distractor, two_errors,
            two_dist, any_wrong, tied_wrong)


def block(values, current, mode, n):
    t = dict(zip(FIELDS, zip(*(decode(v, current, mode, n) for v in values)), strict=True))
    t["margen_doble"] = [a-b for a,b in zip(t["Ambas"], t["Ambas_invertidas"], strict=True)]
    t["margen"] = [a-b for a,b in zip(t["Aciertos"], t["Fallos"], strict=True)]
    return t


def check_summary(row, t, n):
    for k in FIELDS if n == 3 else FIELDS[:7]:
        close(row[k], sum(t[k]), k)
    active = 1024-sum(t["Silencios"])
    check = dict(redes=128, Oportunidades=1024, Respuestas=active,
                 sin_respuesta=t["Silencios"].count(8), algun_doble=128-t["Ambas"].count(0),
                 con_respuesta=active/1024, correctas=sum(t["Aciertos"])/1024,
                 margen=sum(t["margen"])/1024, doble=sum(t["Ambas"])/512,
                 doble_inversion=sum(t["Ambas_invertidas"])/512, ventaja_doble=sum(t["margen_doble"])/512)
    if n == 2:
        ratios = [(a+e/2)/(8-s) for a,e,s in zip(t["Aciertos"], t["Empates"], t["Silencios"]) if s < 8]
        check["condicion_red"] = sum(ratios)/len(ratios) if ratios else None
        check["condicion_conjunto"] = (sum(t["Aciertos"])+sum(t["Empates"])/2)/active if active else None
    for k, v in check.items():
        close(row[k], v, k)


def scores():
    key, dest, tag = {}, {}, {}
    data = counts("key")
    for series in ("inicial", "nueva"):
        for r in rows(f"claves_{series}_decisiones"):
            pair, window = int(r["par"]), r["ventana"]
            c, choices = CURRENT.index(r["corriente"]), int(r["opciones"])
            label = r["intervencion"]
            idx = (series, window, choices, c, label)
            require(idx not in key and r["serie"] == series, "Key summary")
            key[idx] = block(data[series, pair, window], c, KEYS[pair].index(label), choices)
            check_summary(r, key[idx], choices)
    second = counts("destination")
    for series in ("inicial", "nueva"):
        for win in WINDOWS:
            require(data[series, 4, win] == second[series, 0, win], "X2 reference mismatch")
        for r in rows(f"destino_{series}_respuestas"):
            window = r["ventana"]
            c = CURRENT.index(r["corriente"])
            gate, mode = DEST.index(r["rama"]), int(r["activa"])
            idx = series, window, c, gate, mode
            require(idx not in dest and r["serie"] == series, "Destination summary")
            result = block(second[series, gate, window], c, mode, 3)
            check_summary(r, result, 3)
            dest[idx] = result["margen_doble"]
    tag_data = counts("plasticity")
    for r in rows("plasticidad_vertices"):
        c, h, mask = CURRENT.index(r["corriente"]), SUPPORT.index(r["pregunta"]), int(r["mascara"])
        require((c,h,mask) not in tag and r["bits"] == f"{mask:04b}"[::-1], "Plasticity mask")
        result = block(tag_data["origen", mask, "sp_late"], c, h, 2)
        check_summary(r, result, 2)
        tag[c,h,mask] = result
    require((len(key), len(dest), len(tag)) == (240,120,64), "Number of summaries")
    return key, dest, tag
