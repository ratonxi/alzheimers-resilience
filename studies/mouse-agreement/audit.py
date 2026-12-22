"""Verify the mouse contrasts from the two readers' outputs with the standard library."""
import argparse
import csv
import hashlib
from itertools import combinations
from math import fsum, isclose, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
DATA = HERE / "aggregates"
ORDER = ("treatment_5xFAD", "treatment_WT", "genotype_vehicle", "genotype_treated")
START = dict(zip(ORDER, [(5,15), (0,10), (0,5), (10,15)], strict=True))
ALLOCATION = tuple(combinations(range(10),5))
SEXES = ("female", "male")
SCALES = ("original", "centered")
FILES = ("changes", "products", "tests", "permutations", "omissions")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(x, y, label="Numeric mismatch"):
    require(isclose(float(x), float(y), abs_tol=1e-11, rel_tol=1e-9),label)


def verify_files():
    files = set()
    for line in (HERE/"SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ",1)
        file = (HERE / name).resolve()
        require(file.is_relative_to(HERE) and file not in files,"Manifest")
        require(hashlib.sha256(file.read_bytes()).hexdigest() == digest, name)
        files.add(file)
    require(set(DATA.glob("*.tsv")) <= files, "Unlisted file")


def compare_refit(folder):
    count = 0
    for part in FILES:
        file = f"agreement_{part}.tsv"
        with (DATA/file).open(encoding="utf-8",newline="") as a, \
             (folder/file).open(encoding="utf-8",newline="") as b:
            x,y = [csv.reader(stream, delimiter="\t") for stream in (a,b)]
            header = next(x)
            require(header == next(y,None),file)
            for i,(r,s) in enumerate(zip(x,y,strict=True),start=2):
                count += 1
                for field,old,new in zip(header,r,s,strict=True):
                    if old != new:
                        close(old,new,f"{file} line {i}, {field}")
    return count


def read(key, fields):
    groups = {}
    with (DATA/f"agreement_{key}.tsv").open(encoding="utf-8",newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            idx = tuple(r[name] for name in fields.split())
            require(idx not in groups, "Duplicate "+key)
            groups[idx] = r
    return groups


def project(gram, starts, measured):
    """For the other sex, form its contrast first. Project ten columns onto it."""
    a,b = starts
    idx = list(range(a,a+5))+list(range(b,b+5))
    def item(i,j):
        return gram[i,j] if measured == "female" else gram[j,i]
    return [fsum(item(i,j)-item(i,k) for j,k in zip(idx[5:],idx[:5],strict=True))/5 for i in idx]


def difference(profile, assignment, omit=None):
    control = [v for i,v in enumerate(profile) if i in assignment and i != omit]
    exposed = [v for i,v in enumerate(profile) if i not in assignment and i != omit]
    return fsum(exposed)/len(exposed)-fsum(control)/len(control)


def holm(bounds):
    # Closed testing with Bonferroni local tests over all nonempty intersections.
    result = {k:0. for k in bounds}
    for size in range(1,len(bounds)+1):
        for group in combinations(bounds,size):
            q = min(1.,size * min(bounds[k] for k in group))
            for k in group:
                result[k] = max(result[k],q)
    return result


def check_scores(record, differences):
    n = len(differences)
    require(int(record["rows"]) == n == 2692, "Symbol count")
    items = sorted(((u*v,g) for g,(u,v) in differences.items()),key=lambda z:(-abs(z[0]),z[1]))
    total = fsum(x for x,_ in items)
    norms = [fsum(pair[i]**2 for pair in differences.values()) for i in range(2)]
    close(record["cosine"],total/sqrt(norms[0]*norms[1]))
    pos = sum(x>0 for x,_ in items)
    require(pos == int(record["positive"]), "Directional agreement")
    close(record["percent_positive"],100*pos/n)
    for k in [1,10,50]:
        close(record[f"drop{k}"],fsum(x for x,_ in items[k:])/(n-k))
    close(record["score"],total/n)
    return total/n


def audit():
    verify_files()
    tests = read("tests","scale contrast")
    gram = read("products","scale female male")
    changes = read("changes","scale contrast symbol")
    assignments = read("permutations","scale contrast sex index")
    omissions = read("omissions","scale contrast sex position")
    symbols = sorted({k[-1] for k in changes})
    require(len(symbols)==2692 and len(changes)==2692*8 and len(tests)==8,"Coverage")
    estimates = {}
    for scale in SCALES:
        matrix = {(i,j):float(gram.pop((scale,str(i),str(j)))["score"])
                  for i in range(20) for j in range(20)}
        for j in range(20):
            close(fsum(matrix[i,j] for i in range(20)),0)
            close(fsum(matrix[j,i] for i in range(20)),0)
        bounds = {}
        for contrast in ORDER:
            key = scale,contrast
            record = tests[key]
            rows = {g:changes.pop((*key,g)) for g in symbols}
            pairs = {g:tuple(float(r[s]) for s in SEXES) for g,r in rows.items()}
            estimates[key] = pairs
            current = check_scores(record,pairs)
            pvals = []
            for sex in SEXES:
                v = project(matrix,START[contrast],sex)
                null = [difference(v,take) for take in ALLOCATION]
                close(null[0],current)
                for k,score in enumerate(null):
                    r = assignments.pop((*key,sex,str(k)))
                    close(score,r["score"],"Projected reassignment")
                    close(score,-null[-k-1],"Swapped groups")
                tail = sum(abs(val) >= abs(current)-1e-12 for val in null)
                require(len(null) == 252 and tail == int(record["tail_"+sex]),"Exact count")
                pvals.append(tail/len(null))
                close(record["p_"+sex],pvals[-1])
                for i in range(10):
                    r = omissions.pop((*key,sex,str(i)))
                    close(r["score"],difference(v,ALLOCATION[0],i))
            bounds[contrast] = max(pvals)
            close(record["p_both"],bounds[contrast])
        for name,value in holm(bounds).items():
            close(tests[scale,name]["holm4"],value)
    require(not (gram or changes or assignments or omissions), "Unmatched rows")
    for h in range(2):
        for contrast in ORDER:
            offsets = [estimates["original",contrast][g][h]-estimates["centered",contrast][g][h]
                       for g in symbols]
            close(min(offsets),max(offsets),"Column centering")
        for scale in SCALES:
            for g in symbols:
                ad,tw,dw,at = [estimates[scale,c][g][h] for c in ORDER]
                close(dw+ad,at+tw,"Group contrast identity")
    return tests


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refit", type=Path, help="Compare rebuilt output with all published tables")
    args = p.parse_args()
    tests = audit()
    print("Verified 4,032 whole-column assignments, 160 omissions, both Holm families and 2,692 symbols.")
    if args.refit:
        print("Matched",compare_refit(args.refit),"rebuilt rows.")
    for key,r in tests.items():
        print(*key, "score", round(float(r["score"]),6), "Holm",round(float(r["holm4"]),6))
