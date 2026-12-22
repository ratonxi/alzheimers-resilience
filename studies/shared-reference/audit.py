"""Verify the mouse proteome analysis from aggregate products, using only the standard library."""
import argparse
import csv
import hashlib
from itertools import combinations
from math import atan, cos, exp, fsum, isclose, lgamma, log, log2, pi, sqrt
from pathlib import Path
from statistics import mean, variance


HERE = Path(__file__).resolve().parent
DATA = HERE / "aggregates"
GROUPS = "WDTA"
SEXES = ("female", "male")
ASSIGNMENTS = list(combinations(range(10), 5))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(x, y, label="Numeric check"):
    require(isclose(float(x), float(y), rel_tol=1e-9, abs_tol=1e-11), label)


def rows(key):
    with (DATA / f"reference_{key}.tsv").open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def integrity():
    names = set()
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf8").splitlines():
        digest, relative = line.split("  ", 1)
        p = (HERE / relative).resolve()
        require(p not in names and p.is_relative_to(HERE), "Manifest path")
        require(hashlib.sha256(p.read_bytes()).hexdigest() == digest, relative)
        names.add(p)
    require(set(p.resolve() for p in DATA.glob("*.tsv")) <= names, "Unlisted file")


def similarity(gram, group, other):
    """Average protein-wise inner product of two group means."""
    return fsum(gram[min(i,j),max(i,j)] for i in group for j in other)/(len(group)*len(other))


def distinct(gram, group):
    n = len(group)
    return fsum(gram[min(i,j),max(i,j)] for i in group for j in group if i != j)/(n*(n-1))


def basic(g, w, d, a):
    """Dropping self-products of D is equivalent to using disjoint reference columns."""
    same = similarity(g,d,d)
    fixed = similarity(g,w,a) - similarity(g,d,a) - similarity(g,w,d)
    return same+fixed, distinct(g,d)+fixed


def all_terms(g, w, d, t, a):
    shared, corrected = basic(g,w,d,a)
    adjustment = similarity(g,w,w) - distinct(g,w)
    specific = shared + similarity(g,d,t) - similarity(g,w,t) - similarity(g,d,w) + similarity(g,w,w)
    gap = similarity(g,d,d)+similarity(g,w,w)-2*similarity(g,w,d)
    return dict(shared=shared, correction_D=shared-corrected, corrected=corrected, specific=specific,
                correction_W=adjustment, adjusted_specific=specific-(shared-corrected)-adjustment,
                squared_gap=gap, corrected_squared_gap=gap-(shared-corrected)-adjustment)


def quantile(values, q):
    v = sorted(values)
    rank = q*(len(v)-1)
    i = int(rank)
    return v[i]+(rank-i)*(v[min(i+1,len(v)-1)]-v[i])


def probability(v):
    eps = 1e-12*max(1.,abs(v[0]))
    lower = sum(x <= v[0]+eps for x in v)
    upper = sum(x >= v[0]-eps for x in v)
    return lower, upper, min(1.,2*min(lower,upper)/len(v))


def check_target(single, projections, summary):
    # Average treatment contrasts conditional on assigning one column to D.
    # This recovers each log value relative to its ten-column mean.
    deviations = [-4.5*mean(v for a,v in zip(ASSIGNMENTS, projections, strict=True) if i in a)
                  for i in range(10)]
    for assignment, effect in zip(ASSIGNMENTS, projections, strict=True):
        close(-2*mean(deviations[i] for i in assignment), effect, "Target permutation structure")
    original, treated = single[0,0], single[1,0]
    v0, v1 = single[2,0], single[3,0]
    close(variance(deviations[:5]),v0)
    close(variance(deviations[5:]),v1)
    close(projections[0],treated-original)
    close(summary["log2_change"],treated-original)
    close(summary["percent"],100*(2**(treated-original)-1))
    se = sqrt((v0+v1)/5)
    df = 4*(v0+v1)**2/(v0**2+v1**2)
    close(summary["se"],se)
    close(summary["df"],df)
    lower, upper = [log2(1+float(summary[k])/100) for k in ("low","high")]
    close((upper+lower)/2,treated-original)
    # Check the Welch critical value by numerically integrating the Student density.
    steps = 2048
    width = atan((upper-lower)/(2*se*sqrt(df))) / steps
    mass = fsum((1 if j in (0,steps) else 4 if j%2 else 2) * cos(j*width)**(df-1)
                for j in range(steps+1))*width/3
    normalizer = exp(.5*log(pi)+lgamma(df/2)-lgamma((df+1)/2))/2
    close(mass/normalizer,.95,"Welch interval")


def compare_refit(folder):
    """Check all six workbook-derived tables and the optional second reader, cell by cell."""
    done = {}
    files = ("support", "metrics", "omissions", "tests", "permutations", "nampt", "products")
    for key in files:
        name = f"reference_{key}.tsv"
        new = folder / name
        if key == "products" and not new.is_file():
            continue
        with (DATA / name).open(encoding="utf-8", newline="") as a, \
             new.open(encoding="utf-8", newline="") as b:
            original = csv.reader(a, delimiter="\t")
            refit = csv.reader(b, delimiter="\t")
            header = next(original)
            require(header == next(refit, None), f"{name} header")
            count = 0
            for k, (left, right) in enumerate(zip(original, refit, strict=True), start=2):
                count += 1
                require(len(header) == len(left) == len(right), f"{name} line {k}")
                for label, x, y in zip(header, left, right, strict=True):
                    if x != y:
                        close(x, y, f"{name} line {k}, column {label}")
            done[key] = count
    return done


def audit():
    integrity()
    products, coverage = {}, {}
    for r in rows("products"):
        key = r["sex"],r["set"]
        index = int(r["i"]),int(r["j"])
        matrix = products.setdefault(key,{})
        require(index not in matrix and coverage.setdefault(key,int(r["features"])) == int(r["features"]),
                "Product coverage")
        matrix[index] = float(r["value"])
    require(len(products) == 10 and sum(map(len, products.values())) == 1108, "Products")
    tests = {(r["sex"],r["statistic"]):r for r in rows("tests")}
    require(len(tests) == 12, "Summary set")
    summary = {r["sex"]:r for r in rows("support")}
    target = {r["sex"]:r for r in rows("nampt")}
    for sex in SEXES:
        baseline, projected = products[sex,"all20"], products[sex,"opposite"]
        s = summary[sex]
        n, m = coverage[sex,"all20"], coverage[sex,"complete15"]
        require(n == int(s["complete20"]) == coverage[sex,"centered"], "Rows")
        require(m == int(s["complete15"]) and n <= m <= int(s["rows"]), "Broader rule")
        require(n == sum(int(s[k]) for k in ("unique_symbols","repeated_rows","other_labels")), "Mapping")
        require(int(s["zero_cells"]) >= int(s["rows_with_zero"]) == int(s["rows"])-n, "Zeros")
        require(int(s["negative_cells"]) == int(s["missing_cells"]) == 0, "Other missing values")
        groups = [list(range(5*i,5*i+5)) for i in range(4)]
        metrics = [r for r in rows("metrics") if r["sex"] == sex]
        require(len(metrics) == 2, "Two scales")
        for r in metrics:
            g = products[sex,r["analysis"]]
            result = all_terms(g,*groups)
            for k,val in result.items():
                close(r[k],val,k)
            for k,k2 in [("split10","corrected"), ("split100_specific","adjusted_specific"),
                         ("split100_gap","corrected_squared_gap")]:
                close(r[k],result[k2],k)
        omitted = [r for r in rows("omissions") if r["sex"] == sex]
        require(len({(v["group"],v["replicate"]) for v in omitted}) == len(omitted) == 20, "Omissions")
        for r in omitted:
            reduced = [x.copy() for x in groups]
            reduced[GROUPS.index(r["group"])].pop(int(r["replicate"])-1)
            for k,v in all_terms(baseline,*reduced).items():
                close(r[k],v,k)
        null = [r for r in rows("permutations") if r["sex"] == sex]
        old = groups[1]+groups[3]
        for j,(choice,ref) in enumerate(zip(ASSIGNMENTS,null,strict=True)):
            require(int(ref["index"]) == j,"Permutation order")
            control = [i for i in range(10) if i not in choice]
            d, a = [[old[i] for i in part] for part in (choice,control)]
            common, split = basic(baseline, groups[0], d, a)
            close(common,ref["shared"])
            close(split,ref["corrected"])
            close(basic(products[sex,"centered"],groups[0],d,a)[1],ref["centered"])
            close(basic(products[sex,"complete15"],groups[0],[5+i for i in choice],
                        [5+i for i in control])[1],ref["complete15"])
            cross = mean(projected[i,0] for i in choice) - mean(projected[i,0] for i in control)
            close(cross, ref["opposite"])
        check_target(products[sex,"Nampt_summary"],[float(r["Nampt"]) for r in null],target[sex])
        for measure, count in [("corrected",n), ("opposite",coverage[sex,"opposite"]), ("Nampt",1),
                               ("shared",n), ("centered",n), ("complete15",m)]:
            t = tests[sex,measure]
            values = [float(r[measure]) for r in null]
            lower, upper, p = probability(values)
            require((lower,upper,252,count) == tuple(int(t[k]) for k in
                    ("lower_tail","upper_tail","permutations","rows")), "Permutation test")
            close(t["p"],p)
            close(t["value"],values[0])
            for k,q in zip(("null_min","null_025","null_median","null_975","null_max"),
                           (0,.025,.5,.975,1), strict=True):
                close(t[k],quantile(values,q))
    for name in ("corrected","opposite","Nampt"):
        u,v = sorted([tests[s,name] for s in SEXES], key=lambda r:float(r["p"]))
        first = min(1.,2*float(u["p"]))
        close(u["holm2"],first)
        close(v["holm2"],max(first,float(v["p"])))
    return tests


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refit", type=Path, help="Compare rebuilt tables in this directory")
    args = parser.parse_args()
    result = audit()
    if args.refit is not None:
        checked = compare_refit(args.refit)
        print("Matched", len(checked), "tables and", sum(checked.values()), "rebuilt rows.")
    print("Verified 504 whole-column assignments, 40 omissions, split identities and three Holm families.")
    for s in SEXES:
        ref, split = [float(result[s,k]["value"]) for k in ("shared","corrected")]
        print(s, "shared", round(ref,6), "corrected", round(split,6),
              "decrease", f"{1-split/ref:.2%}", "Holm", float(result[s,"corrected"]["holm2"]))
