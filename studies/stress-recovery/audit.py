"""Verify the recovery summaries without opening provider data. Standard library only."""
import argparse
import csv
import hashlib
from math import isclose, isfinite
from pathlib import Path


HERE = Path(__file__).resolve().parent
DATA = HERE / "aggregates"
NAMES = ("depth", "means", "changes", "coverage")
MODELS = ("iPSC","direct")
TIMES = ("baseline","end","late")


def require(ok, label):
    if not ok:
        raise ValueError(label)


def close(x,y):
    require(isclose(float(x),float(y),abs_tol=1e-10,rel_tol=1e-9),"Profile mismatch")


def hashes():
    seen = set()
    for line in (HERE/"SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest,name = line.split("  ",1)
        p = (HERE / name).resolve()
        require(p not in seen and p.is_relative_to(HERE),"Duplicate or unexpected path")
        require(hashlib.sha256(p.read_bytes()).hexdigest()==digest,name)
        seen.add(p)
    require(set(DATA.glob("*.tsv"))<=seen,"Unlisted summary")


def table(key,folder=DATA):
    with (folder/f"recovery_{key}.tsv").open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def compare(folder):
    count = 0
    parts = NAMES + (("annotation",) if (folder/"recovery_annotation.tsv").is_file() else ())
    for part in parts:
        for x,y in zip(table(part),table(part,folder),strict=True):
            require(list(x) == list(y), "Unexpected header")
            for k,v in x.items():
                if v!=y[k]:
                    close(v,y[k])
            count += 1
    print("Matched",count,"rebuilt rows.")


def records(kind, columns):
    out = {}
    for row in table(kind):
        key = tuple(row[c] for c in columns.split())
        require(key not in out, "Duplicate "+kind)
        out[key] = row
    return out


def audit_row(row, values):
    pre,end,late = values
    for key,v in zip(TIMES,values,strict=True):
        close(row[key],v)
    early,after = end-pre, late-pre
    require(int(row["closer"])==int(abs(after)<abs(early)), "Closeness")
    require(int(row["crossed"])==int(early*after<0), "Overshoot")
    require(int(row["omissions"])==27, "Omissions")
    for key in ("closer_count","crossed_count"):
        require(0<=int(row[key])<=27, "Out-of-range count")
    for label,v in (("early",early),("after",after),("shift",late-end)):
        close(row[label],v)
        a,b = [float(row[label+"_"+suffix]) for suffix in ("low","high")]
        require(isfinite(v) and a-1e-12<=v<=b+1e-12, "Outside omission range")


def audit():
    hashes()
    cover = records("coverage","arm symbol")
    with (HERE.parents[1]/"evidence/signature.tsv").open(encoding="utf-8") as f:
        target = {("up" if r["sentido"]=="1" else "down",r["gen"]) for r in csv.DictReader(f,delimiter="\t")}
    require(set(cover)==target|{("context",s) for s in ("VGF","SCG2","HSPA1A","HSPA1B")}, "Names")
    require([sum(r["status"]=="measured" for r in cover.values() if r["arm"]==arm)
             for arm in ("up","down","context")]==[94,89,2],"Mapping")
    require(all(cover["context",s]["status"]=="measured" for s in ("VGF","SCG2")),"Targets")
    depth = records("depth","model time")
    means = records("means","model time metric")
    fit = records("changes","model metric")
    metrics = ["score","up","down","ratio","VGF","SCG2","ratio_cpm","ratio_half","score_low","score_high"]
    require(len(depth)==6 and len(means)==60 and len(fit)==20, "Tables")
    for mode in MODELS:
        for t in TIMES:
            d = depth[mode,t]
            require(int(d["rows"])==61543 and int(d["libraries"])==3,"Coverage")
            total = int(d["total_depth"])
            require(0<3*int(d["min_depth"])<=total<=3*int(d["max_depth"]),"Depth")
            for g in ("VGF","SCG2"):
                require(int(d[g+"_detected"])==3 and 3<=int(d[g+"_total"])<=total,"Target coverage")
            values = {k:float(means[mode,t,k]["mean"]) for k in metrics}
            close(values["up"]-values["down"],values["score"])
            close(values["VGF"]-values["SCG2"],values["ratio_cpm"])
        for k in metrics:
            values = [float(means[mode,t,k]["mean"]) for t in TIMES]
            audit_row(fit[mode,k],values)
    alternate = records("annotation","model metric")
    require(len(alternate)==12,"Annotation")
    for key,v in alternate.items():
        a,b,c = (float(v[k]) for k in TIMES)
        require(int(v["n_up"])>=94 and int(v["n_down"])>=89,"GTF coverage")
        close(b-a,v["early"])
        close(c-a,v["after"])
        close(c-b,v["shift"])
        if key[1] in ("VGF","SCG2","ratio_cpm"):
            for t in TIMES:
                close(v[t],fit[key][t])
    return fit


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refit",type=Path,help="Compare the four main output files and optional GTF results")
    args = p.parse_args()
    result = audit()
    if args.refit is not None:
        compare(args.refit)
    print("Verified 204 panel entries, six library groups, 20 profiles and the annotation check.")
    for m in MODELS:
        r,s = result[m,"ratio"],result[m,"score"]
        print(m,"late vs baseline, geometric mean VGF/SCG2 ratio",round(2**float(r["after"]),4),
              "score difference",round(float(s["after"]),4))
