"""Follow the frozen activity score through an acute stress and a later RNA measurement."""
import argparse
import csv
from pathlib import Path
from statistics import fmean
import sys

from measurements import measurements, summary
from source import PROJECT, METHODS, TIMES, datasets, require

sys.path.insert(0,str(PROJECT))
import reproduce


TARGETS = ("VGF","SCG2","HSPA1A","HSPA1B")


def write(folder, key, rows):
    folder.mkdir(exist_ok=True,parents=True)
    file = folder / f"recovery_{key}.tsv"
    with file.open("x",encoding="utf-8",newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n", delimiter="\t")
        writer.writeheader()
        for row in rows:
            require(row.keys() == rows[0].keys(), "Output layout")
            writer.writerow({k:format(v,".16g") if isinstance(v,float) else v for k,v in row.items()})
    print(file.name,len(rows),flush=True)


def analyse(folder, out, download=False):
    a,b = reproduce.signature()
    panel = set(a+b+TARGETS)
    n,reasons,groups = datasets(folder,panel,download)
    require(all(reasons[x] == "measured" for x in TARGETS[:2]), "Ratio gene missing")
    mapping = [dict(arm=arm,symbol=g,status=reasons[g])
               for arm,names in [("up",a),("down",b),("context",TARGETS)] for g in names]
    print("Source rows",n,"missing",[(r["arm"],r["symbol"]) for r in mapping if r["status"]!="measured"])
    depth,changes,means = [],[],[]
    for mode in METHODS.values():
        include = all(x["VGF"]>0 and x["SCG2"]>0 for t in TIMES.values() for _,x in groups[mode,t])
        per_time = []
        for t in TIMES.values():
            group = groups[mode,t]
            depths = [d for d,_ in group]
            values = []
            for d,counts in group:
                record = measurements(counts,d,(a,b),include)
                reproduce.close(record["score"],reproduce.score(counts,d),"Frozen definition")
                values.append(record)
            require(len(values)==3 and all(set(x)==set(values[0]) for x in values), "Library coverage")
            row = dict(model=mode,time=t,rows=n,libraries=len(group),min_depth=min(depths),
                       max_depth=max(depths),total_depth=sum(depths))
            for g in TARGETS:
                if reasons[g] != "measured":
                    continue
                row[g+"_detected"] = sum(x[g]>0 for _,x in group)
                row[g+"_total"] = sum(x[g] for _,x in group)
            depth.append(row)
            per_time.append(values)
            for k in values[0]:
                means.append(dict(model=mode,time=t,metric=k,mean=fmean(x[k] for x in values)))
        for key in per_time[0][0]:
            groups_of_three = [[x[key] for x in values] for values in per_time]
            result = summary(*groups_of_three)
            changes.append(dict(model=mode,metric=key,**result))
            print(mode,key,*(round(result[k],5) for k in
                ("early","after","shift","closer_count","crossed_count")),flush=True)
    for k,data in (("coverage",mapping), ("depth",depth), ("means",means), ("changes",changes)):
        write(out,k,data)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,default=PROJECT.parent/"recovery_source")
    p.add_argument("--out",type=Path,default=PROJECT/"results/stress-recovery")
    p.add_argument("--download",action="store_true",help="Fetch missing pinned files from the providers")
    args = p.parse_args()
    analyse(args.inputs,args.out,args.download)
