"""Independent check from the GENCODE GTF and the original source table. No packages."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from itertools import combinations, product
from math import fsum, isclose, log2
from pathlib import Path
import re

from source import COUNTS, PINS, PROJECT, get, require


HERE = Path(__file__).resolve().parent
GTF = ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/"
       "gencode.v44.annotation.gtf.gz")
PINS[GTF] = (49721965, "01f817afed65feee863361b4baf30a95e722ee5c5d508ff77b04106ef7ba20d3")


def annotation(gtf):
    ids, syms = defaultdict(set),defaultdict(set)
    with gzip.open(gtf,"rt",encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if fields[2] != "gene":
                continue
            gene = re.search(r'\bgene_id "(ENSG\d{11})\.\d+"',fields[8])
            symbol = re.search(r'\bgene_name "([^"]+)"',fields[8])
            if gene and symbol:
                ids[symbol[1]].add(gene[1])
                syms[gene[1]].add(symbol[1])
    return {s:next(iter(v)) for s,v in ids.items() if len(v)==1 and len(syms[next(iter(v))])==1}


def table(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def close(a,b):
    require(isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-11),"Source recalculation mismatch")


def mean(v):
    return fsum(v)/len(v)


def indicators(depth, values, names):
    def expr(gene,k):
        return log2((values[gene]*1_000_000 + k*depth)/depth)

    def halves(offset):
        return [mean([expr(k,offset) for k in arm]) for arm in names]

    def score(pseudo):
        a,b = halves(pseudo)
        return a-b

    up,down = halves(.5)
    v,s = values["VGF"],values["SCG2"]
    out = dict(up=up,down=down,score=up-down,score_low=score(.1),score_high=score(1.))
    for k in ["VGF","SCG2","HSPA1A","HSPA1B"]:
        if k in values:
            out[k]=expr(k,.5)
    out.update(ratio_cpm=log2((v*2e6+depth)/(s*2e6+depth)),ratio_half=log2(2*v+1)-log2(2*s+1))
    if min(v,s)>0:
        out["ratio"]=log2(v)-log2(s)
    return out


def evaluate(rows, maps):
    compared = 0
    for row in rows:
        mode,key = row["model"],row["metric"]
        triplets = [[v[key] for v in maps[mode,t]] for t in ("U","0","24")]
        pre,end,late = map(mean,triplets)
        for k,calc in zip(["baseline","end","late","early","after","shift"],
                          [pre,end,late,end-pre,late-pre,late-end], strict=True):
            close(row[k],calc)
        pairs = [[(i+j)/2 for i,j in combinations(v,2)] for v in triplets]
        runs = [(y-x,z-x,z-y) for x,y,z in product(*pairs)]
        require(len(runs)==int(row["omissions"])==27,"Pair counts")
        for idx,name in enumerate(("early","after","shift")):
            close(row[name+"_low"],min(x[idx] for x in runs))
            close(row[name+"_high"],max(x[idx] for x in runs))
        close(row["closer_count"],sum(abs(b)<abs(a) for a,b,_ in runs))
        close(row["crossed_count"],sum(a*b<0 for a,b,_ in runs))
        compared+=1
    print("GTF reader verified",compared,"profiles and",27*compared,"two-library subsets.")


def check(folder,download,out):
    lookup = annotation(get(folder,GTF,download))
    coverage = table(HERE/"aggregates/recovery_coverage.tsv")
    symbols = {row["symbol"] for row in coverage}
    wanted = {lookup[g]:g for g in symbols if g in lookup}
    with gzip.open(get(folder,COUNTS,download),"rt",encoding="utf-8",newline="") as f:
        next(f)
        header = next(f).rstrip().split("\t")[6:]
        tags = [re.fullmatch(r"(NGN|NK)_(0|24|U)_([ABC])\.markdup\.sorted\.bam",h).groups()
                for h in header]
        require(set(tags)==set(product(("NGN","NK"),("U","0","24"),"ABC")), "Group labels")
        total = Counter()
        missing = []
        matched = defaultdict(list)
        count = 0
        # The file includes long feature-coordinate fields. Only counts are used here.
        for line in f:
            gene = line.split("\t",1)[0].split(".",1)[0]
            vals = line.rstrip("\n\r").rsplit("\t",18)[1:]
            if all(x=="" for x in vals):
                missing.append(gene)
                continue
            row = dict(zip(tags,map(int,vals),strict=True))
            total.update(row)
            if gene in wanted:
                matched[wanted[gene]].append(row)
            count += 1
        require(missing==["ENSG00000145362"] and count==61543,"Unmeasured gene")
    data = {g:r[0] for g,r in matched.items() if len(r)==1}
    expected = {r["symbol"] for r in coverage if r["status"]=="measured"}
    require(expected <= data.keys(), "GTF mapping does not recover the primary panel")
    sig = table(PROJECT/"evidence/signature.tsv")
    arms = [[x["gen"] for x in sig if x["sentido"]==k and x["gen"] in expected] for k in ("1","-1")]
    print("GTF matches",len(expected),"unique genes, arms",*map(len,arms))
    profiles = defaultdict(list)
    for tag in tags:
        mode = {"NGN":"iPSC","NK":"direct"}[tag[0]]
        v = indicators(total[tag],{g:r[tag] for g,r in data.items()},arms)
        profiles[mode,tag[1]].append(v)
    for row in table(HERE/"aggregates/recovery_depth.tsv"):
        mode = {"iPSC":"NGN","direct":"NK"}[row["model"]]
        t = {"baseline":"U","end":"0","late":"24"}[row["time"]]
        which = [k for k in tags if k[:2]==(mode,t)]
        sizes = [total[k] for k in which]
        require(len(which)==3, "Three columns")
        close(min(sizes),row["min_depth"])
        close(max(sizes),row["max_depth"])
        close(sum(sizes),row["total_depth"])
        for g in ("VGF","SCG2"):
            close(sum(data[g][k] for k in which),row[g+"_total"])
            close(sum(data[g][k]>0 for k in which),row[g+"_detected"])
    evaluate(table(HERE/"aggregates/recovery_changes.tsv"),profiles)
    larger = [[x["gen"] for x in sig if x["sentido"]==k and x["gen"] in data] for k in ("1","-1")]
    print("GTF-only mapping arms",*map(len,larger),"additional genes",sorted(set(data)-expected))
    extended = defaultdict(list)
    for tag in tags:
        mode = {"NGN":"iPSC","NK":"direct"}[tag[0]]
        v = indicators(total[tag],{g:r[tag] for g,r in data.items()},larger)
        extended[mode,tag[1]].append(v)
    results = []
    for mode in ("iPSC","direct"):
        for key in ("score","VGF","SCG2","ratio_cpm","HSPA1A","HSPA1B"):
            if key not in extended[mode,"U"][0]:
                continue
            x,y,z = [mean([v[key] for v in extended[mode,g]]) for g in ("U","0","24")]
            results.append(dict(model=mode,metric=key,n_up=len(larger[0]),n_down=len(larger[1]),
                                baseline=x,end=y,late=z,early=y-x,after=z-x,shift=z-y))
            print(mode,key,round(y-x,5),round(z-x,5),flush=True)
    file = "recovery_annotation.tsv"
    if (HERE/"aggregates"/file).is_file():
        for actual,stored in zip(results,table(HERE/"aggregates"/file),strict=True):
            require(actual.keys()==stored.keys(),"Schema")
            for key,number in actual.items():
                if number != stored[key]:
                    close(number,stored[key])
        print("Matched the alternate annotation table.")
    out.mkdir(exist_ok=True,parents=True)
    with (out/file).open("x",encoding="utf-8",newline="") as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys(), lineterminator="\n", delimiter="\t")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,default=PROJECT.parent/"recovery_source")
    p.add_argument("--download",action="store_true",help="Fetch the pinned GTF and counts if missing")
    p.add_argument("--out",type=Path,default=PROJECT/"results/stress-recovery")
    args = p.parse_args()
    check(args.inputs,args.download,args.out)
