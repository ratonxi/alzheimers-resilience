"""Follow-up after seeing the primary table. Where did the wrong answers go?"""
import argparse
from collections import Counter
import csv
from itertools import product
from pathlib import Path

from scores import BACKGROUNDS, CURRENT, SUPPORT, close, read_window, require, rows


LABELS = ("C", "W", "S", "T")
HISTORIES = tuple(x+y for x,y in product(LABELS,repeat=2))


def classify(b,d,expect_b):
    if b == d:
        return "S" if b == 0 else "T"
    return "C" if (b>d)==expect_b else "W"


def histories(spikes, current, support):
    """Two symbols per history. The first is for A, the second for C."""
    choices = ((True,False),(True,False),(False,True),(False,True))
    for j,key in enumerate(choices):
        idx = 16*current + 4*j + 2*support
        yield "".join(classify(spikes[32+idx+q],spikes[96+idx+q],k) for q,k in enumerate(key))


def paired(data,series,c,h):
    table = Counter()
    for mask,(before,after) in product(BACKGROUNDS,(("bajo","post"),("pre","alto"))):
        a,b = (data[series,mask,phase] for phase in (before,after))
        for x,y in zip(a,b,strict=True):
            table.update(zip(histories(x,c,h),histories(y,c,h),strict=True))
    require(sum(table.values())==4096,"Matched histories")
    questions = Counter()
    for (x,y),n in table.items():
        for i,j in zip(x,y,strict=True):
            questions[i,j] += n
    require(sum(questions.values())==8192,"Matched questions")
    return table, questions


def margins(table, label):
    left = sum(n for (x,y),n in table.items() if x==label)
    right = sum(n for (x,y),n in table.items() if y==label)
    return left,right


def reconstruct():
    data = read_window("split","sp_late")
    profile = {(r["serie"],r["corriente"],r["pregunta"],r["medida"]):r["estimacion"]
               for r in rows("perfiles") if r["estado"]=="cuatro" and r["contraste"]=="post"
               and r["ventana"]=="sp_late"}
    for series,c,h in product(("exigente","nueva"),range(2),range(2)):
        pairs,single = paired(data,series,c,h)
        key = series,CURRENT[c],SUPPORT[h]
        for table, mapping in [(pairs, {"CC":"doble","WW":"doble_invertida"}),
                               (single,dict(C="aciertos",W="fallos",S="silencios",T="empates"))]:
            for code,measure in mapping.items():
                a,b = margins(table,code)
                close(profile[key+(measure,)],(b-a)/sum(table.values()),measure)
        for tag, labels, table in [("query",LABELS,single),("history",HISTORIES,pairs)]:
            n = sum(table.values())
            for x,y in product(labels,repeat=2):
                yield dict(series=key[0],current=key[1],support=key[2],unit=tag,
                           before=x,after=y,count=table[x,y],total=n)


def check_transitions():
    count = 0
    for actual, ref in zip(reconstruct(),rows("transitions"),strict=True):
        require({k:str(v) for k,v in actual.items()}==ref,"Transition table")
        count += 1
    require(count==2176,"Transition count")
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,help="Write the reconstructed table to a new file")
    args = parser.parse_args()
    if args.out:
        values = list(reconstruct())
        with args.out.open("x",encoding="utf-8",newline="") as out:
            writer = csv.DictWriter(out,fieldnames=values[0].keys(),delimiter="\t",lineterminator="\n")
            writer.writeheader()
            writer.writerows(values)
    else:
        print("Verified",check_transitions(),"matched transition cells.")
    data = read_window("split","sp_late")
    for s,c,h in product(("exigente","nueva"),range(2),range(2)):
        p,q = paired(data,s,c,h)
        print(s,CURRENT[c],SUPPORT[h],"C,W,S,T,CC")
        print(*(margins(q,k) for k in LABELS),margins(p,"CC"),"W to C,S and C to W,S",
              q["W","C"],q["W","S"],q["C","W"],q["C","S"])


if __name__ == "__main__":
    main()
