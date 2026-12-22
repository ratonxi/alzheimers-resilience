"""Summary functions for the one-line stress dataset. All units are libraries or library groups."""
from itertools import product
from math import log2
from statistics import fmean


def require(ok, label):
    if not ok:
        raise ValueError(label)


def measurements(counts, depth, arms, include_ratio=True):
    """Apply the same two lists without relearning their directions."""
    require(depth > 0 and sum(counts.values()) <= depth, "Library depth")
    require(min(counts.values()) >= 0, "Negative counts")
    require(set(("VGF","SCG2")) <= counts.keys(), "Target missing")

    def cpm(name, offset):
        return log2(offset + 1_000_000*counts[name]/depth)

    def arm(genes, offset):
        present = [k for k in genes if k in counts]
        require(len(present) >= 80, "Insufficient signature coverage")
        return fmean(cpm(k,offset) for k in present)

    up,down = arms
    a,b = arm(up,0.5),arm(down,0.5)
    v,s = counts["VGF"],counts["SCG2"]
    result = dict(score=a-b, up=a, down=b)
    if include_ratio:
        require(min(v,s) > 0, "Zero count in unregularized ratio")
        result["ratio"] = log2(v/s)
    for symbol in ("VGF","SCG2","HSPA1A","HSPA1B"):
        if symbol in counts:
            result[symbol] = cpm(symbol,0.5)
    result["ratio_cpm"] = result["VGF"] - result["SCG2"]
    result["ratio_half"] = log2((v+0.5)/(s+0.5))
    result["score_low"] = arm(up,0.1)-arm(down,0.1)
    result["score_high"] = arm(up,1.)-arm(down,1.)
    return result


def compare(before, immediate, late):
    early = immediate-before
    after = late-before
    return dict(early=early,after=after,shift=late-immediate,closer=int(abs(after)<abs(early)),
                crossed=int(early*after<0))


def summary(pre, end, post):
    groups = pre,end,post
    require(all(len(x)==3 for x in groups), "Three libraries per time")
    means = list(map(fmean, groups))
    values = compare(*means)
    out = dict(baseline=means[0],end=means[1],late=means[2],**values)
    trials = []
    for omit in product(range(3),repeat=3):
        kept = [fmean(v for k,v in enumerate(x) if k!=j) for x,j in zip(groups,omit,strict=True)]
        trials.append(compare(*kept))
    out["omissions"] = len(trials)
    for key in ["early","after","shift"]:
        out[key+"_low"] = min(t[key] for t in trials)
        out[key+"_high"] = max(t[key] for t in trials)
    for key in ["closer","crossed"]:
        out[key+"_count"] = sum(t[key] for t in trials)
    return out
