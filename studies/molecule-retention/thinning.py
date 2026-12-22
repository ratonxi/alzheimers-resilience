"""What a marker gate selects after changing only the number of molecules observed."""
from itertools import product
from math import fsum
from pathlib import Path

RATES = (.25, .50, .75, .90, 1.)


def probability(k, m, rate):
    """Pass if >=2 molecules support the original class and none supports the other."""
    if min(k, m) < 0 or int(k) != k or int(m) != m or not 0 <= rate <= 1:
        raise ValueError("Nonnegative integer counts and a probability are required")
    if k < 2:
        return 0.
    miss = 1-rate
    return (1 - miss**k - k*rate*miss**(k-1)) * miss**m


def enumerate_probability(k, m, rate):
    terms = []
    for pattern in product((0, 1), repeat=k+m):
        if sum(pattern[:k]) >= 2 and not any(pattern[k:]):
            n = sum(pattern)
            terms.append(rate**n * (1-rate)**(k+m-n))
    return fsum(terms)


def table_for(data, reader, source):
    import numpy as np
    from scipy.stats import binom

    meta, panel, _ = data
    depth = meta.umi.to_numpy()
    features = meta.features.to_numpy()
    eligible = (depth >= 1000) & (features >= 500)
    sums = {"I": panel[:, 2:5].sum(axis=1, dtype=np.int64),
            "E": panel[:, 5:7].sum(axis=1, dtype=np.int64)}
    _, base = reader.classify(panel, depth, features, "base")
    group, people = np.unique(meta.who.to_numpy(), return_inverse=True)
    by_label = {c: meta.label.to_numpy() == c for c in ("I", "E")}
    labelled = {c: np.bincount(people, weights=x) for c, x in by_label.items()}
    select = (labelled["I"] >= 50) & (labelled["E"] >= 50)
    pooled, expected, paired = [], {}, []
    for label, other in [("I", "E"), ("E", "I")]:
        mask = by_label[label]
        ok = eligible[mask]
        k, m = sums[label][mask], sums[other][mask]
        prior = base[label][mask]
        np.testing.assert_array_equal(prior, ok & (k >= 2) & (m == 0))
        pairs, indices = np.unique(np.column_stack([k, m]), axis=0, return_inverse=True)
        for rate in RATES:
            # One evaluation per distinct count pair. Check it independently with the binomial tail.
            p = np.array([probability(int(a), int(b), rate) for a, b in pairs])
            check = binom.sf(1, pairs[:, 0], rate) * binom.pmf(0, pairs[:, 1], rate)
            np.testing.assert_allclose(p, check, rtol=2e-12, atol=1e-14)
            after = ok * p[indices]
            if rate == 1:
                np.testing.assert_array_equal(after, prior)
            values = np.bincount(people[mask], weights=after, minlength=len(group))
            expected[rate, label] = values
            kept = float(after[prior].sum())
            lost = float(prior.sum() - kept)
            gained = float(after[~prior].sum())
            pooled.append(dict(source=source, label=label, rate=rate, labelled=len(k),
                               eligible=int(ok.sum()), original=int(prior.sum()), kept=kept,
                               lost=lost, gained=gained, expected=after.sum(),
                               change=after.sum()-prior.sum(), change_pp=100*(after.sum()-prior.sum())/len(k)))

    def observed(r):
        i, e = (expected[r, c][select] for c in ("I", "E"))
        return np.column_stack([100*i/labelled["I"][select], 100*e/labelled["E"][select],
                                np.log2((i+.5)/(e+.5))])

    for rate in RATES:
        initial = observed(1.)
        final = observed(rate)
        for j, name in enumerate(("pass_I_pp", "pass_E_pp", "log2_IE")):
            x = final[:, j] - initial[:, j]
            paired.append(dict(source=source, rate=rate, outcome=name, people=len(x), before=initial[:, j].mean(),
                               after=final[:, j].mean(), mean=x.mean(), median=np.median(x),
                               positive=int((x > 1e-10).sum()), negative=int((x < -1e-10).sum()),
                               ties=int((np.abs(x) <= 1e-10).sum())))
    return pooled, paired


def run(sources, reader, out):
    import pandas as pd
    import numpy as np

    pooled, paired = [], []
    for source, data in sources:
        totals, directions = table_for(data, reader, source)
        pooled.extend(totals)
        paired.extend(directions)
    for name, rows in (("totals", pooled), ("people", paired)):
        table = pd.DataFrame(rows)
        if name == "totals":
            np.testing.assert_allclose(table.kept + table.lost, table.original)
            np.testing.assert_allclose(table.kept + table.gained, table.expected)
            np.testing.assert_allclose(table.gained - table.lost, table.change, atol=1e-8)
            print(table.loc[table.rate == .5].round(4).to_string(index=False), flush=True)
        if set(table.columns).intersection({"who", "region", "sample", "barcode", "genotype"}):
            raise ValueError("Only aggregate tables can be saved")
        out.mkdir(exist_ok=True, parents=True)
        body = table.to_csv(sep="\t", index=False, lineterminator="\n", float_format="%.13g").encode()
        dst = out / ("r90_marker_thin_" + name + ".tsv")
        if dst.exists():
            if dst.read_bytes() != body:
                raise ValueError("Use a fresh output directory")
        else:
            with dst.open("xb") as f:
                f.write(body)


if __name__ == "__main__":
    import argparse
    import sys

    home = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--uk", type=Path, required=True)
    parser.add_argument("--liu", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=home.parents[1] / "results/molecules")
    args = parser.parse_args()
    sys.path.insert(0, str(home.parent / "marker-selection"))
    import measures
    import read_inputs

    if any(p.resolve().is_relative_to(home.parents[1]) for p in (args.uk, args.liu)):
        raise ValueError("Keep the input data outside this project")
    inputs = ((s, f(path)) for s, f, path in (("UK", read_inputs.uk, args.uk),
                                             ("Chicago", read_inputs.chicago, args.liu)))
    run(inputs, measures, args.out)
