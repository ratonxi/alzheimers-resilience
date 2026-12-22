"""Recheck aggregate RNA counts, the frozen score and composition weights from GEO HDF5 files."""
import argparse
from collections import Counter
import gzip
import hashlib
from pathlib import Path
import re
import tarfile
import tempfile
import urllib.request

import h5py
import numpy as np
from scipy import sparse

import audit

PROJECT = audit.HERE.parents[1]
GABA = ("GAD1", "GAD2", "SLC32A1")
GLUT = ("SLC17A6", "SLC17A7")


def digest(f):
    check = hashlib.sha256()
    with f.open("rb") as src:
        for chunk in iter(lambda: src.read(4 << 20), b""):
            check.update(chunk)
    return check.hexdigest()


def extract(archive, target, info):
    """Use one expected regular member. Never extract paths from a tar header."""
    audit.require(archive.stat().st_size == int(info["bytes"]) and digest(archive) == info["tar_sha256"],
                  "GEO archive does not match the recorded version")
    found = False
    with gzip.open(archive, "rb") as gz:
        with tarfile.open(fileobj=gz, mode="r|", bufsize=2 << 20) as tar:
            for src in tar:
                if Path(src.name).name != "filtered_feature_bc_matrix.h5":
                    continue
                audit.require(src.isfile() and not found and 0 < src.size < 2**31, "Unexpected HDF5 member")
                with tar.extractfile(src) as stream, target.open("xb") as out:
                    for part in iter(lambda: stream.read(4 << 20), b""):
                        out.write(part)
                audit.require(target.stat().st_size == src.size, "Truncated member")
                found = True
        while gz.read(4 << 20):
            pass
    audit.require(found and digest(target) == info["h5_sha256"], "Matrix digest mismatch")


def obtain(cache, info, download):
    key = info["h5_sha256"]
    path = cache / (key + ".h5")
    if not path.exists():
        archive = cache / info["url"].rsplit("/", 1)[-1]
        audit.require(download or archive.is_file(), f"Missing {archive.name} or {path.name}")
        cache.mkdir(exist_ok=True, parents=True)
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            stage = Path(tmp) / "matrix.h5"
            if not archive.is_file():
                archive = Path(tmp) / "source.tar.gz"
                size = int(info["bytes"])
                print("Downloading", info["pool"], info["hour"], size, flush=True)
                with urllib.request.urlopen(info["url"], timeout=180) as src, archive.open("xb") as out:
                    for part in iter(lambda: src.read(4 << 20), b""):
                        out.write(part)
                        audit.require(out.tell() <= size, "Resource changed")
            extract(archive, stage, info)
            audit.require(not path.exists(), "Destination changed")
            stage.rename(path)
    audit.require(digest(path) == key, "HDF5 checksum")
    return path


def parse(path, *, wide=False):
    def strip(value):
        return re.sub(r"^(?:GRCh38|hg38|Homo_sapiens)[_-]+", "", value)

    with h5py.File(path) as src:
        m = src["matrix"]
        f = m["features"]
        kinds = f["feature_type"].asstr()[:]
        ids = f["id"].asstr()[:]
        symbols = f["name"].asstr()[:]
        genomes = f["genome"].asstr()[:]
        mat = sparse.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:]))
        audit.require(mat.shape == (len(kinds), len(m["barcodes"])), "Shape")
        audit.require(mat.has_canonical_format and mat.data.min() > 0 and mat.dtype.kind in "iu", "Counts")
    human = [i for i in np.flatnonzero(kinds == "Gene Expression") if re.fullmatch(r"ENSG[0-9]+(?:\.[0-9]+)?", strip(ids[i]))]
    audit.require(len(human) == len({strip(ids[i]) for i in human}) == 36601, "Human gene coverage")
    names = [strip(symbols[i]) for i in human]
    peaks = [i for i in np.flatnonzero(kinds == "Peaks") if "GRCh38" in genomes[i] or "hg38" in genomes[i]]
    if not peaks and len(set(genomes)) == 1:
        peaks = np.flatnonzero(kinds == "Peaks").tolist()
    audit.require(len(peaks) > 1000, "Peak coverage")
    x = mat[human, :].tocsc()
    depth = np.asarray(x.sum(axis=0, dtype=np.int64)).ravel()
    features = np.diff(x.indptr)
    n_peaks = np.diff(mat[peaks, :].tocsc().indptr)
    frequency = Counter(names)
    lookup = {name: i for i, name in enumerate(names) if frequency[name] == 1}

    def gene(symbol):
        return x[lookup[symbol], :].toarray().ravel().astype(float)

    v, s = gene("VGF"), gene("SCG2")
    a, b = sum(map(gene, GABA)), sum(map(gene, GLUT))
    passed = (depth >= 1000) & (features >= 500)
    labels = {"GABA": passed & (a >= 2) & (b == 0), "Glut": passed & (b >= 2) & (a == 0), "All": passed}
    if wide:
        nefm = gene("NEFM") > 0
        masks = {"gaba": labels["GABA"], "glut": labels["Glut"],
                 "nefm_detected": labels["Glut"] & nefm, "nefm_undetected": labels["Glut"] & ~nefm}
        return names, {k: (int(m.sum()), np.asarray(x[:, m].sum(axis=1, dtype=np.int64)).ravel())
                       for k, m in masks.items()}
    ref = audit.read("signature", PROJECT / "evidence")
    arms = [[lookup[r["gen"]] for r in ref if r["gen"] in lookup and int(r["sentido"]) == side] for side in (1, -1)]
    audit.require([len(i) for i in arms] == [99, 98], "Signature coverage")
    output = {}
    aux = np.column_stack((depth - v - s, n_peaks, a + b, gene("NEFM") > 0, v, s))
    for label, select in labels.items():
        total = np.asarray(x[:, select].sum(axis=1, dtype=np.int64)).ravel()
        z = np.log2(0.5 + 1.e6 * total / total.sum())
        up, down = [float(z[i].mean()) for i in arms]
        agg = dict(nuclei=int(select.sum()), umi=int(total.sum()), VGF=int(v[select].sum()), SCG2=int(s[select].sum()),
                   detected_VGF=(v[select] > 0).mean(), detected_SCG2=(s[select] > 0).mean(), up=up, down=down, score=up-down)
        output[label] = agg, aux[select]
    return output


def check_weights(blocks, rows):
    """Match the three time points to the smallest mass in each common stratum."""
    totals = np.array([len(x) for x in blocks])
    joined = np.vstack(blocks)

    def category(i, n):
        q = np.quantile(joined[:, i], np.arange(1, n) / n)
        return (joined[:, i, None] >= q).sum(axis=1)

    bins = 3 * category(0, 4) + category(1, 3)
    detailed = (3 * bins + category(2, 3)) * 2 + joined[:, 3].astype(int)
    for scheme, vector in zip(audit.SCHEMES, [None, bins, detailed], strict=True):
        if vector is None:
            weights = [np.ones(size) for size in totals]
        else:
            codes = np.split(vector, totals.cumsum()[:-1])
            numbers = [Counter(a) for a in codes]
            shared = numbers[0] & numbers[1] & numbers[2]
            weights = [np.asarray([shared[i] / counts[i] for i in labels])
                       for labels, counts in zip(codes, numbers, strict=True)]
        for block, w, ref in zip(blocks, weights, rows, strict=True):
            r = ref[scheme]
            audit.close(w.sum(), r["mass"], "Mass")
            audit.close(np.count_nonzero(w), r["nonzero"], "Positive weight")
            if w.sum() < 49.999999:
                audit.require(r["ratio"] == "NA", "Insufficient mass")
                continue
            v, s = block[:, -2:].T
            ratio = np.log2(np.dot(w, v) / np.dot(w, s))
            detect = np.log2(np.dot(w, v > 0) / np.dot(w, s > 0))
            audit.close(ratio, r["ratio"], "Weighted ratio")
            audit.close(detect, r["detection"], "Weighted detection")
            audit.close(ratio - detect, r["amount"], "Weighted amount")
            audit.close(np.dot(w, (v > 0) & (s > 0)) / w.sum(), r["both"], "Joint detection")


def run(cache, pool, download=False):
    audit.verify_files()
    lookup, raw, balanced = audit.collect()
    selected = list(lookup) if pool == "all" else [pool]
    audit.require(not cache.resolve().is_relative_to(PROJECT), "Keep downloaded matrices outside the repository")
    audit.require(all(p in lookup for p in selected), "Unknown pool")
    sources = audit.read("sources")
    for p in selected:
        jobs = sorted([s for s in sources if s["pool"] == p], key=lambda s: int(s["hour"]))
        data = [parse(obtain(cache, s, download)) for s in jobs]
        for label in audit.POPULATIONS:
            blocks, references = [], []
            for t, z in zip((0, 1, 6), data, strict=True):
                key = (p, label, t)
                aggregate, variables = z[label]
                for field, value in aggregate.items():
                    audit.close(value, raw[key][field], field)
                blocks.append(variables)
                references.append({scheme: balanced[(*key, scheme)] for scheme in audit.SCHEMES})
            check_weights(blocks, references)
        print(f"Verified {p} with three matrices, three populations and three weighting schemes", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True, help="Local input directory outside the checkout")
    parser.add_argument("--pool", required=True, help="P01 through P20 or all")
    parser.add_argument("--download", action="store_true", help="Download missing archives. All pools require 273 GB of transfers.")
    args = parser.parse_args()
    run(args.cache, args.pool, args.download)
