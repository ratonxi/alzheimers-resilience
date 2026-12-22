"""Read two pinned public files outside the checkout, without external libraries."""
from collections import defaultdict
import gzip
import hashlib
from pathlib import Path
import re
from time import sleep
from urllib.error import URLError
from urllib.request import urlopen


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
COUNTS = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE276nnn/GSE276986/suppl/"
          "GSE276986_featurecounts_recoveryRNA-Seq.txt.gz")
ATTRS = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeAttrsV44.txt.gz"
PINS = {
    COUNTS: (6311305, "6b432bf0b660839d4d13730032d27f3505097dd17ab67463b70562dd7dbfbec3"),
    ATTRS: (8128355, "c8edf7c89d4ef169748f88da7e852b4bdccbddd03351121d9d694551bc2eb376"),
}
METHODS = {"NGN":"iPSC", "NK":"direct"}
TIMES = {"U":"baseline", "0":"end", "24":"late"}
LABELS = [(m,t,r) for m in METHODS for t in ("0","24","U") for r in "ABC"]


def require(ok, label):
    if not ok:
        raise ValueError(label)


def get(root, url, download=False):
    file = (root / url.rsplit("/",1)[1]).resolve()
    require(not file.is_relative_to(PROJECT),"Store source files outside the repository")
    size, digest = PINS[url]
    if file.exists():
        require(file.stat().st_size == size, "Source file size")
        data = file.read_bytes()
    elif download:
        for wait in (0, 3, 10):
            if wait:
                sleep(wait)
            try:
                with urlopen(url, timeout=90) as f:
                    data = f.read(size+1)
                break
            except (URLError, TimeoutError) as exc:
                if wait == 10:
                    raise RuntimeError(f"Could not fetch {url}. Place the pinned file in --inputs.") from exc
    else:
        raise FileNotFoundError(f"Supply {file.name} in --inputs or request --download")
    require(len(data)==size and hashlib.sha256(data).hexdigest()==digest,file.name)
    if not file.exists():
        file.parent.mkdir(exist_ok=True,parents=True)
        with file.open("xb") as f:
            f.write(data)
    return file


def stable(key):
    return re.sub(r"\.\d+$","",key)


def symbols(path):
    ids, names = defaultdict(set),defaultdict(set)
    with gzip.open(path,"rt",encoding="utf-8") as f:
        for line in f:
            ident,name,_ = line.split("\t",2)
            ident = stable(ident)
            if re.fullmatch("ENSG[0-9]{11}",ident) and name:
                ids[ident].add(name)
                names[name].add(ident)
    out = {}
    for symbol,keys in names.items():
        if len(keys) == 1:
            key, = keys
            if len(ids[key]) == 1:
                out[symbol] = key
    return out


def datasets(folder, panel, download=False):
    mapping = symbols(get(folder,ATTRS,download))
    path = get(folder,COUNTS,download)
    wanted = {mapping[g] for g in panel if g in mapping}
    records = defaultdict(list)
    totals = [0]*len(LABELS)
    n = 0
    missing = []
    with gzip.open(path,"rt",encoding="utf-8") as f:
        require("featureCounts" in next(f),"Preamble")
        header = next(f).rstrip("\r\n").split("\t")
        require(header[:6] == ["Geneid","Chr","Start","End","Strand","Length"], "Gene fields")
        expected = ["_".join(v)+".markdup.sorted.bam" for v in LABELS]
        require(header[6:] == expected,"Library layout")
        for line in f:
            row = line.rstrip("\r\n").split("\t")
            require(len(row)==len(header),"Column count")
            if not any(row[6:]):
                missing.append(row[0])
                continue
            counts = list(map(int,row[6:]))
            require(min(counts) >= 0,"Negative count")
            key = stable(row[0])
            totals = [a+b for a,b in zip(counts,totals,strict=True)]
            if key in wanted:
                records[key].append(counts)
            n += 1
    # One row in this exact deposit has no values in any count column.
    # It is absent from both numerator and denominator, never imputed as zero.
    require(missing == ["ENSG00000145362.21"] and n == 61543, "Missing source rows")
    keep = {g:records[mapping[g]][0] for g in panel if g in mapping and len(records[mapping[g]])==1}
    reasons = {}
    for g in panel:
        if g not in mapping:
            reasons[g] = "no_unique_annotation"
        elif not records[mapping[g]]:
            reasons[g] = "not_in_source"
        elif g not in keep:
            reasons[g] = "repeated_source_id"
        else:
            reasons[g] = "measured"
    output = defaultdict(list)
    for k,(m,t,_) in enumerate(LABELS):
        output[METHODS[m],TIMES[t]].append((totals[k],{g:v[k] for g,v in keep.items()}))
    return n, reasons, output
