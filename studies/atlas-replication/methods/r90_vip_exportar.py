"""Make one aggregate association table for each atlas, stage and class."""

import csv
from collections import defaultdict
from pathlib import Path
import re
import sys

FIELDS = ["gen", "b", "err", "li", "ls", "p", "bh", "bh_union", "min_sin_una", "max_sin_una"]
HEADER = ["gene", "estimate", "se", "low", "high", "p", "q_local", "q_screen", "loo_low", "loo_high"]
ATLAS = {"sea": "seattle", "rna": "chicago"}
STAGES = {"temprana": "early", "avanzada": "late"}


def export(source, folder):
    tables = defaultdict(list)
    with source.open(encoding="utf-8-sig") as file:
        for record in csv.DictReader(file, delimiter="\t"):
            label = record["tipo"].lower()
            if label not in ("pvalb", "sst", "lamp5", "vip", "exc", "inh"):
                raise ValueError(label)
            filename = "_".join([ATLAS[record["lado"]], label, STAGES[record["fase"]]])
            row = [record[k] for k in FIELDS]
            if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._-]{0,59}(?: ENSG[0-9]{11})?", row[0]):
                raise ValueError("Check symbol encoding before publishing")
            for number in row[1:]:
                if not -1e12 < float(number) < 1e12:
                    raise ValueError("Nonfinite statistic")
            tables[filename].append(row)
    if len(tables) != 20 or sum(map(len, tables.values())) != 421036:
        raise ValueError("Incomplete association screen")
    for key, rows in sorted(tables.items()):
        if len(set(r[0] for r in rows)) != len(rows):
            raise ValueError("Expected one row per symbol")
        path = folder / ("r90_screen_" + key + ".tsv")
        text = "\t".join(HEADER) + "\n"
        text += "".join("\t".join(row) + "\n" for row in sorted(rows))
        if path.exists() and path.read_bytes() != text.encode():
            raise ValueError("Existing screen differs")
        if not path.exists():
            path.write_bytes(text.encode())
        print(path.name, len(rows), path.stat().st_size, flush=True)


if __name__ == "__main__":
    export(Path(sys.argv[1]), Path(sys.argv[2]))
