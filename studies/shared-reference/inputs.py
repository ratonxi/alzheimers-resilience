"""Read the two mouse intensity sheets from the pinned public provider workbook."""

from pathlib import Path
import hashlib
import io
import re
import urllib.request
from xml.etree import ElementTree as ET
import zipfile


URL = "https://zenodo.org/records/17455622/files/Data%20File.xlsx?download=1"
DIGEST = "2088da0160c536dcce0a52493bc5890c89a66ba7baff7bc0b381477f472ec353"
SIZE = 3169735
HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
GROUPS = ("W", "D", "T", "A")
SEXES = ("female", "male")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def source(path, download=False):
    path = path.resolve()
    require(not path.is_relative_to(PROJECT), "Keep the provider workbook outside this repository")
    if path.exists():
        require(path.stat().st_size == SIZE, "Source file size")
        data = path.read_bytes()
    else:
        if not download:
            raise FileNotFoundError("Pass --download or supply the source workbook at --workbook")
        with urllib.request.urlopen(URL, timeout=120) as stream:
            data = stream.read(SIZE+1)
    require(len(data) == SIZE and hashlib.sha256(data).hexdigest() == DIGEST, "Workbook checksum changed")
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as dest:
            dest.write(data)
    return data


def worksheets(path, download=False):
    """The first two supplementary data tables have different identifier offsets."""
    with zipfile.ZipFile(io.BytesIO(source(path, download))) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).find("{*}sheets")
        require([v.get("name") for v in sheets[:3]] ==
                ["Data legends", "Supplementary Data 1", "Supplementary Data 2"], "Sheet order")
        shared = ["".join(t.itertext()) for t in ET.fromstring(book.read("xl/sharedStrings.xml"))]

        def cells(row):
            result = {}
            for cell in row:
                label = re.match("[A-Z]+", cell.get("r")).group()
                value = cell.findtext("{*}v")
                if value is not None:
                    require(label not in result, "Duplicate cell")
                    result[label] = shared[int(value)] if cell.get("t") == "s" else value
            return result

        def table(number):
            xml = book.read(f"xl/worksheets/sheet{number}.xml")
            return ET.fromstring(xml).find("{*}sheetData")

        legend = table(1)
        for j, sex in enumerate(SEXES):
            description = " ".join(cells(legend[j]).values())
            require(re.search(r"\b" + sex + r"\b", description, re.I) is not None, "Stratum")
            data = table(j+2)
            require(len(data) == (4484,4325)[j], "Table size")
            header = cells(data[0])
            group_names = ["WTVeh", "5xFADVeh", "WTP7C3A20", "5xFADP7C3A20"]
            positions = [chr(ord("E")+j+i) for i in range(20)]
            columns = [re.sub("[^a-zA-Z0-9]", "", header[p]) for p in positions]
            expected = ["Intensity" + g + str(k) for g in group_names for k in range(1,6)]
            require(columns == expected, "Replicate labels and order")
            gene = "CD"[j]
            require(header[gene].strip() == "Gene names", "Gene column")
            names, values = [], []
            for row in data[1:]:
                v = cells(row)
                names.append(v.get(gene, "").strip())
                values.append([float(v.get(k, "nan")) for k in positions])
            require(names.count("Nampt") == 1, "Nampt mapping")
            yield sex, names, values
