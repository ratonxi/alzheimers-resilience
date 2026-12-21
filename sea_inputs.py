"""Download pinned public SEA-AD inputs, after reviewing the provider terms."""

import argparse
import hashlib
import tempfile
import urllib.request
from pathlib import Path

from reproduce import check_files, load, require

DEFAULT = Path("data/sea")
FOUR = ("Pvalb", "Sst", "Lamp5", "Vip")


def manifest():
    for item in load("sea_tables"):
        key, url = item["key"], item["url"]
        require(key in {"pathology", "mri", "metadata", "memory"}, "Table name")
        require(url.startswith("https://cdn.prod.website-files.com/689cfbd308fa7373b604d290/")
                and url.endswith(".xlsx"), "Table URL")
        yield key + ".xlsx", url, item["sha256"], int(item["bytes"])
    for item in load("sea_sources"):
        key, url = item["tipo"], item["origen"]
        require(key in FOUR and url.startswith(
            "https://sea-ad-single-cell-profiling.s3.us-west-2.amazonaws.com/"
            f"Multiregion_2026/pseudobulk_objects/SEAAD_{key}_"
        ) and url.endswith(".2026-06-22.h5ad"), "Unexpected RNA object")
        yield key + ".h5ad", url, item["original_sha"], None


def verify(file, digest):
    h = hashlib.sha256()
    with file.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    require(h.hexdigest() == digest, f"Source changed or incomplete: {file.name}")


def prepare(cache, download=False, tables_only=False):
    check_files()
    paths = {}
    for filename, url, digest, size in manifest():
        if tables_only and not filename.endswith(".xlsx"):
            continue
        target = cache / filename
        if not target.is_file():
            require(download, f"Missing {filename}. See docs/SEATTLE.md.")
            target.parent.mkdir(parents=True, exist_ok=True)
            print("Reading", filename, flush=True)
            with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
                current = Path(tmp) / filename
                with urllib.request.urlopen(url, timeout=180) as response, current.open("xb") as f:
                    for part in iter(lambda: response.read(2**20), b""):
                        require(f.tell() + len(part) <= (size or 2**30), "Unexpected size")
                        f.write(part)
                verify(current, digest)
                require(not target.exists(), "Use a separate cache for concurrent runs")
                current.rename(target)
        else:
            verify(target, digest)
        if size:
            require(target.stat().st_size == size, filename)
        paths[filename] = target
    require(len(paths) == (4 if tables_only else 8), "Unexpected source list")
    return paths


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path, default=DEFAULT)
    cli.add_argument("--download", action="store_true", help="Fetch missing inputs after reading docs/SOURCES.md")
    cli.add_argument("--tables-only", action="store_true", help="Fetch and verify only the four workbooks")
    args = cli.parse_args()
    print("Verified", len(prepare(args.cache, args.download, args.tables_only)), "source files.")
