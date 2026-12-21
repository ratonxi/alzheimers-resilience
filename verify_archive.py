"""Verify the frozen research collection with no network or archive code execution."""
from collections import Counter
import csv
import hashlib
from pathlib import Path, PurePosixPath
import re
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parent
KINDS = {"notes": ".md", "code": ".py", "tables": ".tsv"}
COLUMNS = ["topic", "kind", "bytes", "sha256", "file"]
INDEX_SHA256 = "dda58bf81c18fbc742fe154f04f9cb852f861d974dcc0e9fc8c4af8a248f1972"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(content):
    return hashlib.sha256(content).hexdigest()


def safe_path(root, filename, kind):
    path = PurePosixPath(filename)
    check(kind in KINDS and len(path.parts) >= 3, f"Unexpected category {kind}")
    check(path.as_posix() == filename and path.parts[0] == kind
          and path.suffix == KINDS[kind], f"Unexpected path {filename}")
    for part in path.parts:
        check(re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.-]*", part), f"Invalid name {part}")
    target = root.joinpath(*path.parts)
    check(not target.is_symlink() and target.resolve().is_relative_to(root.resolve()),
          f"Invalid path {filename}")
    return target


def check_links(root, path):
    count = 0
    for target in re.findall(r"\]\(([^)\n]+)\)", path.read_text(encoding="utf-8")):
        if target.startswith(("https://", "http://", "#")):
            continue
        name = unquote(target.split("#", 1)[0])
        check(":" not in name and "\\" not in name and not name.startswith("/"),
              f"Invalid relative link in {path.name}")
        dest = (path.parent / name).resolve()
        check(dest.is_relative_to(root) and dest.is_file(), f"{path.name} -> {name}")
        count += 1
    return count


def verify(project=ROOT):
    project = project.resolve()
    folder = project / "archive"
    index = folder / "INDEX.tsv"
    check(not index.is_symlink() and digest(index.read_bytes()) == INDEX_SHA256,
          "The archive index differs from the published snapshot")
    seen, groups, counts = set(), set(), Counter()
    nbytes = 0
    with index.open(encoding="utf-8", newline="") as stream:
        table = csv.DictReader(stream, delimiter="\t")
        check(table.fieldnames == COLUMNS, "Unknown inventory schema")
        for record in table:
            name, kind = record["file"], record["kind"]
            check(name.casefold() not in seen, f"Duplicate file {name}")
            check(re.fullmatch(r"[a-zA-Z0-9]+", record["topic"]), "Invalid topic")
            seen.add(name.casefold())
            groups.add(record["topic"])
            blob = safe_path(folder, name, kind).read_bytes()
            check(str(len(blob)) == record["bytes"] and digest(blob) == record["sha256"],
                  f"File has changed: {name}")
            counts[kind] += 1
            nbytes += len(blob)
    check(set(counts) == set(KINDS), "Incomplete snapshot")
    expected = seen | {"index.tsv", "readme.md"}
    expected.update("topics/" + g.casefold() + ".md" for g in groups)
    actual = [p for p in folder.rglob("*") if p.is_file() and "__pycache__" not in p.parts]
    present = {p.relative_to(folder).as_posix().casefold() for p in actual}
    check(expected == present and len(actual) == len(expected), "Unexpected or missing material")
    links = sum(check_links(project, f) for f in actual if f.suffix == ".md")
    return dict(counts), nbytes, len(groups), links


if __name__ == "__main__":
    totals, size, topics, local_links = verify()
    print("Verified", totals, f"({size:,} bytes) across {topics} topics")
    print(f"Checked {local_links:,} local links. Historical scripts were not executed.")
