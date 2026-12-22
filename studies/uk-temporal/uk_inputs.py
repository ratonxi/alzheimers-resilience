"""Download two public GEO files and verify their identity. Raw Synapse data are never used."""
import argparse
import gzip
import hashlib
from pathlib import Path
import http.client
import time
import urllib.request

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297004/suppl/"
INPUTS = {
    "metadata": (3478863, 42551065, "00e8f60928b3ec2ee53f1b94fefaad4f6d96cbfee97e47ad13e33f6f56777de7"),
    "counts": (743187032, 3666735249, "b9adbb9507c15bfb349c043e484f2a41450c96c52bafe446328453c902093d03"),
}


def verify(file, size, digest):
    if file.stat().st_size != size:
        raise ValueError(f"Incorrect size for {file.name}")
    with file.open("rb") as stream:
        actual = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != actual:
        raise ValueError(f"Incorrect digest for {file.name}")


def get_file(root, label, download=False):
    packed, size, digest = INPUTS[label]
    dest = root / f"GSE297004_{label}_all_neurons.rds"
    if not dest.exists() and download:
        root.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_suffix(".rds.part")
        wire = packed
        url = BASE + dest.name
        if tmp.exists() and tmp.stat().st_size >= 2:
            with tmp.open("rb") as stream:
                if stream.read(2) != b"\x1f\x8b":
                    wire = size
        while not tmp.exists() or tmp.stat().st_size < wire:
            lo = tmp.stat().st_size if tmp.exists() else 0
            hi = min(wire - 1, lo + (128 << 20) - 1)
            for attempt in range(5):
                try:
                    req = urllib.request.Request(url, headers={"Range": f"bytes={lo}-{hi}",
                                                               "Accept-Encoding": "identity"})
                    with urllib.request.urlopen(req, timeout=100) as response:
                        if not response.url.startswith("https://"):
                            raise ValueError("An insecure redirect was refused")
                        if response.status == 206:
                            if not lo:
                                wire = int(response.headers["Content-Range"].split("/")[-1])
                                if wire not in {packed, size}:
                                    raise ValueError("Unknown version at provider")
                            hi = min(hi, wire - 1)
                            if response.headers["Content-Range"] != f"bytes {lo}-{hi}/{wire}":
                                raise ValueError("The server returned a different byte range")
                        elif response.status == 200 and lo == 0:
                            wire = int(response.headers["Content-Length"])
                            if wire not in {packed, size}:
                                raise ValueError("Unexpected content length")
                            hi = wire - 1
                        else:
                            raise ValueError("Unable to resume the public download")
                        with tmp.open("ab") as stream:
                            if stream.tell() != lo:
                                raise RuntimeError("The temporary file changed")
                            try:
                                while stream.tell() <= hi:
                                    chunk = response.read(min(4 << 20, hi - stream.tell() + 1))
                                    if not chunk:
                                        raise OSError("Truncated response")
                                    stream.write(chunk)
                                if response.read(1):
                                    raise OSError("Oversized response")
                            except BaseException:
                                stream.truncate(lo)
                                raise
                    break
                except (OSError, http.client.HTTPException):
                    if attempt == 4:
                        raise
                    time.sleep(3 * (attempt + 1))
            print(label, hi + 1, wire, flush=True)
        cooked = tmp
        if wire == packed:
            cooked = dest.with_suffix(".unpacked.part")
            with gzip.open(tmp, "rb") as incoming, cooked.open("wb") as stream:
                for block in iter(lambda: incoming.read(4 << 20), b""):
                    if stream.tell() + len(block) > size:
                        raise ValueError("Unexpected decompressed size")
                    stream.write(block)
        verify(cooked, size, digest)
        if dest.exists():
            raise FileExistsError(dest)
        cooked.rename(dest)
        if cooked != tmp:
            tmp.unlink()
    verify(dest, size, digest)
    return dest


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cache", type=Path, default=Path("data/uk"))
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()
    for part in INPUTS:
        file = get_file(args.cache, part, args.download)
        print(file.name, "SHA-256 verified", flush=True)
