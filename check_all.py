"""Run public checks sequentially with Python 3.11+ and the standard library."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parent

# Keep these explicit. The research archive contains historical programs that
# can write outputs or fetch large inputs. None are executed by this runner.
COMMANDS = {
    "core": ("reproduce.py",),
    "archive": ("verify_archive.py",),
    "tests": ("-m", "unittest", "discover", "-s", "tests", "-q"),
    "cultures": ("studies/culture-response/audit.py",),
    "regulators": ("studies/regulator-response/audit.py",),
    "stress": ("studies/stress-recovery/audit.py",),
    "selection": ("studies/marker-selection/audit.py",),
    "detection": ("studies/molecule-retention/audit.py",),
    "chromatin": ("studies/atp8b1/audit.py",),
    "mouse": ("studies/shared-reference/audit.py",),
    "agreement": ("studies/mouse-agreement/audit.py",),
    "retention": ("studies/memory-tradeoff/verify.py",),
    "controls": ("studies/simulation-controls/verify.py",),
    "branches": ("studies/branch-effects/verify.py",),
    "arrays": ("studies/synthetic-memory/r8_gpu_verificar.py",),
    "atlas": ("studies/atlas-replication/lookup.py", "--audit"),
    "stimulation": ("studies/activity-screen/screen.py", "--audit"),
}
MANIFESTS = (
    "activity-screen", "atlas-replication", "atp8b1", "culture-response",
    "branch-effects", "marker-selection", "memory-tradeoff", "molecule-retention", "regulator-response",
    "mouse-agreement", "shared-reference", "simulation-controls", "stress-recovery", "uk-temporal",
)
NAMES = ("files", *COMMANDS)


def check_manifest(directory):
    """Check listed files and reject missing, duplicate or unlisted aggregate tables."""
    directory = directory.resolve()
    seen = set()
    for line in (directory / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        p = (directory / name).resolve()
        if (not re.fullmatch("[a-f0-9]{64}", digest) or not p.is_relative_to(directory)
                or p.relative_to(directory).as_posix() != name or name in seen):
            raise ValueError(f"Invalid manifest entry in {directory.name}")
        with p.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != digest:
                raise ValueError(f"Content mismatch in {directory.name}/{name}")
        seen.add(name)
    tables = {p.relative_to(directory).as_posix() for p in (directory / "aggregates").rglob("*.tsv")}
    if not tables or not tables <= seen:
        raise ValueError(f"Missing or unlisted aggregate table in {directory.name}")
    return len(seen), len(tables)


def run(name):
    if name == "files":
        try:
            checked = [check_manifest(ROOT / "studies" / d) for d in MANIFESTS]
        except (ValueError, OSError) as exc:
            return False, str(exc)
        files, tables = [sum(v) for v in zip(*checked)]
        return True, f"{len(checked)} manifests, {files} entries including {tables} tables"
    cmd = [sys.executable, "-B", "-E", "-S", "-X", "utf8", *COMMANDS[name]]
    proc = subprocess.run(cmd, cwd=ROOT, stdin=subprocess.DEVNULL, capture_output=True,
                          text=True, encoding="utf-8", errors="replace")
    return proc.returncode == 0, (proc.stdout + proc.stderr).strip()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true", help="List checks without executing them")
    parser.add_argument("--only", choices=NAMES, nargs="+", help="Run selected checks")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verbose", "-v", action="store_true", help="Show output from successful checks")
    mode.add_argument("--json", action="store_true", help="Print names and pass/fail only")
    args = parser.parse_args(argv)
    chosen = tuple(dict.fromkeys(args.only or NAMES))
    if args.list:
        for name in chosen:
            cmd = "Verify study SHA-256 manifests" if name == "files" else "python " + " ".join(COMMANDS[name])
            print(f"{name:14s} {cmd}")
        return 0
    if sys.version_info < (3, 11):
        parser.error("Use Python 3.11 or newer for this suite. For Python 3.10 run python reproduce.py.")
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(errors="backslashreplace")
    passed = {}
    for i, name in enumerate(chosen, start=1):
        if not args.json:
            print(f"[{i:2d}/{len(chosen)}] {name:14s}", end=" ", flush=True)
        passed[name], output = run(name)
        if not args.json:
            print("ok" if passed[name] else "FAILED", flush=True)
            if args.verbose or not passed[name]:
                print(output, flush=True)
    if args.json:
        print(json.dumps(passed))
    else:
        print(f"{sum(passed.values())}/{len(chosen)} checks passed. No source models refitted.")
    return 0 if all(passed.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
