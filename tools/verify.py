#!/usr/bin/env python3
"""Run the manuscript's exact checkers from the public source snapshots."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CURRENT = ROOT / "proofs" / "winner-prices"
PREFIX = ROOT / "proofs" / "prefix-selection"
SMALL = ROOT / "proofs" / "small-orders"

if not __debug__:
    raise SystemExit("Run with assertions enabled, without -O or -OO.")


def manifest():
    return json.loads((ROOT / "PROVENANCE.json").read_text(encoding="utf-8"))


def inventory():
    count = size = 0
    for snapshot in manifest()["snapshots"]:
        for item in snapshot["files"]:
            content = (ROOT / item["path"]).read_bytes()
            assert len(content) == item["bytes"], item["path"]
            assert hashlib.sha256(content).hexdigest() == item["sha256"], item["path"]
            git_header = b"blob " + str(len(content)).encode() + b"\0"
            assert hashlib.sha1(git_header + content).hexdigest() == item["git_blob"], item["path"]
            count += 1
            size += len(content)
    print(f"PASS source inventory: {count} files, {size} bytes")


def run_script(folder, script, arguments=()):
    subprocess.run(
        [sys.executable, "-X", "utf8", "-I", "-S", "-B",
         str(folder / script), *map(str, arguments)],
        cwd=folder, check=True,
    )


def source_index():
    """Supply frozen receipt files to the original source index."""
    sys.path.insert(0, str(CURRENT))
    import composition

    records = {
        (snapshot["revision"], item["source_path"]): item
        for snapshot in manifest()["snapshots"]
        for item in snapshot["files"]
    }

    def local_files(pin, directory, names):
        result = {}
        for name in names:
            item = records[(pin, directory + name)]
            content = (ROOT / item["path"]).read_bytes()
            assert hashlib.sha256(content).hexdigest() == item["sha256"]
            result[name] = content
        return result

    # Only the source lookup changes. The original index and assertions execute.
    composition.files = local_files
    sys.argv = [str(CURRENT / "paper.py"), "--index"]
    runpy.run_path(str(CURRENT / "paper.py"), run_name="__main__")


def module(name, filename):
    spec = importlib.util.spec_from_file_location(name, filename)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def legacy_cuts(shard):
    """Run the original finite kernel on the bridge's residual groups."""
    result = subprocess.run(
        [sys.executable, "-I", "-S", "-B", str(CURRENT / "bridge.py"),
         "--emit", "residual"], capture_output=True, check=True,
    )
    assert hashlib.sha256(result.stdout).hexdigest() == (
        "3dfd4194c5b9be21423cfde38449a1b3e3fb62301246a0cc250fcfbd96d4db9f"
    )
    needed = {tuple(map(int, line.split())) for line in result.stdout.splitlines()}
    assert len(needed) == 781
    finite = module("mirsky_finite", PREFIX / "replay1376.py")
    rows = [row for row in finite.roster(40) if row[:3] in needed]
    assert len(rows) == len(needed)
    if shard:
        index, count = shard
        assert count > 0 and 0 <= index < count
        rows = rows[index::count]
    assert rows, "The selected shard is empty."
    run_script(PREFIX, "guard1376.py")
    with tempfile.TemporaryDirectory(prefix="mirsky-finite-") as work:
        executable = finite.build(work)
        unresolved, visits, fine = finite.check(executable, rows)
        assert not unresolved, unresolved
    print(f"PASS selected legacy cuts: {len(rows)} groups, {visits} visits, {fine} refinements")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=(
        "inventory", "geometry", "index", "fourier", "upper", "bridge",
        "selection", "chord", "legacy-cuts",
    ))
    parser.add_argument("--one", nargs=3, type=int, metavar=("N", "D", "E"))
    parser.add_argument("--shard", nargs=2, type=int, metavar=("INDEX", "COUNT"))
    args = parser.parse_args()
    if args.one and args.task not in ("selection", "chord"):
        parser.error("--one belongs to selection or chord.")
    if args.shard and args.task != "legacy-cuts":
        parser.error("--shard belongs to legacy-cuts.")
    if args.task == "inventory":
        inventory()
    elif args.task == "index":
        source_index()
    elif args.task == "legacy-cuts":
        legacy_cuts(args.shard)
    else:
        folder, script, flags = {
            "geometry": (CURRENT, "farey.py", []),
            "fourier": (CURRENT, "paper.py", []),
            "upper": (CURRENT, "clock.py", []),
            "bridge": (CURRENT, "bridge.py", ["--emit", "residual"]),
            "selection": (PREFIX, "select1486-replay.py", []),
            "chord": (PREFIX, "one1459-replay.py", []),
        }[args.task]
        if args.one:
            flags += ["--one", *args.one]
        run_script(folder, script, flags)


if __name__ == "__main__":
    main()
