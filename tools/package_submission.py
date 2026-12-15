#!/usr/bin/env python3
"""Build a source-only Hexagon upload with deterministic ZIP entries."""
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parents[1]
FILES = ("main.tex", "figures/perfect-mirsky-geometry.pdf")


def main():
    destination = ROOT / "submission" / "hexagon-source.zip"
    destination.parent.mkdir(exist_ok=True)
    total = 0
    with zipfile.ZipFile(destination, "w", compression=zipfile.ZIP_DEFLATED,
                         compresslevel=9) as archive:
        for name in FILES:
            content = (ROOT / "manuscript" / name).read_bytes()
            info = zipfile.ZipInfo(name, date_time=(2026, 12, 15, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o100644 << 16
            archive.writestr(info, content)
            total += len(content)
    size = destination.stat().st_size
    assert size <= 100 * 1024**2
    assert total + size <= 250 * 1024**2
    print(f"{destination.relative_to(ROOT)}: {size} bytes, {total} expanded bytes")


if __name__ == "__main__":
    main()
