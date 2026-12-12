"""Validate the distributed files and run finite checks from this directory."""

import argparse
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / "SHA256SUMS"
CHECKS = (
    "verify_levels.py",
    "verify_routing.mjs",
    "verify_geometry.py",
    "verify_compiler.py",
    "verify_computation.py",
    "verify_nine.py",
    "verify_nine_descent.py",
    "verify_arithmetic.py",
)


def verify_integrity():
    expected = {
        "Manuscript.md",
        "Manuscript.pdf",
        "README.md",
        "check_manuscript.py",
        "plot_figures.py",
        ".gitattributes",
        ".gitignore",
        ".github/workflows/checks.yml",
        "requirements.txt",
        "run_checks.py",
    }
    expected.update(f"verification/{name}" for name in CHECKS)
    expected.update(f"figures/figure{i}.svg" for i in range(1, 5))
    seen = set()
    for line in MANIFEST.read_text(encoding="utf-8").splitlines():
        digest, _, path = line.partition("  ")
        if path not in expected or path in seen:
            raise SystemExit(f"Unexpected manifest entry: {path!r}")
        seen.add(path)
        source = ROOT / path
        if not source.is_file() or hashlib.sha256(source.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Missing file or SHA-256 mismatch: {path}")
    if seen != expected:
        raise SystemExit(f"Incomplete manifest: {sorted(expected - seen)}")
    print(f"SHA-256 verified for all {len(seen)} listed files.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--integrity-only", action="store_true", help="verify file hashes and exit")
    mode.add_argument("--quick", action="store_true", help="verify hashes and run the levels and routing checks")
    args = parser.parse_args()
    verify_integrity()
    if args.integrity_only:
        return
    if sys.version_info < (3, 10) or not __debug__:
        raise SystemExit("Use Python 3.10 or newer with assertions enabled.")
    node = shutil.which("node")
    if not node:
        raise SystemExit("Add Node.js to PATH to run the routing checks.")
    if not args.quick:
        try:
            import numpy
        except ImportError as error:
            raise SystemExit("Install NumPy with python -m pip install -r requirements.txt") from error
        print(f"NumPy {numpy.__version__}")
    selected = CHECKS[:2] if args.quick else CHECKS
    for i, name in enumerate(selected, 1):
        print(f"\n[{i}/{len(selected)}] {name}", flush=True)
        command = [node] if name.endswith(".mjs") else [sys.executable, "-B"]
        result = subprocess.run([*command, str(ROOT / "verification" / name)], cwd=ROOT)
        if result.returncode:
            raise SystemExit(f"{name} failed with status {result.returncode}")
    print(f"\nAll {len(selected)} verification scripts passed.")


if __name__ == "__main__":
    main()
