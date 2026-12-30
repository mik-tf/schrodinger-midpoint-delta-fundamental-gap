#!/usr/bin/env python3
"""Run all verification scripts for schrodinger-midpoint-delta-fundamental-gap."""
import subprocess
import sys
from pathlib import Path

CODE_DIR = Path(__file__).resolve().parent


def main():
    r = subprocess.run([sys.executable, "-B", str(CODE_DIR / "verify_delta_gap.py")])
    if r.returncode != 0:
        sys.exit(r.returncode)
    print("ALL PASS")


if __name__ == "__main__":
    main()
