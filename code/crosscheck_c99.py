#!/usr/bin/env python3
"""Sandbox-compatible C99 crosscheck certificate runner for cert_delta_gap.c."""
import hashlib
import os
import re
import subprocess
import sys
from pathlib import Path

CFLAGS = [
    "-std=c99",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-ffp-contract=off",
    "-mno-fma",
    "-fno-builtin",
]
FMA_RE = re.compile(r"\bv?fn?m(?:add|sub)", re.IGNORECASE)


def main() -> int:
    code_dir = Path(__file__).resolve().parent
    src = code_dir / "cert_delta_gap.c"
    build_dir = Path.home() / f"_c99_crosscheck_{os.getpid()}"
    build_dir.mkdir(mode=0o700, parents=False, exist_ok=False)
    bins = {
        "O0": build_dir / "cert_o0",
        "O2": build_dir / "cert_o2",
        "UB": build_dir / "cert_ubsan",
    }
    try:
        subprocess.run(["gcc", *CFLAGS, "-O0", str(src), "-o", str(bins["O0"])], check=True)
        subprocess.run(["gcc", *CFLAGS, "-O2", str(src), "-o", str(bins["O2"])], check=True)
        subprocess.run(
            ["gcc", *CFLAGS, "-O1", "-fsanitize=undefined", "-fno-sanitize-recover=all", str(src), "-o", str(bins["UB"])],
            check=True,
        )

        dis = subprocess.run(["objdump", "-d", str(bins["O2"])], check=True, capture_output=True, text=True)
        fma_count = sum(1 for ln in dis.stdout.splitlines() if FMA_RE.search(ln))
        if fma_count != 0:
            raise RuntimeError(f"found {fma_count} FMA instructions in {bins['O2']}")

        outs = {}
        hashes = {}
        for tag, path in bins.items():
            res = subprocess.run([str(path)], check=True, capture_output=True, text=True)
            outs[tag] = res.stdout
            hashes[tag] = hashlib.sha256(res.stdout.encode("utf-8")).hexdigest()

        if len(set(hashes.values())) != 1:
            raise RuntimeError(f"optimization/UBSan parity mismatch: {hashes}")

        selftest = subprocess.run([str(bins["O2"]), "--selftest"], capture_output=True, text=True)
        if selftest.returncode != 0:
            raise RuntimeError("unsabotaged control --selftest failed")

        for m in (1, 2, 3):
            mut = subprocess.run([str(bins["O2"]), f"--sabotage={m}"], capture_output=True, text=True)
            if mut.returncode == 0:
                raise RuntimeError(f"sabotage mutant {m} unexpectedly passed")

        sys.stdout.write(outs["O2"])
        print()
        print("Crosscheck Receipt:")
        print(f"FMA=0 (objdump FMA instruction count: {fma_count})")
        print(f"-O0 == -O2 == UBSan byte-identical SHA-256: {hashes['O0']}")
        print("Sabotage controls: unsabotaged control PASS (rc=0); mutants 1, 2, 3 FAIL (rc!=0)")
        return 0
    finally:
        for path in bins.values():
            if path.exists():
                path.unlink()
        if build_dir.exists():
            build_dir.rmdir()


if __name__ == "__main__":
    raise SystemExit(main())
