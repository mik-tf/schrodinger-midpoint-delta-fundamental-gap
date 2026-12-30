#!/usr/bin/env bash
set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC="$DIR/cert_delta_gap.c"
OUT_DIR="$DIR/../results"
mkdir -p "$OUT_DIR"

BIN_O0="$DIR/cert_o0"
BIN_O2="$DIR/cert_o2"
BIN_UB="$DIR/cert_ubsan"
trap 'rm -f "$BIN_O0" "$BIN_O2" "$BIN_UB" "$DIR/out_o0.txt" "$DIR/out_o2.txt" "$DIR/out_ub.txt"' EXIT

CFLAGS="-std=c99 -Wall -Wextra -Werror -ffp-contract=off -mno-fma -fno-builtin"

gcc $CFLAGS -O0 "$SRC" -o "$BIN_O0"
gcc $CFLAGS -O2 "$SRC" -o "$BIN_O2"
gcc $CFLAGS -O1 -fsanitize=undefined,address "$SRC" -o "$BIN_UB"

# Verify FMA=0 on compiled -O2 binary via objdump
FMA_COUNT=$(objdump -d "$BIN_O2" | grep -Eic '\bv?fn?m(add|sub)' || true)
if [ "$FMA_COUNT" -ne 0 ]; then
  echo "FAIL: found $FMA_COUNT FMA instructions in $BIN_O2" >&2
  exit 1
fi

"$BIN_O0" > "$DIR/out_o0.txt"
"$BIN_O2" > "$DIR/out_o2.txt"
"$BIN_UB" > "$DIR/out_ub.txt"

H_O0=$(sha256sum "$DIR/out_o0.txt" | awk '{print $1}')
H_O2=$(sha256sum "$DIR/out_o2.txt" | awk '{print $1}')
H_UB=$(sha256sum "$DIR/out_ub.txt" | awk '{print $1}')

if [ "$H_O0" != "$H_O2" ] || [ "$H_O0" != "$H_UB" ]; then
  echo "FAIL: optimization or UBSan parity mismatch ($H_O0 vs $H_O2 vs $H_UB)" >&2
  exit 1
fi

# Paired sabotage controls: unsabotaged control passes; 3 mutants fail
if ! "$BIN_O2" --selftest >/dev/null; then
  echo "FAIL: unsabotaged control failed" >&2
  exit 1
fi
for m in 1 2 3; do
  if "$BIN_O2" --sabotage="$m" >/dev/null 2>&1; then
    echo "FAIL: sabotage mutant $m unexpectedly passed" >&2
    exit 1
  fi
done

{
  cat "$DIR/out_o2.txt"
  echo ""
  echo "Parity & Hygiene Receipt:"
  echo "Compiler: $(gcc --version | head -n 1)"
  echo "Flags: $CFLAGS"
  echo "FMA=0 (objdump FMA instruction count: $FMA_COUNT)"
  echo "-O0 == -O2 == UBSan+ASan byte-identical SHA-256: $H_O0"
  echo "Sabotage controls: unsabotaged control PASS (rc=0); mutants 1, 2, 3 FAIL (rc!=0)"
} | tee "$DIR/c99_cert_receipt.txt" > "$OUT_DIR/c99_cert.txt"
