#!/usr/bin/env bash
# Verify C99 certifier build flags (-ffp-contract=off -mno-fma), zero forbidden opcodes,
# and byte-identical -O0 == -O2 output against expected logs.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${1:-"$HERE/out_c99_guard"}
TH=${2:-4}
mkdir -p "$OUT"
trap 'rm -rf "$OUT"' EXIT

# Verify -O0 and -O2 object files have FMA=0 hwsqrt=0 x87=0 libm=0
"$HERE/audit_opcodes.sh" "$OUT"

# Verify -O0 and -O2 replays produce byte-identical output matching expected logs
for prog in strip mode; do
  for opt in O2 O0; do
    "$HERE/replay_${prog}.sh" "$opt" "$TH" "$OUT"
  done
  h_o2=$(sha256sum "$OUT/${prog}.O2.log" | awk '{print $1}')
  h_o0=$(sha256sum "$OUT/${prog}.O0.log" | awk '{print $1}')
  h_exp=$(sha256sum "$HERE/expected/${prog}.O2.log" | awk '{print $1}')
  if [ "$h_o2" != "$h_o0" ] || [ "$h_o2" != "$h_exp" ]; then
    echo "$prog: SHA-256 mismatch (-O0=$h_o0 -O2=$h_o2 expected=$h_exp)" >&2
    exit 1
  fi
  echo "$prog: -O0 == -O2 (sha256=$h_o2)"
done
echo "C99 GUARD PASS: FMA=0, -O0 == -O2"
