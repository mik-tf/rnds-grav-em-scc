#!/bin/sh
# Certified purely imaginary coupled quasinormal modes, l = 2, near (r_-, r_c)/r_+ = (0.3, 9.5).
# Usage: replay_mode.sh [O2|O0] [threads] [outdir]
OPT=${1:-O2}; TH=${2:-2}; OUT=${3:-./out}; HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT" || exit 2; BIN="$OUT/cert_mode.$OPT"; LOG="$OUT/mode.$OPT.log"; PARTS="$OUT/mode.$OPT.parts"; mkdir -p "$PARTS" || exit 2
gcc -std=c99 -$OPT -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin -o "$BIN" "$HERE/cert_gravem_mode.c" || exit 2
{
# sign +1 (charge parameter q_1): ten strips in r_- of the box [0.29975,0.30025] x [9.4975,9.5025], 5 x 50 tiles each
i=0
for p in "0.29975 0.2998" "0.2998 0.29985" "0.29985 0.2999" "0.2999 0.29995" "0.29995 0.3" "0.3 0.30005" "0.30005 0.3001" "0.3001 0.30015" "0.30015 0.3002" "0.3002 0.30025"; do
  echo "p$i $p 9.4975 9.5025 0.070 0.0785 1 5 50 40 2e-3 3 0.5"; i=$((i+1)); done
# sign -1 (charge parameter q_2): the smaller box [0.2999975,0.3000025] x [9.499975,9.500025], 20 x 20 tiles, two halves
echo "m0 0.2999975 0.3 9.499975 9.500025 0.070 0.0785 -1 10 20 8 5e-5 2.5 0.53125"
echo "m1 0.3 0.3000025 9.499975 9.500025 0.070 0.0785 -1 10 20 8 5e-5 2.5 0.53125"
} | xargs -P "$TH" -L 1 sh -c 'n=$3; b=$1; d=$2; shift 3; "$b" "$@" > "$d/$n.log"' sh "$BIN" "$PARTS"
cat "$PARTS"/p?.log "$PARTS"/m?.log > "$LOG"
echo "mode $OPT: PASS=$(grep -c 'RESULT.*PASS' "$LOG") FAIL=$(grep -c FAIL "$LOG") (expected 12 and 0)"
