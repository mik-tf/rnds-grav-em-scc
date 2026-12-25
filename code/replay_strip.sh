#!/usr/bin/env bash
# Replays the strip certificate (Theorem A) on its four tiles. Usage: replay_strip.sh [O2|O0] [threads] [outdir]
set -u
cd "$(dirname "$0")"
OPT=${1:-O2}; TH=${2:-2}; OUT=${3:-out}; mkdir -p "$OUT"
FLAGS="-std=c99 -$OPT -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"
gcc $FLAGS -o "$OUT/cert_strip_$OPT" cert_gravem_strip.c || exit 1
export OUT OPT
run() { "$OUT/cert_strip_$OPT" "$1" "$2" "$3" "$4" 3 5 "$5" "$6" > "$OUT/strip.$OPT.$1.$3.$5.$6.txt"; }
export -f run
for a in "0.9499 0.95" "0.95 0.9501"; do for c in "1.999 2.0" "2.0 2.001"; do
  for p in 0 1 2 3 4 52 53; do for s in 1 -1; do echo "$a $c $p $s"; done; done; echo "$a $c 54 1"
done; done | xargs -P "$TH" -L 1 bash -c 'run "$@"' _
cat $(ls "$OUT"/strip.$OPT.*.txt | LC_ALL=C sort) > "$OUT/strip.$OPT.log"
rm -f "$OUT"/strip.$OPT.*.txt
P=$(grep -c '^RESULT.*PASS' "$OUT/strip.$OPT.log"); F=$(grep -c '^RESULT.*FAIL' "$OUT/strip.$OPT.log")
echo "strip $OPT: PASS=$P FAIL=$F (expected 60 and 0)"
[ "$P" = 60 ] && [ "$F" = 0 ]
