#!/bin/sh
# Counts forbidden instructions and libm references in the two certificate binaries (O2 and O0).
# Usage: audit_opcodes.sh [outdir]
OUT=${1:-./out}; HERE=$(cd "$(dirname "$0")" && pwd); mkdir -p "$OUT"; R=0
for p in strip mode; do for o in O2 O0; do
  gcc -std=c99 -$o -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin -c -o "$OUT/audit_$p.$o.o" "$HERE/cert_gravem_$p.c" || exit 2
  D="$OUT/audit_$p.$o.dis"; objdump -d --no-show-raw-insn "$OUT/audit_$p.$o.o" > "$D"
  F=$(grep -cE '\bvf(n)?m(add|sub)' "$D"); Q=$(grep -cE '\bv?sqrt[sp][sd]' "$D"); X=$(grep -cE '\s(f(ld|st|add|sub|mul|div|sqrt|ild|ist|xch|sin|cos|ptan|yl2x|2xm1)[a-z0-9]*)\b' "$D")
  M=$(nm -u "$OUT/audit_$p.$o.o" | grep -cE '\b(sqrt|exp|log|sin|cos|tan|atan|atan2|pow|fabs|floor|ceil|hypot|cbrt|fma|fesetround|nextafter)l?f?$')
  echo "$p $o: FMA=$F hwsqrt=$Q x87=$X libm=$M undefined: $(nm -u "$OUT/audit_$p.$o.o" | awk '{print $2}' | tr '\n' ' ')"
  [ "$F$Q$X$M" = 0000 ] || R=1
done; done; exit $R
