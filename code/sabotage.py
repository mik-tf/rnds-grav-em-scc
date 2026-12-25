#!/usr/bin/env python3
"""Paired sabotage controls for cert_gravem_mode.c and cert_gravem_strip.c.

Each fault is an exact text patch of the certificate source (every pattern must
occur exactly once). The patched and the unpatched program run on the same
command line. A row counts only if
  control: exit 0, RESULT ... PASS, no failure message of any gate, and
  fault:   exit nonzero, RESULT ... FAIL, the named gate reports the failure,
           and no gate outside the row's list reports one.
Usage: python3 sabotage.py <build dir> [threads]
"""
import os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
FLAGS = "-std=c99 -O2 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin".split()
SRC = {"mode": "cert_gravem_mode.c", "strip": "cert_gravem_strip.c"}
MP = "0.29975 0.299752 9.4975 9.4976 0.070 0.0785 1 1 1 20 2e-3 3 0.5"
MM = "0.2999975 0.29999775 9.499975 9.4999775 0.070 0.0785 -1 1 1 8 5e-5 2.5 0.53125"
def S(part, sign): return "0.9499 0.95 1.999 2.0 3 5 %d %d" % (part, sign)

NEAREST = "{ unsigned m_ = 0x1f80u; __asm__ volatile(\"ldmxcsr %0\" : : \"m\"(m_)); }"
# gate name -> regular expression of its failure message
GATES = {
    "series check": r"mode part FAIL eta=",
    "sign change": r"no sign change W1=",
    "W_CH sign": r"piece \d+: W_CH=\[",
    "root search": r"no heuristic root",
    "print": r"RESULT PRINT FAIL",
    "init": r"RESULT INIT FAIL",
    "root": r"RESULT ROOT FAIL",
    "cut": r"RESULT CUT FAIL",
}
for _g in ("C1", "C2", "C3L", "C3R", "C4L", "C4R", "C5"):
    GATES[_g] = r"(?m)^\s*%s\s+boxes=\d+ unproved=[1-9]" % _g
# The rounding gate has no message of its own: it is the final FAIL with every other gate silent.

# With the sign of 4Q^2/r^4 flipped, the equation has a mode of its own inside the wide bracket
# (half-width 2e-3) of MP, so the program rightly certifies that other equation there. That fault
# is therefore tested on the narrow bracket (half-width 5e-5) of MM, where it must be rejected.
RIG_V0 = ("v0 = dv(lam, sq(r0));", "v0 = dv(lam, sq(r0)); if (!heur) v0 = dv(pt(6.4), sq(r0));")
RIG_V2 = ("v2 = dv(mul(pt(4), Q2), ipow(r0, 4));", "v2 = dv(mul(pt(4), Q2), ipow(r0, 4)); if (!heur) v2 = neg(v2);")
# The expected entry is the exact set of checks that must fail. The lambda^2 fault trips two of
# them: the bracket has no sign change, and the sign of W_CH is then not resolved either.
CASES = [
 ("mode", MP, "rounding", "rounding mode set to nearest after the first check",
  [("upward(); if (!isup()) return 2;", "upward(); if (!isup()) return 2; " + NEAREST)]),
 ("mode", MP, "sign change", "bracket moved above the root",
  [("b1 = u - d; b2 = v + d;", "b1 = v + 0.25 * d; b2 = v + d;")]),
 ("mode", MP, "W_CH sign+sign change", "lambda^2 = 6 replaced by 6.4 in the rigorous series", [RIG_V0]),
 ("mode", MP, "series check", "rigorous part uses the other root q",
  [("geom(iv(al, ah), iv(cl, ch), 2);", "SG = -SG; geom(iv(al, ah), iv(cl, ch), 2); SG = -SG;")]),
 ("mode", MP, "series check", "approximate inverse halved, eta < 1 lost",
  [("Ai[n][k] = g;", "Ai[n][k] = 0.5 * g;")]),
 ("mode", MP, "series check", "summation radius beyond the radius of convergence",
  [("rho = X + 0.15 * (rad - X)", "rho = X + 1.20 * (rad - X)")]),
 ("mode", MP, "W_CH sign", "beta pieces widened by half on each side",
  [("Wch(iv(g0, g1), 0)", "Wch(iv(0.5 * g0, 1.5 * g1), 0)")]),
 ("mode", MM, "sign change", "sign -1: bracket moved above the root",
  [("b1 = u - d; b2 = v + d;", "b1 = v + d; b2 = v + 3 * d;")]),
 ("mode", MM, "sign change", "sign -1: sign of 4Q^2/r^4 flipped in the rigorous series", [RIG_V2]),
 ("strip", S(0, 1), "rounding", "rounding mode set to nearest after the first check",
  [("if (!isup()) allok = 0;", NEAREST + " if (!isup()) allok = 0;")]),
 ("strip", S(0, 1), "init", "strip deeper than kappa_c",
  [("dec(argv[4]).h, bp, bq)", "dec(argv[4]).h, 10 * bp, bq)")]),
 ("strip", S(0, 1), "root", "q_1 computed with the wrong sign of the square root",
  [("return SG > 0 ? add(t, r)", "return SG > 0 ? sub(t, r)")]),
 ("strip", S(0, 1), "cut", "frequency cut sigma = 48 replaced by 8", [("S5 = 48;", "S5 = 8;")]),
 ("strip", S(1, 1), "C1", "small parameter of C1 six times larger",
  [("inv(mul(rat(7, 10), isqrt(", "inv(mul(rat(7, 60), isqrt(")]),
 ("strip", S(2, 1), "C2", "C2 started at sigma = 4 instead of 48", [("inv(pt(S5)), 6000", "inv(pt(4)), 6000")]),
 ("strip", S(3, 1), "C3L", "left cut 3 replaced by 0.5", [("CUT[0] = 3;", "CUT[0] = 0.5;")]),
 ("strip", S(3, 1), "C3R", "right cut replaced by 0.5",
  [("CUT[1] = .69 * 4.4 * s;", "CUT[1] = .69 * 4.4 * s; CUT[1] = 0.5;")]),
 ("strip", S(4, 1), "C4L", "left matching point moved in to 0.3", [("c4(0, 2.3, 3000)", "c4(0, 0.3, 3000)")]),
 ("strip", S(4, 1), "C4R", "right matching point moved in to 0.3", [("c4(1, 5.4, 3000)", "c4(1, 0.3, 3000)")]),
 ("strip", S(52, 1), "C5", "strip four times deeper", [("S5 * (i + 1) / ns, 0, AM, 16)", "S5 * (i + 1) / ns, 0, 4 * AM, 16)")]),
 ("strip", S(52, -1), "C5", "sign -1: strip four times deeper", [("S5 * (i + 1) / ns, 0, AM, 16)", "S5 * (i + 1) / ns, 0, 4 * AM, 16)")]),
 ("strip", S(2, -1), "C2", "sign -1: C2 started at sigma = 4 instead of 48", [("inv(pt(S5)), 6000", "inv(pt(4)), 6000")]),
]

def build(out, name, prog, patches):
    text = open(os.path.join(HERE, SRC[prog])).read()
    for old, new in patches:
        if text.count(old) != 1:
            sys.exit("%s: pattern occurs %d times: %s" % (name, text.count(old), old))
        text = text.replace(old, new)
    c, b = os.path.join(out, name + ".c"), os.path.join(out, name)
    open(c, "w").write(text)
    subprocess.run(["gcc", *FLAGS, "-o", b, c], check=True)
    return b

def run(job):
    b, args = job
    p = subprocess.run([b, *args.split()], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=1500)
    hit = sorted(g for g, rx in GATES.items() if re.search(rx, p.stdout))
    last = [l for l in p.stdout.splitlines() if l.startswith("RESULT")]
    verdict = "PASS" if last and last[-1].endswith("PASS") else "FAIL" if last else "none"
    if verdict == "FAIL" and not hit:
        hit = ["rounding"]
    return p.returncode, verdict, hit

def main():
    out = os.path.abspath(sys.argv[1]); threads = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    os.makedirs(out, exist_ok=True)
    clean = {p: build(out, "clean_" + p, p, []) for p in SRC}
    ctl = sorted({(clean[c[0]], c[1]) for c in CASES})
    jobs = ctl + [(build(out, "fault_%02d" % (i + 1), c[0], c[4]), c[1]) for i, c in enumerate(CASES)]
    with ThreadPoolExecutor(threads) as ex:
        res = dict(zip(jobs, ex.map(run, jobs)))
    good = 0
    print("Paired sabotage controls: same command line, unpatched and patched program")
    for i, (prog, args, gate, what, _) in enumerate(CASES):
        c = res[(clean[prog], args)]; f = res[(os.path.join(out, "fault_%02d" % (i + 1)), args)]
        ok = c == (0, "PASS", []) and f[0] == 1 and f[1] == "FAIL" and "+".join(f[2]) == gate
        good += ok
        print("%2d %-5s [%s]\n     fault: %s\n     control rc=%d %s; fault rc=%d %s at gate %s (expected %s)  %s"
              % (i + 1, prog, args, what, c[0], c[1], f[0], f[1], "+".join(f[2]) or "-", gate, "OK" if ok else "BAD"))
    print("paired controls: %d/%d" % (good, len(CASES)))
    for i, (prog, args, gate, what, _) in enumerate(CASES):
        c = res[(clean[prog], args)]; f = res[(os.path.join(out, "fault_%02d" % (i + 1)), args)]
        assert c[0] == 0 and c[1] == "PASS" and not c[2], "unsabotaged control failed: %s" % what
        assert f[0] != 0 and f[1] == "FAIL" and "+".join(f[2]) == gate, "sabotaged mutant not rejected: %s" % what
    sys.exit(good != len(CASES))

if __name__ == "__main__":
    main()
