#!/usr/bin/env python3
"""Outward audit of every printed numerical bound (standard library only).

Reads expected/mode.O2.log, expected/strip.O2.log, expected/params.log and
rectangles.json, and compares with exact rational arithmetic
  1. every decimal printed beside a binary64 hex value in the logs,
  2. every certified bound stated in paper.md, against the hex values
     aggregated over the tiles (minimum for lower, maximum for upper bounds),
  3. the bounds that the text derives by hand from printed bounds.
Each audited bound is also searched for literally in paper.md, so an edited
number cannot escape the audit.  With --old DIR the hex values are compared
with an earlier set of logs, and the inward decimals of that set are counted.
Exit status 0 if and only if no bound is inward.
"""
import json, os, re, sys
from decimal import Decimal, getcontext
from fractions import Fraction as Fr

getcontext().prec = 60
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.join(HERE, "expected")
PAPER = " ".join(open(os.path.join(HERE, "..", "paper.md"), encoding="utf-8").read().split())
LINE = re.compile(r"^\s+(.*?) (>=|<=) (-?0x[0-9a-f.]+p[+-]\d+) \((\w+) ([^)]+)\)")
count = {"log": 0, "paper": 0, "derived": 0, "consistency": 0}
bad = []


def fr(t):
    return Fr(Decimal(t))


def hexfr(h):
    return Fr(*float.fromhex(h).as_integer_ratio())


def dec(x, digits=32):
    getcontext().prec = digits
    s = str(+(Decimal(x.numerator) / Decimal(x.denominator)))
    getcontext().prec = 60
    return s


def check(kind, name, printed, rel, exact, quote=None, strict=False):
    """printed is a lower bound (rel >=) or an upper bound (rel <=) of exact."""
    p = fr(printed)
    good = p <= exact if rel == ">=" else p >= exact
    if strict:
        good = good and p != exact
    count[kind] += 1
    note = ""
    if quote is not None and quote not in PAPER:
        good, note = False, "  TEXT NOT FOUND IN paper.md: " + quote
    if not good:
        bad.append(name)
    if kind != "log" or not good:
        print(f"  {'ok ' if good else 'BAD'} {name}: printed {rel} {printed}, exact {dec(exact)}{note}")


def truth(kind, name, good):
    count[kind] += 1
    if not good:
        bad.append(name)
    print(f"  {'ok ' if good else 'BAD'} {name}")


def read(path):
    """[(box line, name, rel, hex, decimal)], number of PASS, other results."""
    out, box, npass, other = [], None, 0, 0
    for line in open(path, encoding="utf-8"):
        if line.startswith("BOX"):
            box = line.strip()
        elif line.startswith("RESULT"):
            npass += line.rstrip().endswith("PASS")
            other += not line.rstrip().endswith("PASS")
        m = LINE.match(line)
        if m:
            out.append((box, m[1], m[2], m[3], m[5]))
        elif re.search(r"\b0x", line):
            raise SystemExit("unparsed hex line: " + line)
        if "unproved=" in line and "unproved=0" not in line:
            other += 1
    return out, npass, other


def inward(rows):
    return sum(not (fr(d) <= hexfr(h) if r == ">=" else fr(d) >= hexfr(h)) for _, _, r, h, d in rows)


def agg(rows, name, rel, box=""):
    v = [hexfr(h) for b, n, r, h, _ in rows if n == name and r == rel and re.search(box, b)]
    if not v:
        raise SystemExit(f"no log value for {name} {rel} {box}")
    return min(v) if rel == ">=" else max(v)


def sqrt_up(x):
    """rational upper bound of sqrt(x), error below 10^-40."""
    from math import isqrt
    s = 10 ** 40
    return Fr(isqrt(x.numerator * s * s // x.denominator) + 1, s)


def q1_up(ell, M, Q2):
    return 3 * M + sqrt_up(9 * M * M + 4 * Q2 * (ell - 1) * (ell + 2))


mode, mp, mo = read(os.path.join(EXP, "mode.O2.log"))
strip, sp, so = read(os.path.join(EXP, "strip.O2.log"))

print("1. decimals beside hex values in the logs")
for label, rows in (("mode", mode), ("strip", strip)):
    for b, n, r, h, d in rows:
        check("log", f"{label} {b} {n}", d, r, hexfr(h))
    print(f"  {label}.O2.log: {len(rows)} decimals, inward {inward(rows)}")
truth("consistency", f"mode.O2.log: {mp} runs PASS, {mo} other", mp == 12 and mo == 0)
truth("consistency", f"strip.O2.log: {sp} runs PASS, {so} other or unproved", sp == 60 and so == 0)

print("2. paper.md, Theorem 1.2, abstract and Table 3 (mode)")
B, C = r"sign=\+1", r"sign=-1"
bm = "beta of the mode"
check("paper", "Theorem 1.2 box B lower", "0.0751", ">=", agg(mode, bm, ">=", B), r"0.0751\ <\ \beta\ <\ 0.0795", True)
check("paper", "Theorem 1.2 box B upper", "0.0795", "<=", agg(mode, bm, "<=", B), r"0.0751\ <\ \beta\ <\ 0.0795", True)
check("paper", "Theorem 1.2 box C lower", "0.0770", ">=", agg(mode, bm, ">=", C), r"$0.0770<\beta<0.0772$", True)
check("paper", "Theorem 1.2 box C upper", "0.0772", "<=", agg(mode, bm, "<=", C), r"$0.0770<\beta<0.0772$", True)
check("paper", "abstract and section 4, beta < 0.08", "0.08", "<=", agg(mode, bm, "<="), r"$\beta<0.08$", True)
T3 = [
    (bm, "all brackets $[\\beta_0,\\beta_1]$ lie in | $[{0},{1}]$ | $[{2},{3}]$ |", "0.0751528 0.0794978 0.0770050 0.0771084"),
    ("a/kappa_+", "$A/\\kappa_+$ in | $[{0},{1}]$ | $[{2},{3}]$ |", "0.8514 0.8980 0.8711 0.8723"),
    ("a/kappa_c", "$A/\\kappa_c$ in | $[{0},{1}]$ | $[{2},{3}]$ |", "3.4005 3.5826 3.4772 3.4819"),
]
for name, row, vals in T3:
    v = vals.split()
    for val, rel, box, lab in zip(v, (">=", "<=", ">=", "<="), (B, B, C, C), "BBCC"):
        check("paper", f"Table 3 {name} box {lab}", val, rel, agg(mode, name, rel, box), row.format(*v))
for name, rel, row, v in [
    ("|W0| at both bracket ends", ">=", r"$\lvert W_0\rvert$ at the bracket ends, at least | {0} | {1} |", ("425.4", "1160.7")),
    ("|W_CH| over the bracket", ">=", r"$\lvert W_{{\mathrm{{CH}}}}\rvert$ on the brackets, at least | {0} | {1} |", ("12.20", "12.22")),
    ("contraction constant eta", "<=", r"norm $\eta$ of the defect, at most | {0} | {1} |", ("0.4317", "0.1579")),
]:
    for val, box, lab in zip(v, (B, C), "BC"):
        check("paper", f"Table 3 {name} box {lab}", val, rel, agg(mode, name, rel, box), row.format(*v))

print("3. paper.md, Table 2 (strip margins, least over the four tiles)")
for key, row, v1, v2 in [
    ("C1", "| C1 |", "0.01753", "0.01637"), ("C2", "| C2 |", "0.002839", "0.01509"),
    ("C3L", "| C3 left |", "0.001746", "0.01299"), ("C3R", "| C3 right |", "0.07265", "0.05102"),
    ("C4L", "| C4 left |", "0.01505", "0.001833"), ("C4R", "| C4 right |", "2.796", "6.783"),
    ("C5", "| C5 |", "0.007585", "0.004933"),
]:
    truth("consistency", f"Table 2 row {key} present with both numbers",
          re.search(re.escape(row) + r"[^|]*\| " + re.escape(v1) + r" \| " + re.escape(v2) + r" \|", PAPER) is not None)
    names = {n for _, n, _, _, _ in strip if n.startswith(key + " ") and "margin" in n}
    for val, box, lab in ((v1, r"sign=\+1", "q_1"), (v2, r"sign=-1", "q_2")):
        low = min(agg(strip, n, ">=", box) for n in names)
        check("paper", f"Table 2 {key} {lab}", val, ">=", low)

print("4. paper.md, section 2 and the lemma on the outer region (box A)")
Mhi, Qlo, Qhi = agg(strip, "M", "<="), agg(strip, "Q^2", ">="), agg(strip, "Q^2", "<=")
check("paper", "a < 0.6921 kappa_+", "0.6921", "<=", agg(strip, "beta kappa_-/kappa_+", "<="), r"$a<0.6921\,\kappa_+$", True)
check("paper", "kappa_c > 6.29 kappa_+", "6.29", ">=", agg(strip, "kappa_c/kappa_+", ">="), r"$\kappa_c>6.29\,\kappa_+$", True)
check("paper", "q_1 >= 6.52", "6.52", ">=", agg(strip, "q_1(2)", ">="), r"q_1\geq6.52>5.59\geq8Q^2")
check("paper", "8Q^2 <= 5.59", "5.59", "<=", agg(strip, "8Q^2", "<="), r"q_1\geq6.52>5.59\geq8Q^2")
check("paper", "M <= 0.8032", "0.8032", "<=", Mhi, r"$M\leq0.8032$")
check("paper", "Q^2 >= 0.6973", "0.6973", ">=", Qlo, r"$Q^2\in[0.6973,0.6986]$")
check("paper", "Q^2 <= 0.6986", "0.6986", "<=", Qhi, r"$Q^2\in[0.6973,0.6986]$")
print("  derived by hand from the printed M <= 0.8032 and Q^2 in [0.6973,0.6986]:")
pM, pLo, pHi = fr("0.8032"), fr("0.6973"), fr("0.6986")
QS = {2: "6.54", 3: "8.22", 4: "9.90"}
for ell, t in QS.items():
    check("derived", f"q_1({ell}) < {t}", t, "<=", q1_up(ell, pM, pHi), f"$q_1({ell})<{t}$", True)
b1 = re.search(r"4Q\^2>(\d\.\d+)>0\$ for \$\\ell=2,3,4\$", PAPER)
if b1 is None:
    raise SystemExit("bound of B(1) not found in paper.md")
check("derived", "B(1) from the printed q_1 and Q^2 bounds", b1[1], ">=",
      min(ell * (ell + 1) - fr(t) + 4 * pLo for ell, t in QS.items()), None, True)
check("derived", "B(1) from the logged M and Q^2 bounds", b1[1], ">=",
      min(ell * (ell + 1) - q1_up(ell, Mhi, Qhi) + 4 * Qlo for ell in QS), None, True)

print("5. paper.md, excluded frequencies and rectangles (params.log)")
plog, box = {}, None
for line in open(os.path.join(EXP, "params.log"), encoding="utf-8"):
    m = re.match(r"BOX (\w)", line)
    if m:
        box = m[1]
        plog[box] = {"omega": []}
        continue
    m = re.match(r"\s+(.*?)\s+in \[(-?[\d.]+), (-?[\d.]+)\]$", line.rstrip())
    if m and m[1].startswith("|omega_s|"):
        plog[box]["omega"].append((m[2], m[3]))
    elif m:
        plog[box][m[1]] = (m[2], m[3])
    m = re.match(r"\s+rectangle Q/M in \[([\d.]+), ([\d.]+)\], Lambda M\^2 in \[([\d.]+), ([\d.]+)\] is inside PASS", line)
    if m:
        plog[box]["rect"] = list(m.groups())
check("paper", "k/(2|q|) on box A", "137", ">=", min(fr(x[0]) for x in plog["A"]["omega"]), r"is at least $137\,\kappa_-$")
check("paper", "k/(2|q|) on box B, q_1", "0.64", ">=", fr(plog["B"]["omega"][0][0]), r"it is at least $0.64\,\kappa_-$")
check("paper", "k/(2|q|) on box C, q_2", "3.2", ">=", fr(plog["C"]["omega"][1][0]), r"at least $3.2\,\kappa_-$")
check("paper", "k/(2|q|) on boxes B and C (section 4)", "0.64", ">=",
      min(fr(x[0]) for b in "BC" for x in plog[b]["omega"]), r"modulus at least $0.64\,\kappa_-$")


def geom(a, c):
    """Exact geometry with r_+ = 1 (also usable with Decimal)."""
    S, e2 = 1 + a + c, a + c + a * c
    L = 1 / (S * S - e2)
    M, Q2 = L * (e2 * S - a * c) / 2, L * a * c * S
    return dict(X2=Q2 / (M * M), Y=3 * L * M * M, M=M, Q2=Q2,
                km=L * (1 - a) * (c - a) * (a + S) / (2 * a * a),
                kp=L * (c - 1) * (1 - a) * (1 + S) / 2,
                kc=L * (c - 1) * (c - a) * (c + S) / (2 * c * c))


BOX = {"A": ("0.9499", "0.9501", "1.999", "2.001"), "B": ("0.29975", "0.30025", "9.4975", "9.5025"),
       "C": ("0.2999975", "0.3000025", "9.499975", "9.500025")}
RECT = json.load(open(os.path.join(HERE, "rectangles.json")))


def preimage(X, Y, a, c):
    """60 digit Newton iteration for (Q/M, Lambda M^2) = (X, Y)."""
    h = Decimal(10) ** -25
    F = lambda a, c: (lambda g: (g["X2"].sqrt() - X, g["Y"] - Y))(geom(a, c))
    for _ in range(30):
        f, fa, fc = F(a, c), F(a + h, c), F(a, c + h)
        j = [(fa[i] - f[i]) / h for i in (0, 1)] + [(fc[i] - f[i]) / h for i in (0, 1)]
        d = j[0] * j[3] - j[2] * j[1]
        a, c = a - (f[0] * j[3] - j[2] * f[1]) / d, c - (j[0] * f[1] - j[1] * f[0]) / d
    f = F(a, c)
    return a, c, max(abs(f[0]), abs(f[1]))


for b, (a0, a1, c0, c1) in BOX.items():
    r = RECT[b]
    q = rf"$[{r[0]},{r[1]}]\times[{r[2]},{r[3]}]$"
    truth("paper", f"rectangle {b} {q}: in paper.md, equal to rectangles.json, logged PASS", q in PAPER and plog[b]["rect"] == r)
    X, Y = [Decimal(t) for t in r[:2]], [Decimal(t) for t in r[2:]]
    A0, A1, C0, C1 = map(Decimal, (a0, a1, c0, c1))
    inside = True
    n = 24
    for i in range(n + 1):
        s = Decimal(i) / n
        for x, y in ((X[0] + s * (X[1] - X[0]), Y[0]), (X[0] + s * (X[1] - X[0]), Y[1]),
                     (X[0], Y[0] + s * (Y[1] - Y[0])), (X[1], Y[0] + s * (Y[1] - Y[0]))):
            a, c, res = preimage(x, y, (A0 + A1) / 2, (C0 + C1) / 2)
            inside = inside and res < Decimal(10) ** -40 and A0 < a < A1 and C0 < c < C1
    truth("consistency", f"rectangle {b}: preimages of 100 boundary points lie in the box (60 digits, a check)", inside)
    bad_range = []
    for a in (a0, a1):
        for c in (c0, c1):
            g = geom(Decimal(a), Decimal(c))
            root = (9 * g["M"] ** 2 + 16 * g["Q2"]).sqrt()
            val = {"Q/M": g["X2"].sqrt(), "Lambda M^2": g["Y"], "kappa_-": g["km"], "kappa_+": g["kp"],
                   "kappa_c": g["kc"], "q_1 (l=2)": 3 * g["M"] + root}
            bad_range += [k for k, x in val.items() if not Decimal(plog[b][k][0]) <= x <= Decimal(plog[b][k][1])]
    truth("consistency", f"params.log box {b}: 24 values at the four corners lie in the printed ranges", not bad_range)

if "--old" in sys.argv:
    old = sys.argv[sys.argv.index("--old") + 1]
    print("6. comparison with the earlier logs")
    for label, new in (("mode", mode), ("strip", strip)):
        o, _, _ = read(os.path.join(old, label + ".O2.log"))
        same = [x[:4] for x in o] == [x[:4] for x in new]
        truth("consistency", f"{label}.O2.log: {len(o)} hex values and labels identical", same)
        print(f"  earlier {label}.O2.log: inward decimals {inward(o)} of {len(o)}")
    num = re.compile(r"in \[(-?[\d.]+), (-?[\d.]+)\]$")
    pairs = [(num.search(x.rstrip()), num.search(y.rstrip())) for x, y in
             zip(open(os.path.join(old, "params.log")), open(os.path.join(EXP, "params.log")))]
    pairs = [(x, y) for x, y in pairs if x and y]
    n_in = sum((fr(x[1]) > fr(y[1])) + (fr(x[2]) < fr(y[2])) for x, y in pairs)
    print(f"  earlier params.log: {n_in} of {2 * len(pairs)} decimals lie strictly inside the outward ones")

print("approximate values, not bounds: (1.0411,0.1797), (0.8459,0.01193), least damped 2.459, "
      "example 0.07705618, figure captions 2.5 and 0.077; intro/intro.md states no certified decimal")
print("comparisons: " + ", ".join(f"{k}={v}" for k, v in count.items()) + f", total={sum(count.values())}")
print(f"inward or missing: {len(bad)}")
for x in bad:
    print("  " + x)
print("RESULT " + ("PASS" if not bad else "FAIL"))
sys.exit(1 if bad else 0)
