#!/usr/bin/env python3
"""Adversarial scan at the edges of the hypotheses of every statement of the paper.

Usage: OMP_NUM_THREADS=1 python3 code/boundary_scan.py [output file]
Two processes, mpmath only, independent of the C programs: both parities are solved directly
by Frobenius series in a Moebius variable, and the even equation never uses the odd solution.

CHECK lines test a conclusion where its hypotheses hold, however narrowly.
SHARP lines sit outside a hypothesis and show what happens there; they are not counterexamples.
A failing check is repeated with 30 more digits, at the same tolerance, before it is reported.
This is floating-point evidence, not a proof.
"""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
from collections import OrderedDict
from multiprocessing import Pool
from mpmath import mp, mpf, mpc, log, exp, sqrt, pi, quad, diff, arg, inf

DPS = 34
BOX = {"A": (("0.9499", "0.9501"), ("1.999", "2.001")),
       "B": (("0.29975", "0.30025"), ("9.4975", "9.5025")),
       "C": (("0.2999975", "0.3000025"), ("9.499975", "9.500025"))}
RECT = {"A": (("1.0410750", "1.0410758"), ("0.1796745", "0.1796763")),
        "B": (("0.84575", "0.84598"), ("0.011932", "0.011937")),
        "C": (("0.8458646", "0.8458666"), ("0.01193447", "0.01193452"))}
CLAIM = {"B": ("0.0751", "0.0795"), "C": ("0.0770", "0.0772")}
TABLE = {"B": ("0.0751528", "0.0794978"), "C": ("0.0770050", "0.0771084")}


# ---------------------------------------------------------------- geometry
class Geo:
    """Zeros a < 1 < c and -S of f, with r_+ = 1."""
    def __init__(g, a, c, l=2, i=1):
        g.a, g.c, g.l, g.i = mpf(a), mpf(c), l, i
        a, c = g.a, g.c
        g.S = S = 1 + a + c
        e2 = a + c + a*c
        g.L = L = 1/(S*S - e2)                  # Lambda/3
        g.M = L*(e2*S - a*c)/2
        g.Q2 = L*a*c*S
        g.km = L*(1-a)*(c-a)*(a+S)/(2*a*a)
        g.kp = L*(c-1)*(1-a)*(1+S)/2
        g.kc = L*(c-1)*(c-a)*(c+S)/(2*c*c)
        g.mu2 = mpf((l-1)*(l+2)); g.lam2 = g.mu2 + 2
        g.k = g.mu2*g.lam2
        rt = sqrt(9*g.M**2 + 4*g.Q2*g.mu2)
        g.q1 = 3*g.M + rt
        g.q2 = -4*g.Q2*g.mu2/g.q1               # no cancellation as Q -> 0
        g.q = g.q1 if i == 1 else g.q2
        g.K = g.k/(2*g.q) if g.q != 0 else inf
        g.rD = -g.q/g.mu2 if g.mu2 else None    # zero of mu^2 r + q
        g.rh = {"-": a, "+": mpf(1), "c": c}
        g.kap = {"-": g.km, "+": g.kp, "c": g.kc}
        g.x_, g.y_ = sqrt(g.Q2)/g.M, 9*L*g.M**2/3   # Q/M, Lambda M^2
    def f(g, r): return -g.L*(r-g.a)*(r-1)*(r-g.c)*(r+g.S)/r**2
    def fr(g, r): return 2*g.M/r**2 - 2*g.Q2/r**3 - 2*g.L*r
    def br(g, r, q=None): return g.lam2 - (g.q if q is None else q)/r + 4*g.Q2/r**2
    def Vo(g, r): return g.f(r)/r**2*g.br(r)
    def F(g, r, q=None):
        q = g.q if q is None else q
        return g.f(r)/(r*(g.mu2*r+q))
    def Fr(g, r, q=None):
        q = g.q if q is None else q
        D = g.mu2*r+q
        return g.fr(r)/(r*D) - g.f(r)*(2*g.mu2*r+q)/(r*D)**2
    def Ve(g, r):                               # (2.3)
        F = g.F(r)
        return g.q*g.f(r)*g.Fr(r) + (g.q*F)**2 + g.k*F


def box_pts(b, n=1):
    """Corners, then points spread along the edges, of a box."""
    (a0, a1), (c0, c1) = [[mpf(x) for x in p] for p in BOX[b]]
    out = []
    for j in range(n):
        t = mpf(j)/n
        out += [(a0+(a1-a0)*t, c0), (a1, c0+(c1-c0)*t), (a1-(a1-a0)*t, c1), (a0, c1-(c1-c0)*t)]
    return out


# ---------------------------------------------------------------- series
def pmul(p, q):
    o = [mpf(0)]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            o[i+j] += x*y
    return o
def padd(*ps):
    n = max(map(len, ps))
    return [sum((p[i] for p in ps if i < len(p)), mpf(0)) for i in range(n)]
def scal(s, p): return [s*x for x in p]
def theta(p): return [j*x for j, x in enumerate(p)]
def pw(p, n):
    o = [mpf(1)]
    for _ in range(n): o = pmul(o, p)
    return o


def sing(g, even):
    s = [g.a, mpf(1), g.c, -g.S, mpf(0)]
    if even and g.rD is not None: s.append(g.rD)
    return s
def ratio(g, r0, rb, t, even):
    """|z(t)| over the radius of convergence, z = (r-r0)/(r-rb)."""
    if min(r0, t) <= rb <= max(r0, t): return mpf(10)
    rad = min(abs((s-r0)/(s-rb)) for s in sing(g, even) if s != r0 and s != rb)
    return abs((t-r0)/(t-rb))/rad
def plan(g, h1, h2, even=True):
    """Matching point between two horizons and the pole of each Moebius variable."""
    r1, r2 = g.rh[h1], g.rh[h2]; best = None
    # evenly spaced, and geometric towards both ends for zeros about to merge
    geo = [mpf(10)**(-mpf(j)/5) for j in range(2, 26)]
    for y in [mpf(j)/40 for j in range(1, 40)]+geo+[1-x for x in geo]:
        t = r1+(r2-r1)*y
        w = []
        for r0 in (r1, r2):
            w.append(min(((ratio(g, r0, b, t, even), b) for b in sing(g, even) if b != r0),
                         key=lambda p: p[0]))
        m = max(w[0][0], w[1][0])
        if best is None or m < best[0]: best = (m, t, w[0][1], w[1][1])
    return best


def coeffs(g, r0, rb, w2, even):
    one = [mpf(1), mpf(-1)]                     # 1 - z
    R = [r0, -rb]
    N = [-g.L]
    for j in (g.a, mpf(1), g.c, -g.S): N = pmul(N, [r0-j, -(rb-j)])
    n = scal(1/(r0-rb), N[1:])                  # N = z n (r0 - rb), and N(0) = 0 exactly
    B = padd(scal(g.lam2, pmul(R, R)), scal(-g.q, pmul(R, one)), scal(4*g.Q2, pmul(one, one)))
    R2 = pmul(R, R)
    A2 = pmul(pmul(n, n), R2)
    A1 = pmul(n, padd(pmul(R2, theta(n)), scal(-2, pmul(n, pmul(R, theta(R))))))
    NB = pmul(N, B)
    if not even:
        return A2, A1, padd(scal(w2, pw(R, 6)), scal(-1, NB))
    D = padd(scal(g.mu2, R), scal(g.q, one)); D2 = pmul(D, D)
    # D^2 R^6 V_even = 2 q^2 N^2 + 2 k N R^3 D - N B D^2, i.e. 2(W^2-k^2/4q^2) - V_odd,
    # equal to (2.3) identically in q root of (2.1); checked against (2.3) in lem.darboux
    T = padd(scal(2*g.q**2, pmul(N, N)), scal(2*g.k, pmul(pmul(N, pw(R, 3)), D)),
             scal(-1, pmul(NB, D2)))
    return pmul(A2, D2), pmul(A1, D2), padd(scal(w2, pmul(pw(R, 6), D2)), scal(-1, T))


LOSS = [0]
def series(g, hz, sgn, s, rb, t, even=False, raw=0):
    """u = |z|^e h(z), h(0)=1, e = sgn*s/(2 kappa); returns (h, u_x/|z|^e) at r=t.
    sgn=+1 is the branch of (4.1); s = -i omega."""
    r0 = g.rh[hz]
    e = sgn*s/(2*g.kap[hz])
    A2, A1, A0 = coeffs(g, r0, rb, -s*s, even)
    m = max(len(A2), len(A1), len(A0))
    A2, A1, A0 = [p+[mpf(0)]*(m-len(p)) for p in (A2, A1, A0)]
    z = (t-r0)/(t-rb)
    h = [mpf(1)]; zn = mpf(1); u = mpf(1); th = mpf(0); small = 0; big = mpf(1)
    eps = mpf(10)**(-mp.dps+6)
    for n in range(1, 60000):
        acc = mpf(0)
        for j in range(1, min(n, m-1)+1):
            y = n-j+e
            acc += ((A2[j]*y+A1[j])*y+A0[j])*h[n-j]
        h.append(-acc/(A2[0]*n*(n+2*e)))
        if raw and n == raw: return h
        zn *= z; d = h[n]*zn
        u += d; th += n*d; ad = abs(d)
        if ad > big: big = ad
        small = small+1 if n*ad < eps*big else 0
        if small > 8: break
    else:
        raise RuntimeError("series did not converge")
    LOSS[0] = max(LOSS[0], 999 if u == 0 or th+e*u == 0 else
                  float(mp.log10(big/min(abs(u), abs(e*u+th)/(1+abs(e))))))    # digits cancelled in the sums
    fz = g.f(t)*(r0-rb)/(t-rb)**2               # u_x = f z_r u_z
    return u, fz*(e*u+th)/z


def wr(x, y): return x[0]*y[1]-x[1]*y[0]
def rel(x, y): return wr(x, y)/(abs(x[0]*y[1])+abs(x[1]*y[0]))
def W(g, s, h2="c", even=False, pl=None):
    """Relative Wronskian of u_+ and the (4.1) branch at the other horizon."""
    _, t, b1, b2 = pl or plan(g, "+", h2)
    return rel(series(g, "+", 1, s, b1, t, even), series(g, h2, 1, s, b2, t, even))
def Wabs(g, s, pl, even=False):
    _, t, b1, b2 = pl
    return wr(series(g, "+", 1, s, b1, t, even), series(g, "c", 1, s, b2, t, even))
def connect(g, s, h2, even, pl):
    """u_+ = al*(branch of (4.1)) + be*(other branch) at horizon h2."""
    _, t, b1, b2 = pl
    u = series(g, "+", 1, s, b1, t, even)
    p, m = (series(g, h2, sg, s, b2, t, even) for sg in (1, -1))
    w = wr(p, m)
    return wr(u, m)/w, wr(p, u)/w
def lost(u, p, m, zero_ok=False):
    """Decimal digits cancelled in the connection coefficients."""
    x = [abs(rel(p, m)), abs(rel(p, u))]+([] if zero_ok else [abs(rel(u, m))])
    return 999 if min(x) == 0 else int(-mp.log10(min(x)))+1
def both(make, h2, even_zero=False):
    """(g, s, odd pair, even pair) with at least 24 digits left after cancellation: the
    precision is raised, and everything rebuilt from the exact input, until that holds."""
    for _ in range(6):
        g, s = make(); _, t, b1, b2 = plan(g, "+", h2); o = []; bad = 0; LOSS[0] = 0
        for ev in (False, True):
            u = series(g, "+", 1, s, b1, t, ev)
            p, m = (series(g, h2, sg, s, b2, t, ev) for sg in (1, -1))
            bad = max(bad, lost(u, p, m, ev and even_zero)); w = wr(p, m)
            o.append((wr(u, m)/w, wr(p, u)/w))
        bad += int(LOSS[0])+1
        if mp.dps-6-bad >= 24: return g, s, o[0], o[1]
        mp.dps = min(bad+36, 3*mp.dps)
    raise RuntimeError("precision not reached, %d digits lost" % bad)


def slow_root(g, b0, b1, even=False, n=60):
    """beta of the sign change of W_0 on [b0,b1], or None (Illinois method)."""
    pl = plan(g, "+", "c")
    F = lambda b: Wabs(g, -b*g.km, pl, even)
    f0, f1 = F(b0), F(b1)
    if f0*f1 >= 0: return None
    for _ in range(n):
        b = (b0*f1-b1*f0)/(f1-f0); fb = F(b)
        if fb*f1 < 0: b0, f0 = b1, f1
        else: f0 /= 2
        b1, f1 = b, fb
        if abs(b1-b0) < mpf(10)**(-14) or fb == 0: break
    return b1


def secant(F, s0, n=30):
    s1 = s0*(1+mpf("1e-3")); f0, f1 = F(s0), F(s1)
    for _ in range(n):
        s2 = s1-f1*(s1-s0)/(f1-f0); s0, f0, s1 = s1, f1, s2
        if abs(s1-s0) < mpf(10)**(-12)*abs(s1): return s1
        f1 = F(s1)
    return None


def photon(g):
    r = (3*g.M+sqrt(9*g.M**2-8*g.Q2))/2
    return r, g.f(r)/r**2


# ---------------------------------------------------------------- jobs: each returns a list of
# (statement, kind, group, ok, text)
def out(st, kind, grp, ok, **kw):
    return (st, kind, grp, bool(ok),
            " ".join("%s=%s" % (k, mp.nstr(v, 8) if isinstance(v, (mpf, mpc)) else v) for k, v in kw.items()))


EDGE = [("0.95", "2"), ("0.3", "9.5"), ("1e-10", "3"), ("1e-4", "50"), ("0.5", "1e6"), ("0.9", "1e4"),
        ("0.99999999", "4"), ("0.5", "1.00000001"), ("0.9999999", "1.0000001"), ("0.02", "1.02")]

def j_darboux(a, c, l, i):
    st = "lem.darboux"; g = Geo(a, c, l, i); R = []
    tol = mpf("1e-18")
    pts = [("near r_-", g.a*(1+mpf("1e-9"))), ("near r_+", 1+mpf("1e-9")), ("near r_c", g.c*(1-mpf("1e-9"))),
           ("middle", (1+g.c)/2)]
    if l > 1 and i == 2:
        pts += [("mu^2r+q near 0", g.rD*(1+mpf(d))) for d in ("1e-4", "-1e-4", "1e-7")]
    for name, r in pts:
        F, k2 = g.F(r), g.k/(2*g.q)
        W_ = g.q*F+k2
        Wx = g.f(r)*diff(lambda x: g.q*g.F(x), r, h=abs(r)*mpf("1e-24")) if name == "middle" else g.f(r)*g.q*g.Fr(r)
        lo, le = W_**2-Wx-k2**2, W_**2+Wx-k2**2
        size = W_**2+abs(Wx)+k2**2
        # V_even against the even potential used by the solver
        solver = 2*(g.q*F)**2+2*g.k*F-g.Vo(r)
        err = max(abs(lo-g.Vo(r)), abs(le-g.Ve(r)), abs(solver-g.Ve(r)))/size
        grp = "l=1 (Remark 2.3)" if l == 1 else name
        R.append(out(st, "CHECK", grp, err < tol, a=a, c=c, l=l, i=i, r=r, err=err))
    if l == 1:                                  # Remark 2.3: W = f/r, V_even = f f_r/r
        for _, r in pts:
            err = abs(g.Ve(r)-g.f(r)*g.fr(r)/r)/(abs(g.fr(r)*g.f(r)/r)+g.f(r)**2/r**2)
            R.append(out(st, "CHECK", "l=1 (Remark 2.3)", err < tol, a=a, c=c, r=r, err=err))
    return R

def j_darboux_sharp(a, c, l):
    st = "lem.darboux"; g = Geo(a, c, l, 1); R = []; r = (1+g.c)/2
    for d in ("1e-2", "1e-6"):                  # q not a root of (2.1)
        q = g.q*(1+mpf(d)); K = g.k/(2*q); W_ = q*g.F(r, q)+K
        dev = W_**2-g.f(r)*q*g.Fr(r, q)-K**2-g.f(r)/r**2*g.br(r, q)
        noise = mpf(10)**(4-mp.dps)*(W_**2+K**2)          # rounding level of the difference
        R.append(out(st, "SHARP", "q off the root of (2.1): odd identity fails", abs(dev) > noise, a=a, c=c, l=l, dq=d, defect=dev))
    h = Geo(a, c, l, 2)
    R.append(out(st, "SHARP", "different roots q in the two potentials: W^2-W_x identity fails",
                 abs(h.Vo(r)-g.Vo(r)) > mpf("1e-20")*abs(g.Vo(r)), a=a, c=c, l=l, defect=h.Vo(r)-g.Vo(r)))
    return R


def j_iso(a, c, l, i, kind, d):
    """Branch coefficients of the directly solved even equation against those of the odd one."""
    st = "thm.iso"; R = []
    def make():
        g = Geo(a, c, l, i); K = g.K
        return g, {"near +K": K*(1+d), "near -K": -K*(1+d), "generic": d*g.km}[kind]
    for h2 in ("c", "-"):
        g, s, (ao, bo), (ae, be) = both(make, h2); K = g.K
        # factors: e^{sx} branch s+K, e^{-sx} branch -s+K
        e1 = abs(ae*(K+s)-ao*(K-s))/(abs(ao)*(abs(K)+abs(s))); e2 = abs(be-bo)/abs(bo)
        ok = e1 < mpf("1e-12") and e2 < mpf("1e-12")
        R.append(out(st, "CHECK", "omega "+kind.replace("K", "ik/(2q)"), ok, a=a, c=c, l=l, i=i, to=h2, s=s, err1=e1, err2=e2, digits=mp.dps))
    return R

def j_iso_inverse(a, c, l, i):
    """(-d_x+W)(d_x+W)u = (omega^2+k^2/4q^2)u and back, on Cauchy data at a point."""
    st = "thm.iso"; g = Geo(a, c, l, i); R = []
    for r in (1+mpf("1e-6"), (1+g.c)/2, g.c*(1-mpf("1e-6")), g.a*(1+mpf("1e-6"))):
        for s in (mpc("0.3", "0.7"), g.K*(1+mpf("1e-8"))):
            u, ux = mpf("0.7"), mpf("-1.3"); w2 = -s*s
            W_ = g.q*g.F(r)+g.K; Wx = g.f(r)*g.q*g.Fr(r)
            v = ux+W_*u; vx = (g.Vo(r)-w2)*u+Wx*u+W_*ux
            back = -vx+W_*v; fac = g.K**2-s*s
            err = abs(back-fac*u)/(abs(vx)+abs(W_*v)+abs(fac*u))
            R.append(out(st, "CHECK", "inverse maps", err < mpf("1e-18"), a=a, c=c, l=l, i=i, r=r, err=err))
    return R

def j_iso_sharp(a, c, l, i):
    def make():
        g = Geo(a, c, l, i); return g, g.K
    g, s, (ao, _), (ae, _) = both(make, "c", True)       # the odd coefficient has 24 good digits, so it is not 0
    return [out("thm.iso", "SHARP", "omega^2 = -k^2/4q^2 exactly: a nonzero branch coefficient is mapped to 0",
                abs(ao) > 0 and abs(ae) < mpf("1e-12")*abs(ao), a=a, c=c, l=l, i=i, odd=ao, even=ae, digits=mp.dps)]

def j_iso_hyp(b, a, c):
    st = "thm.iso"; R = []
    lim = {"A": ((1, 137), (2, 137)), "B": ((1, mpf("0.64")),), "C": ((2, mpf("3.2")),)}[b]
    for l in (2, 3, 4, 7, 20, 200):
        g = Geo(a, c, l, 2)
        R.append(out(st, "CHECK", "mu^2r+q nonzero on the boxes", 4*g.Q2 < g.a*g.q1 and all(g.mu2*r+g.q != 0 for r in (g.a, mpf(1), g.c)),
                     box=b, a=a, c=c, l=l, gap=g.a-g.rD))
    for i, m in lim:
        for l in (2, 3, 10):
            g = Geo(a, c, l, i)
            R.append(out(st, "CHECK", "k/(2|q|) lower bounds on the boxes", abs(g.K) >= m*g.km, box=b, a=a, c=c, l=l, i=i, val=abs(g.K)/g.km))
    return R

def pole_a(c):
    """r_-/r_+ at which mu^2 r + q_2 = 0 sits exactly on r_- (l=2)."""
    lo, hi = mpf("0.001"), mpf("0.9")
    F = lambda a: Geo(a, c, 2, 2).rD-a
    for _ in range(120):
        m = (lo+hi)/2
        if F(m) > 0: lo = m
        else: hi = m
    return lo

def j_iso_pole(c, d):
    """mu^2 r + q_2 -> 0 at r_- from the allowed side, then on the other side."""
    st = "thm.iso"; a = pole_a(mpf(c))*(1+mpf(d)); R = []
    g = Geo(a, c, 2, 2)
    def make():
        g = Geo(a, c, 2, 2); return g, mpf("0.37")*g.km
    if mpf(d) > 0:
        g, s, (ao, bo), (ae, be) = both(make, "-")
        K = g.K; e1 = abs(ae*(K+s)-ao*(K-s))/(abs(ao)*(abs(K)+s)); e2 = abs(be-bo)/abs(bo)
        R.append(out(st, "CHECK", "mu^2r+q near 0 at r_-", e1 < mpf("1e-12") and e2 < mpf("1e-12"), a=a, c=c, d=d, err1=e1, err2=e2))
    else:
        r = g.rD*(1+mpf("1e-12")); lead = g.Ve(r)*(r-g.rD)**2/g.f(g.rD)**2
        R.append(out(st, "SHARP", "mu^2r+q=0 between r_- and r_+: V_even has a double pole 2f^2/(r-r_0)^2 there",
                     g.a < g.rD < 1 and abs(lead-2) < mpf("1e-6"), a=a, c=c, pole=g.rD, coeff=lead))
        g, s, (ao, _), (ae, _) = both(make, "c")         # the exterior statement does not see the pole
        e1 = abs(ae*(g.K+s)-ao*(g.K-s))/(abs(ao)*(abs(g.K)+s))
        R.append(out(st, "SHARP", "same, but the map between r_+ and r_c still holds", e1 < mpf("1e-12"), a=a, c=c, err=e1))
    return R


def j_out(a, c):
    st = "lem.out"; R = []
    g0 = Geo(a, c)
    R.append(out(st, "CHECK", "constants of the proof", g0.M <= mpf("0.8032") and mpf("0.6973") <= g0.Q2 <= mpf("0.6986")
                 and g0.q1 >= mpf("6.52") and 8*g0.Q2 <= mpf("5.59"), a=a, c=c, M=g0.M, Q2=g0.Q2, q1=g0.q1))
    for l, m in ((2, "6.54"), (3, "8.22"), (4, "9.90")):
        g = Geo(a, c, l)
        R.append(out(st, "CHECK", "constants of the proof", g.q1 < mpf(m) and g.br(1) > mpf("2.25"), a=a, c=c, l=l, q1=g.q1, B1=g.br(1)))
    for l in (2, 3, 5, 50, 1000):
        for i in (1, 2):
            g = Geo(a, c, l, i)
            rs = [1+mpf("1e-12"), 1+mpf("1e-3"), (1+g.c)/2, g.c-mpf("1e-12")]
            v = min(g.Vo(r)/g.f(r) for r in rs)
            R.append(out(st, "CHECK", "V>0 up to the horizons", v > 0 and all(g.f(r) > 0 for r in rs), a=a, c=c, l=l, i=i, minVf=v))
    return R

def j_out_modes(a, c, l, i):
    """No mode on the edge Im omega = 0 and just above it, including omega = 0."""
    st = "lem.out"; g = Geo(a, c, l, i); pl = plan(g, "+", "c"); R = []
    for s, n in ((mpf(0), "omega=0"), (mpf("1e-8")*g.km, "omega near 0"), (mpc(0, "1e-6")*g.km, "omega near 0"),
                 (mpc(0, 1)*g.kp, "omega real"), (mpc(0, l*sqrt(photon(g)[1])), "omega real"), (abs(g.K), "omega=+ik/(2|q|)")):
        for ev in (False, True):
            w = abs(W(g, s, even=ev, pl=pl))
            R.append(out(st, "CHECK", n, w > mpf("1e-6"), a=a, c=c, l=l, i=i, even=ev, s=s, W=w))
    return R

def j_out_sharp(a, c):
    st = "lem.out"; g = Geo(a, c, 1, 1); R = []
    r = 1+mpf("1e-3"); pl = plan(g, "+", "c")
    R.append(out(st, "SHARP", "l=1: axial potential is negative next to r_+", g.Vo(r) < 0, a=a, c=c, B=g.br(1)))
    R.append(out(st, "SHARP", "l=1: polar potential is negative next to r_c", g.Ve(g.c*(1-mpf("1e-3"))) < 0, a=a, c=c))
    for ev in (False, True):
        w = abs(W(g, mpf(0), even=ev, pl=pl))
        R.append(out(st, "SHARP", "l=1: omega=0 is a mode (u=1/r axial, u=r polar)", w < mpf("1e-15"), a=a, c=c, even=ev, W=w))
    return R


CELLS = 7
def j_wind(a, c, l, i, even):
    """Zeros of W_0 in |Re omega| <= sig, -0.6 kappa_- <= Im omega <= 0, by the argument principle."""
    mp.dps -= 12                                # counting needs phases only
    st = "thm.gap"; g = Geo(a, c, l, i); pl = plan(g, "+", "c")
    sig = mpf("1.3")*(l+mpf("0.5"))*sqrt(photon(g)[1]); b = mpf("0.6")*g.km
    P = [mpc(-b, 0), mpc(-b, -sig), mpc(0, -sig), mpc(0, 0)]     # s=-i omega: right half of the contour
    F0 = lambda s: Wabs(g, s, pl, even)
    m = mpc(0, -sig/2)       # take out the mean phase rate: e^{-Xs} has no zeros
    X = (log(F0(m*(1+mpf("1e-4")))/F0(m))/(m*mpf("1e-4"))).real
    F = lambda s: F0(s)*exp(-X*s)
    n = [2]
    def turn(s0, f0, s1, f1, depth):            # long sides start from 64 to 128 cells, else whole turns are missed
        d = arg(f1/f0)
        if (abs(d) > mpf("0.7") and depth < 12) or depth < (CELLS if abs(s1-s0)*2**depth > sig/2 else 2):
            m = (s0+s1)/2; fm = F(m); n[0] += 1
            return turn(s0, f0, m, fm, depth+1)+turn(m, fm, s1, f1, depth+1)
        return d
    tot = mpf(0); fs = [F(p) for p in P]
    for j in range(3): tot += turn(P[j], fs[j], P[j+1], fs[j+1], 0)
    z = tot/pi
    return [out(st, "CHECK", "zero count in the strip, box edge", abs(z) < mpf("1e-6"), a=a, c=c, l=l, i=i, even=even, sig=sig, zeros=z, evals=n[0]+4)]

def j_strip_pts(a, c, l, i):
    st = "thm.gap"; g = Geo(a, c, l, i); pl = plan(g, "+", "c"); R = []
    R.append(out(st, "CHECK", "3/5 kappa_- against kappa_+, kappa_c", mpf("0.6")*g.km < mpf("0.6921")*g.kp and g.kc > mpf("6.29")*g.kp, a=a, c=c))
    for ev in (False, True):
        for sg in ("0", "1e-6", "3", "48"):
            s = mpc(-mpf("0.6")*g.km, -mpf(sg)*g.kp)
            w = abs(W(g, s, even=ev, pl=pl))
            R.append(out(st, "CHECK", "edge Im omega = -(3/5) kappa_-", w > mpf("1e-6"), a=a, c=c, l=l, i=i, even=ev, sig=sg, W=w))
    return R

def j_least(a, c, l, i):
    """Photon-sphere mode next to its WKB value: how far below the strip it is."""
    st = "thm.gap"; g = Geo(a, c, l, i); pl = plan(g, "+", "c")
    r, U = photon(g); h = mpf("1e-10")
    Uf = lambda x: g.f(x)/x**2
    U2 = (Uf(r+h)-2*Uf(r)+Uf(r-h))/h**2*g.f(r)**2
    w = sqrt(mpc(g.Vo(r), -sqrt(-2*U2*g.br(r))/2*1))
    s = secant(lambda s: Wabs(g, s, pl), mpc(0, -1)*w)
    if s is None: return [out(st, "CHECK", "nearest oscillating mode", False, a=a, c=c, l=l, i=i, note="secant failed")]
    e = abs(W(g, s, even=True, pl=pl))
    return [out(st, "CHECK", "nearest oscillating mode", -s.real > mpf("0.6")*g.km and e < mpf("1e-9"),
                a=a, c=c, l=l, i=i, beta=-s.real/g.km, sigma=abs(s.imag), Weven=e)]

def j_gap_sharp():
    R = []; st = "thm.gap"
    g = Geo("0.3", "9.5", 2, 1); b = slow_root(g, mpf("0.07"), mpf("0.085"))
    R.append(out(st, "SHARP", "outside box A (centre of box B, l=2): a mode with beta<3/5", b is not None, beta=b))
    g = Geo("0.95", "2", 1, 1); w = abs(W(g, mpf(0)))
    R.append(out(st, "SHARP", "l=1 on box A: omega=0 lies in the strip and is a mode", w < mpf("1e-15"), W=w))
    return R


def j_mode(b, a, c):
    """thm.mode, lem.mode and the numerical part of cor.blow at one parameter of box B or C."""
    i = {"B": 1, "C": 2}[b]; g = Geo(a, c, 2, i); R = []
    lo, hi = map(mpf, CLAIM[b]); t0, t1 = map(mpf, TABLE[b])
    bo, be = slow_root(g, lo, hi), slow_root(g, lo, hi, True)
    ok = bo is not None and be is not None and lo < bo < hi and abs(bo-be) < mpf("1e-10")
    R.append(out("thm.mode", "CHECK", "common odd/even mode in the claimed interval, box "+b, ok, a=a, c=c, odd=bo, even=be))
    if not ok: return R
    R.append(out("lem.mode", "CHECK", "sign change across the bracket of Table 3, box "+b, slow_root(g, t0, t1, n=1) is not None and t0 < bo < t1, a=a, c=c, beta=bo))
    A = bo*g.km
    rp, rc = {"B": ("0.8514 0.8980", "3.4005 3.5826"), "C": ("0.8711 0.8723", "3.4772 3.4819")}[b]
    inside = lambda x, t: mpf(t.split()[0]) <= x <= mpf(t.split()[1])
    R.append(out("lem.mode", "CHECK", "A/kappa_+, A/kappa_c in Table 3, no integer", inside(A/g.kp, rp) and inside(A/g.kc, rc), a=a, c=c, Ap=A/g.kp, Ac=A/g.kc))
    pl = plan(g, "+", "-"); rl = plan(g, "+", "-", False)
    for e in (t0, bo, t1):
        w = abs(W(g, -e*g.km, "-", False, rl))
        R.append(out("lem.mode", "CHECK", "W_CH nonzero across the bracket", w > mpf("1e-3"), a=a, c=c, beta=e, W=w))
    for ev in (False, True):
        c1, c2 = connect(g, -A, "-", ev, pl)
        R.append(out("thm.mode", "CHECK", "singular branch coefficient nonzero", abs(c2) > mpf("1e-6"), a=a, c=c, even=ev, smooth=c1, singular=c2))
        # energy of c1 phi1 + c2 rho^beta phi2 near r_-: leading truncated integral grows like eps^{2beta-1}
        E = lambda eps: quad(lambda y: (bo*c2)**2*exp((2*bo-1)*y), [log(eps), log(mpf("1e-3"))])
        gr = log(E(mpf("1e-24"))/E(mpf("1e-18")))/log(mpf("1e-6"))
        R.append(out("cor.blow", "CHECK", "energy of the mode diverges at rate 2beta-1", bo < mpf("0.5") and abs(gr-(2*bo-1)) < mpf("1e-3"), a=a, c=c, even=ev, rate=gr))
    return R

def j_mode_sharp(b, m):
    """Same l, parameters outside the box by m half-widths in the worst corners."""
    i = {"B": 1, "C": 2}[b]; R = []
    (a0, a1), (c0, c1) = [[mpf(x) for x in p] for p in BOX[b]]
    lo, hi = map(mpf, CLAIM[b])
    for sa, sc in ((1, -1), (-1, 1), (1, 1), (-1, -1)):
        g = Geo((a0+a1)/2+sa*m*(a1-a0)/2, (c0+c1)/2+sc*m*(c1-c0)/2, 2, i)
        r = slow_root(g, lo/2, 2*hi)
        R.append((r, g))
    bad = [x for x, _ in R if x is None or not lo < x < hi]
    vals = [x for x, _ in R if x is not None]
    return [out("thm.mode", "SHARP", "box %s enlarged %d times: beta leaves the claimed interval at a corner" % (b, m), bad, betamin=min(vals), betamax=max(vals))]

def j_mode_l(l):
    g = Geo("0.3", "9.5", l, 1); R = []
    b = slow_root(g, mpf("0.0751"), mpf("0.0795"))
    return [out("thm.mode", "SHARP", "l=2 replaced by l=3,4: no sign change in the claimed interval", b is None, l=l)]

def j_reson(b, a, c, hz, n, d):
    """(4.2) near n+2e=0: h_n (n+2e) tends to a nonzero number, so h_n blows up."""
    g = Geo(a, c, 2, 1 if b == "B" else 2); kap = g.kap[hz]; rb = -g.S
    v = [series(g, hz, 1, -kap*(n-mpf(x)), rb, (1+g.c)/2, raw=n)[n]*mpf(x) for x in (d, mpf(d)/10)]
    ok = abs(v[0]) > mpf("1e-10") and abs(v[0]-v[1]) < abs(v[0])/10
    return [out("lem.mode", "SHARP", "n+2e -> 0: the series (4.2) has a pole, nonresonance is needed", ok, box=b, hz=hz, n=n, d=d, residue=v[1])]


def j_strip_ident(a, c, l, i):
    """The formulas behind lem.strip; the C1 to C5 inequalities themselves are certified by the C program."""
    st = "lem.strip"; g = Geo(a, c, l, i); R = []; tol = mpf("1e-16")
    ok = lambda n, x, y, z=0: R.append(out(st, "CHECK", n, abs(x-y) <= tol*(abs(x)+abs(y)+abs(z)), a=a, c=c, l=l, i=i, err=abs(x-y)))
    rp, sc2 = photon(g); Le = g.br(rp); q = g.q
    for r in (1+mpf("1e-9"), rp*(1+mpf("1e-9")), g.c*(1-mpf("1e-9"))):
        U = g.f(r)/r**2
        ok("(3.3)", g.Vo(r), Le*U*(1+q/Le*(1/rp-1/r)+4*g.Q2/Le*(1/r**2-1/rp**2)))
        K2 = -(g.L+sc2)
        ok("photon-sphere factorisation", U-sc2, (r-rp)**2*(K2*r*r+2*rp*K2*r+g.Q2/rp**2)/r**4, sc2)
        # (3.6): the logarithmic derivative -i omega + f p solves the Riccati equation
        w = mpc("1.7", "-0.6")*g.kp; p = mpc("0.4", "-1.1")
        px = g.br(r)/r**2-(g.fr(r)-2j*w)*p-g.f(r)*p*p
        y = -1j*w+g.f(r)*p; yx = g.f(r)*(g.fr(r)*p+px)
        ok("(3.6)", yx+y*y, g.Vo(r)-w*w, y*y)
        # (3.5)
        u, ux = mpc("0.3", "0.8"), mpc("-1.1", "0.2"); uxx = (g.Vo(r)-w*w)*u
        ok("(3.5)", (uxx*u.conjugate()).real+abs(ux)**2, abs(ux)**2+(g.Vo(r)-w.real**2+w.imag**2)*abs(u)**2)
    n = 60; rs = [1+(g.c-1)*mpf(j)/n for j in range(n+1)]; v = [g.f(r)/r**2 for r in rs]
    ch = sum(1 for j in range(1, n) if (v[j]-v[j-1])*(v[j+1]-v[j]) < 0)
    R.append(out(st, "CHECK", "U has one maximum", ch == 1 and 1 < rp < g.c, a=a, c=c, turns=ch))
    if l <= 4 and not (i == 2 and l == 4):     # (3.7) on the edge of the C5 region
        pl = plan(g, "+", "c", False)
        for sg in ("0", "1e-6", "3", "20", "48"):
            for al in ("0", "0.6"):
                s = mpc(-mpf(al)*g.km, -mpf(sg)*g.kp); _, t, b1, b2 = pl
                x, y = series(g, "+", 1, s, b1, t), series(g, "c", 1, s, b2, t)
                d = x[1]/x[0]-y[1]/y[0]
                R.append(out(st, "CHECK", "(3.7) away from 0 on the edge of C5", abs(d) > mpf("1e-3")*g.kp, a=a, c=c, l=l, i=i, sig=sg, al=al, val=abs(d)/g.kp))
    return R

def j_strip_forms():
    """(3.1), (3.2), (3.4) and the cuts in y, on edge values of the free quantities."""
    st = "lem.strip"; R = []; g = Geo("0.9499", "2.001", 2, 1)
    # (3.1) by numerical differentiation along a contour of generic shape through the photon sphere
    w = mpc("2.2", "-0.55")*g.kp; rp, _ = photon(g); w0 = log((rp-1)/(g.c-rp))
    for hp in ("0", "0.4", "-0.4"):
        hp = mpf(hp); T = 1+1j*hp
        rr = lambda t: (lambda e: (1+g.c*e)/(1+e))(exp(w0+T*t))
        J = lambda r: (r-1)*(g.c-r)/((g.c-1)*g.f(r))
        bq = lambda t: J(rr(t))*T
        m = lambda t: (mpc("0.3", "1")+t*mpc("0.2", "-0.1")); P = lambda t: mpf("0.1")+t*mpf("0.7")
        u, ux = mpc("0.6", "-0.2"), mpc("0.1", "0.9")
        t0 = mpf("0.05"); V = g.Vo(rr(t0))
        mq = lambda t: m(t)/bq(t); q0 = bq(t0); ut = q0*ux; uxt = q0*(V-w*w)*u
        lhs = (diff(mq, t0)*ux*u.conjugate()+mq(t0)*(uxt*u.conjugate()+ux*ut.conjugate())).real \
            + mpf("0.7")*abs(u)**2+2*P(t0)*(ut*u.conjugate()).real
        A = (m(t0)/q0**2).real; B = (m(t0)*(V-w*w)).real; cc = diff(mq, t0)/q0
        rhs = A*abs(ut)**2+((cc+2*P(t0))*ut*u.conjugate()).real+(B+mpf("0.7"))*abs(u)**2
        R.append(out(st, "CHECK", "(3.1)", abs(lhs-rhs) < mpf("1e-12")*(abs(lhs)+abs(rhs)+1), slope=hp, lhs=lhs, rhs=rhs))
    # (3.2): positive form just inside, not positive just outside
    for A in ("1e-6", "1", "1e6"):
        for C in (mpc(1, 0), mpc("0.3", "-2")):
            for d in ("1e-8", "-1e-8"):
                A_ = mpf(A); B = abs(C)**2/(4*A_)*(1+mpf(d)); x = -C.conjugate()/(2*A_)
                val = A_*abs(x)**2+(C*x).real+B
                R.append(out(st, "CHECK" if d[0] != "-" else "SHARP", "(3.2) at the edge of the discriminant" if d[0] != "-" else "(3.2) violated: the form takes a negative value",
                             val > 0 if d[0] != "-" else val < 0, A=A, d=d, val=val))
    # (3.4) lower bound over 0<=d<=d0
    for g0 in ("0", "0.01"):
        for N1 in ("-1", "0", "1", "-1e-9"):
            for N2 in ("-3", "0", "3"):
                for d0 in ("1e-6", "0.5", "10"):
                    a0, a1, a2, D = map(mpf, (g0, N1, N2, d0)); lb = a0+min(mpf(0), D*(a1+D*min(a2, mpf(0))))
                    ds = [mpf(0), D, D/2, D/1000]+([-a1/(2*a2)] if a2 and 0 <= -a1/(2*a2) <= D else [])
                    v = min(a0+x*a1+x*x*a2 for x in ds)
                    R.append(out(st, "CHECK", "(3.4)", v >= lb-mpf("1e-25"), g0=g0, N1=N1, N2=N2, d0=d0, slack=v-lb))
    e = mpf("1e-12"); y1, y2 = 1/mpf("1.21"), 1/mpf("0.49")
    R.append(out(st, "CHECK", "cuts in y overlap", y1*(1-e) < y1 and y2*(1+e) > y2 and y1 < 1 < y2))
    return R


def j_reg_U(a, c, l, i):
    """(5.2): the potential U is finite and smooth at the horizons, and Box-U is the master equation."""
    st = "cor.reg"; g = Geo(a, c, l, i); R = []
    for ev in (False, True):
        Vf = (lambda r: g.q*g.Fr(r)+g.q**2*g.F(r)/(r*(g.mu2*r+g.q))+g.k/(r*(g.mu2*r+g.q))) if ev else (lambda r: g.br(r)/r**2)
        U = lambda r: Vf(r)-g.lam2/r**2-g.fr(r)/r
        for hz in ("-", "+", "c"):
            r = g.rh[hz]; h = mpf("1e-7")*r; V = g.Ve if ev else g.Vo
            two = [V(r+x)/g.f(r+x)-g.lam2/(r+x)**2-g.fr(r+x)/(r+x) for x in (h, -h)]
            jump = abs(two[0]+two[1]-2*U(r)); size = 1+abs(two[0])
            R.append(out(st, "CHECK", "(5.2) smooth across the horizons", jump < mpf("1e-7")*size, a=a, c=c, l=l, i=i, even=ev, hz=hz, second_difference=jump))
        r = (1+g.c)/2; w = mpc("0.7", "-0.2")*g.kp; u = lambda x: exp(mpf("0.3")*x)/(1+x*x)
        Ps = lambda x: u(x)/x
        box = w*w/g.f(r)*Ps(r)+diff(lambda x: x*x*g.f(x)*diff(Ps, x), r)/r**2-g.lam2/r**2*Ps(r)-U(r)*Ps(r)
        V = (g.Ve if ev else g.Vo)(r)
        eq = (g.f(r)*diff(lambda x: g.f(x)*diff(u, x), r)+(w*w-V)*u(r))/(r*g.f(r))
        R.append(out(st, "CHECK", "(5.2) is the master equation", abs(box-eq) < mpf("1e-8")*(abs(box)+abs(eq)), a=a, c=c, l=l, i=i, even=ev))
    return R

def tail(beta, s, X):
    """int_1^X k^{2s} k^{-2beta-2} dk: the H^s norm of rho_+^beta near its singularity."""
    return quad(lambda y: exp((2*s-2*beta-1)*y), [0, log(X)/2, log(X)])
def j_expo():
    R = []; s = mpf("1.1")
    for d in ("1e-1", "1e-2", "1e-3", "1e-4", "1e-6"):
        for sg in (1, -1):
            b = mpf("0.6")+sg*mpf(d); X = exp(12/mpf(d))   # far enough for the exponent d to be seen
            r = tail(b, s, X)/tail(b, s, sqrt(X))
            if sg > 0: R.append(out("cor.reg", "CHECK", "rho^beta in H^{11/10} for beta just above 3/5", r < mpf("1.01"), beta=b, ratio=r))
            else: R.append(out("cor.reg", "SHARP", "beta just below 3/5: rho^beta is not in H^{11/10}", r > 100, beta=b, ratio=r))
    r = tail(mpf("0.6"), s, mpf(10)**40)/tail(mpf("0.6"), s, mpf(10)**20)
    R.append(out("cor.reg", "SHARP", "beta=3/5 exactly: logarithmic divergence, so the strict gap is needed", abs(r-2) < mpf("1e-10"), ratio=r))
    for d in ("0.4249", "1e-1", "1e-2", "1e-3", "1e-4", "1e-6"):
        for sg in (1, -1):
            b = mpf("0.5")-sg*mpf(d); y = 12/mpf(d)        # int_eps^1 rho^{2beta-2} d rho, eps = e^-y
            E = lambda y: quad(lambda x: exp((1-2*b)*x), [0, y/2, y])
            r = E(y)/E(y/2)
            if sg > 0: R.append(out("cor.blow", "CHECK", "rho^beta not in H^1 for beta<1/2, up to the edge", r > 100, beta=b, ratio=r))
            else: R.append(out("cor.blow", "SHARP", "beta>1/2: the energy integral converges", r < mpf("1.01"), beta=b, ratio=r))
    y = mpf(100); r = quad(lambda x: mpf(1), [0, y])/quad(lambda x: mpf(1), [0, y/2])
    R.append(out("cor.blow", "SHARP", "beta=1/2 exactly: still divergent (logarithm), so beta<=1/2 would do", abs(r-2) < mpf("1e-12"), ratio=r))
    for th in ("0", "1e-9", "0.9553166181245093", "1.5707963267948966", "3.141592653589793"):
        x = mp.cos(mpf(th)); n = sqrt(5/pi)
        Y = [n/4*(3*x*x-1), n*sqrt(mpf(3)/8)*2*x*mp.sin(mpf(th))/sqrt(2)*1, n*sqrt(mpf(6))/8*(1-x*x)]
        R.append(out("cor.blow", "CHECK", "some Y_2m(p) is nonzero for every p", max(map(abs, Y)) > mpf("0.1"), theta=th, m=max(map(abs, Y))))
    return R

def j_reg_zero(a, c, l, i):
    g = Geo(a, c, l, i); R = []
    for ev in (False, True):
        w = abs(W(g, mpf(0), even=ev))
        R.append(out("cor.reg", "CHECK", "no stationary mode", w > mpf("1e-6"), a=a, c=c, l=l, i=i, even=ev, W=w))
    return R

def j_rect(b, a, c):
    """The image of the box contains the stated rectangle: each side of the box maps outside it."""
    g = Geo(a, c); (x0, x1), (y0, y1) = [[mpf(t) for t in p] for p in RECT[b]]
    ok = not (x0 < g.x_ < x1 and y0 < g.y_ < y1)
    return [out("thm.gap" if b == "A" else "thm.mode", "CHECK", "box %s boundary maps outside the (Q/M, Lambda M^2) rectangle" % b, ok, a=a, c=c, x=g.x_, y=g.y_)]


# ---------------------------------------------------------------- driver
def jobs():
    J = []; add = lambda f, *a: J.append((f, a))
    for a, c in EDGE:
        for l in (1, 2, 3, 40):
            for i in ((1,) if l == 1 else (1, 2)): add(j_darboux, a, c, l, i)
        for l in (2, 9): add(j_darboux_sharp, a, c, l)
    iso = [("0.95", "2"), ("0.3", "9.5"), ("0.99", "3"), ("0.5", "1.01"), ("0.99", "1.01"), ("0.6", "200")]
    for a, c in iso:
        for i in (1, 2):
            for d in ("0.37", "-0.41"): add(j_iso, a, c, 2, i, "generic", mpf(d))
            add(j_iso, a, c, 2, i, "generic", mpc("0.21", "0.63"))
            add(j_iso_inverse, a, c, 2, i); add(j_iso_inverse, a, c, 11, i)
    # r_c-r_+ = 1/1000: s of the size of kappa_+ (at s of the size of kappa_- the series lose 150 digits)
    for i in (1, 2):
        for d in ("0.002", "-0.0015"): add(j_iso, "0.5", "1.001", 2, i, "generic", mpf(d))
    for a, c in iso[:2]+[("0.25", "30")]:       # |K|/kappa of moderate size
        for i in (1, 2):
            if a == "0.95": continue            # there K is at least 137 kappa_-, see j_iso_hyp
            for d in ("1e-3", "-1e-3", "1e-7", "-1e-7"):
                add(j_iso, a, c, 2, i, "near +K", mpf(d)); add(j_iso, a, c, 2, i, "near -K", mpf(d))
            add(j_iso, a, c, 2, i, "near +K", mpc(0, "1e-6"))
            add(j_iso_sharp, a, c, 2, i)
    for c in ("5", "9.5", "40"):
        for d in ("1e-1", "1e-2", "1e-3", "-1e-2", "-1e-1"): add(j_iso_pole, c, d)
    for b in "ABC":
        for a, c in box_pts(b, 2): add(j_iso_hyp, b, a, c)
        for a, c in box_pts(b, 25): add(j_rect, b, a, c)
    A = box_pts("A")
    for a, c in box_pts("A", 2): add(j_out, a, c)
    for n, (a, c) in enumerate(A):
        add(j_out_sharp, a, c)
        for l, i in ((2, 1), (2, 2), (5, 1)): add(j_out_modes, a, c, l, i)
        for l, i in ((2, 1), (2, 2), (4, 1), (20, 2)): add(j_strip_pts, a, c, l, i)
        for l, i in ((2, 1), (2, 2), (3, 1), (7, 2)): add(j_least, a, c, l, i)
        for l, i in ((2, 1), (2, 2), (3, 1), (3, 2), (4, 1), (5, 1), (4, 2), (20, 1)):
            add(j_strip_ident, a, c, l, i)
        for l, i in ((2, 1), (2, 2), (6, 1)): add(j_reg_U, a, c, l, i); add(j_reg_zero, a, c, l, i)
    for n, (l, i) in enumerate(((2, 1), (2, 2), (3, 1), (3, 2), (4, 1), (4, 2), (5, 1), (8, 2))):
        add(j_wind, A[n % 4][0], A[n % 4][1], l, i, n % 2 == 1)
    add(j_gap_sharp); add(j_strip_forms); add(j_expo)
    for b in "BC":
        for a, c in box_pts(b, 2): add(j_mode, b, a, c)
        add(j_mode_sharp, b, 2); add(j_mode_sharp, b, 10)
        for hz in "+c":
            for n in (1, 2, 4):
                for d in ("1e-4", "1e-8"): add(j_reson, b, *box_pts(b)[0], hz, n, d)
    add(j_mode_l, 3); add(j_mode_l, 4)
    return J

def run(k):
    f, a = JOBS[k]; t = time.time(); mp.dps = DPS
    def go():
        try: return f(*a)
        except Exception as e: return [("scan", "CHECK", "job error "+f.__name__, False, "%r args=%s" % (e, a))]
    R = go()
    if not all(r[3] for r in R):
        mp.dps = DPS+30; H = go(); mp.dps = DPS
        R = [r if r[3] else (h[:4]+("[recheck at %d digits] first: %s || then: %s" % (DPS+30, r[4], h[4]),)) for r, h in zip(R, H)]
    return R, f.__name__, time.time()-t

mp.dps = DPS
JOBS = jobs()

def main():
    t0 = time.time(); res = []; cost = {}
    with Pool(2) as p:
        for R, n, t in p.imap(run, range(len(JOBS)), chunksize=4):
            res += R; cost[n] = cost.get(n, 0)+t
    L = ["Boundary-hypothesis scan: %d digits, failures repeated at %d digits with the same tolerance" % (DPS, DPS+30), ""]
    tot = OrderedDict((s, [0, 0, 0, 0]) for s in ("thm.gap", "thm.mode", "cor.reg", "cor.blow", "lem.darboux", "thm.iso", "lem.out", "lem.strip", "lem.mode"))
    grp = OrderedDict(); bad = []; first = 0
    for st, kind, g, ok, txt in res:
        T = tot.setdefault(st, [0, 0, 0, 0]); j = 0 if kind == "CHECK" else 2
        T[j] += 1; T[j+1] += not ok
        G = grp.setdefault((st, kind, g), [0, 0, txt]); G[0] += 1; G[1] += not ok
        first += "[recheck" in txt
        if not ok: bad.append((st, kind, g, txt))
    L.append("%-12s %8s %16s %8s %12s" % ("statement", "checks", "counterexamples", "sharp", "not as told"))
    for s, T in tot.items(): L.append("%-12s %8d %16d %8d %12d" % (s, *T))
    c = [sum(T[j] for T in tot.values()) for j in range(4)]
    L += ["%-12s %8d %16d %8d %12d" % ("total", *c), "",
          "results changed or repeated at the higher precision: %d" % first, "", "groups (count, failures, one example)"]
    for (s, k, g), (n, b, ex) in sorted(grp.items(), key=lambda x: (list(tot).index(x[0][0]), x[0][1])):
        L.append("%-11s %-5s %4d %2d  %s" % (s, k, n, b, g)); L.append("              e.g. %s" % ex[:230])
    L += ["", "failures"]+["  %s %s | %s | %s" % b for b in bad] if bad else ["", "failures: none"]
    L += ["", "not scanned (no numerical content, or certified elsewhere):",
          "  cor.blow: meagre, Haar null, closedness of E_{1,N}; scanned instead: beta<1/2, the singular coefficient, the energy integral, Y_2m",
          "  cor.reg: the Hintz-Vasy theorem and the finite sum over l; scanned instead: (5.2), the exponent 11/10, no mode at omega=0",
          "  lem.strip: the C1 to C4 inequalities on the program's contours and tubes and the margins of Table 2; scanned instead: (3.1) to (3.7)",
          "  lem.mode: the tiles, |W_0|, |W_CH| and eta in the program's own normalisation; scanned instead: signs, brackets, exponents",
          "  thm.gap: every l and sigma; scanned: the l and the zero counts listed above"]
    txt = "\n".join(L)+"\n"
    print(txt); print("seconds %.0f" % (time.time()-t0), {k: round(v, 1) for k, v in cost.items()}, file=sys.stderr)
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as fh: fh.write(txt)
    return 1 if c[1] else 0

if __name__ == "__main__":
    sys.exit(main())
