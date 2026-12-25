"""Independent cross-check (no code shared with the C certificates). Usage: check_mpmath.py points [seed]
Taylor and Frobenius expansions in r itself, 40 digits, analytic continuation by re-expansion.
For random points of the boxes: the purely imaginary mode is located by bisection of the Wronskian and
compared with the certified bracket; the coefficient at the Cauchy horizon is compared with its bound."""
import sys, random
from mpmath import mp, mpf
mp.dps = 40
def setup(a, c, l, s):
    S = 1+a+c; e2 = a+c+a*c; L = 1/(S*S-e2); M = L*(e2*S-a*c)/2; Q2 = L*a*c*S; m2 = (l-1)*(l+2)
    q = 3*M+s*mp.sqrt(9*M*M+4*Q2*m2); T = [a, mpf(1), c, -S]
    return dict(T=T, L=L, M=M, Q2=Q2, q=q, lam=mpf(l*(l+1)), km=L*(1-a)*(c-a)*(a+S)/(2*a*a), kp=L*(c-1)*(1-a)*(1+S)/2, kc=L*(c-1)*(c-a)*(c+S)/(2*c*c))
def pm(x, y):
    z = [mpf(0)]*(len(x)+len(y)-1)
    for i, u in enumerate(x):
        for j, v in enumerate(y): z[i+j] += u*v
    return z
def pa(x, y):
    n = max(len(x), len(y)); return [(x[i] if i < len(x) else 0)+(y[i] if i < len(y) else 0) for i in range(n)]
def ode(P, w2, r0, sing):
    X = [r0, mpf(1)]; g = [-P['L']]
    for j, t in enumerate(P['T']): g = pm(g, [mpf(0) if sing == j else r0-t, mpf(1)])
    dg = [i*g[i] for i in range(1, len(g))]; X2 = pm(X, X)
    p2 = pm(X2, pm(g, g)); p1 = pm(X, pm(g, pa(pm(dg, X), [-2*v for v in g])))
    p0 = pa([w2*v for v in pm(X2, pm(X2, X2))], [-v for v in pm(g, pa([P['lam']*v for v in X2], pa([-P['q']*v for v in X], [4*P['Q2']])))])
    return p2, p1, p0
def ev(v, e, x):          # value and derivative of sum v_n x^n (the factor |x|^e is left out of both)
    s = d = mpf(0)
    for n in range(len(v)-1, -1, -1): d = d*x+s; s = s*x+v[n]
    return s, d
def frob(P, w2, j, e, N=150):
    p2, p1, p0 = ode(P, w2, P['T'][j], j); v = [mpf(1)]
    for m in range(1, N):
        s = mpf(0)
        for k in range(3, min(len(p2), m+2)+1):
            if k < len(p2) and m-k+2 >= 0: n = m-k+2; s += p2[k]*(n+e)*(n+e-1)*v[n]
        for k in range(2, len(p1)):
            if m-k+1 >= 0: n = m-k+1; s += p1[k]*(n+e)*v[n]
        for k in range(1, len(p0)):
            if m-k >= 0: s += p0[k]*v[m-k]
        v.append(-s/(p2[2]*(m+e)*(m+e-1)+p1[1]*(m+e)+p0[0]))
    return v
def step(P, w2, r0, u, d, x, N=150):
    p2, p1, p0 = ode(P, w2, r0, None); v = [u, d]
    for m in range(N):
        s = mpf(0)
        for k in range(1, len(p2)):
            n = m-k+2
            if n >= 2: s += p2[k]*n*(n-1)*v[n]
        for k in range(len(p1)):
            n = m-k+1
            if n >= 1: s += p1[k]*n*v[n]
        for k in range(len(p0)):
            if m-k >= 0: s += p0[k]*v[m-k]
        v.append(-s/(p2[0]*(m+2)*(m+1)))
    return ev(v, 0, x)
def sol(P, w2, j, e, target, power=None):
    """solution |r-r0|^e (1 + ...) at the horizon r0 = T[j], continued to the point target: (u, u')"""
    r0 = P['T'][j]; O = P['T']+[mpf(0)]; R = min(abs(t-r0) for i, t in enumerate(O) if i != j); sg = 1 if target > r0 else -1
    x = sg*min(R*mpf('.45'), abs(target-r0)); v, d = ev(frob(P, w2, j, e), e, x)
    f = abs(x)**e; u, du = f*v, f*(d+e*v/x); r = r0+x
    while r != target:
        R = min(abs(t-r) for t in O); h = target-r; h = h if abs(h) <= R*mpf('.45') else sg*R*mpf('.45')
        u, du = step(P, w2, r, u, du, h); r += h if h != target-r else 0
        if h == target-(r) or abs(target-r) < mpf(10)**-36: r = target
    return u, du
def wr(x, y): return x[0]*y[1]-y[0]*x[1]
def norm(P, j, b, e, r):  # |z|^e with z = (r-T_j)/(r-T_b), relative to |r-T_j|^e near the horizon
    return abs(P['T'][j]-P['T'][b])**(-e), abs((r-P['T'][j])/(r-P['T'][b]))**e
def W0(P, A, m=mpf(3)):
    e1, e2 = -A/(2*P['kp']), -A/(2*P['kc']); w = wr(sol(P, -A*A, 1, e1, m), sol(P, -A*A, 2, e2, m))
    n1, z1 = norm(P, 1, 0, e1, m); n2, z2 = norm(P, 2, 3, e2, m); return w*n1*n2/(z1*z2)
def WCH(P, A, m):
    e1, e2 = -A/(2*P['kp']), -A/(2*P['km']); w = wr(sol(P, -A*A, 1, e1, m), sol(P, -A*A, 0, e2, m))
    n1, z1 = norm(P, 1, 2, e1, m); n2, z2 = norm(P, 0, 2, e2, m); return w*n1*n2/(z1*z2)
def mode(P, b0, b1):
    f0 = W0(P, b0*P['km']); f1 = W0(P, b1*P['km'])
    if f0*f1 >= 0: return None, f0, f1
    for _ in range(12):   # regula falsi with bisection safeguard
        b = b1-f1*(b1-b0)/(f1-f0); fb = W0(P, b*P['km'])
        if fb == 0: return b, fb, fb
        if fb*f0 < 0: b1, f1 = b, fb
        else: b0, f0 = b, fb
        if abs(fb) < mpf(10)**-20*max(abs(f0), abs(f1), 1): break
    return b, f0, f1
def parse(log):
    out = []
    for ln in open(log):
        if ln.startswith('BOX'): out.append(dict(box=ln))
        for key, t in (('blo', 'beta of the mode >='), ('bhi', 'beta of the mode <='), ('w', '|W_CH| over the bracket >=')):
            if t in ln: out[-1][key] = float.fromhex(ln.split(t)[1].split()[0])
    return out
if __name__ == '__main__':
    log, n = sys.argv[1], int(sys.argv[2]); random.seed(int(sys.argv[3]) if len(sys.argv) > 3 else 1); bad = 0; recs = parse(log)
    for i in range(n):
        R = recs[i % len(recs)]; t = R['box']; ra = eval(t.split('a=')[1].split(' ')[0]); rc = eval(t.split('c=')[1].split(' ')[0]); s = 1 if 'sign=+1' in t else -1
        a, c = mpf(random.uniform(*ra)), mpf(random.uniform(*rc)); P = setup(a, c, 2, s)
        b, f0, f1 = mode(P, mpf(R['blo']), mpf(R['bhi']))
        if b is None: bad += 1; print('VIOLATION: no sign change', a, c, s); continue
        w = WCH(P, b*P['km'], mpf('.5') if s > 0 else mpf('.53125')); v = abs(w) < R['w']; bad += v
        print('a=%s c=%s s=%+d beta=%s in [%.6f, %.6f], |W_CH|=%s >= %.4f %s' % (mp.nstr(a, 8), mp.nstr(c, 8), s, mp.nstr(b, 12), R['blo'], R['bhi'], mp.nstr(abs(w), 8), R['w'], 'VIOLATION' if v else 'ok'))
    print('points %d, violations %d' % (n, bad)); sys.exit(1 if bad else 0)
