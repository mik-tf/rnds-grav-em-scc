"""Interval facts about the two parameter boxes, and explicit rectangles in (Q/M, Lambda M^2) inside them.
Arithmetic: mpmath.iv, 60 digits. Every printed PASS is a strict interval inequality."""
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
import sympy as sp
from mpmath import iv, mp
iv.dps = 60; mp.dps = 60
a, c = sp.symbols('a c')
S = 1+a+c; e2 = a+c+a*c; L = 1/(S**2-e2); M = L*(e2*S-a*c)/2; Q2 = L*a*c*S
km = L*(1-a)*(c-a)*(a+S)/(2*a**2); kp = L*(c-1)*(1-a)*(1+S)/2; kc = L*(c-1)*(c-a)*(c+S)/(2*c**2)
X = sp.sqrt(Q2)/M; Y = 3*L*M**2
fn = lambda e: sp.lambdify((a, c), e, modules=[{'sqrt': iv.sqrt}, 'math'])
FX, FY = fn(X), fn(Y); D = [[fn(sp.diff(e, v)) for v in (a, c)] for e in (X, Y)]
DD = [[[fn(sp.diff(e, v, w)) for w in (a, c)] for v in (a, c)] for e in (X, Y)]
FM, FQ, FL, Fm, Fp, Fc = map(fn, (M, Q2, L, km, kp, kc))
I = lambda x, y: iv.mpf([x, y]); lo = lambda x: mp.mpf(x.a); hi = lambda x: mp.mpf(x.b)
good = True
def say(t, ok):
    global good; good &= bool(ok); print('  %-74s %s' % (t, 'PASS' if ok else 'FAIL'))
def out(v, up, n=9):
    """Decimal with n digits rounded outward (down, or up if up), from the exact value of the binary end point."""
    s, m, e, _ = v._mpf_; q = Fraction(int(m)) * Fraction(2) ** int(e) * (-1 if s else 1)
    if q == 0: return '0'
    c = Context(prec=n, rounding=ROUND_CEILING if up else ROUND_FLOOR)
    return format(c.divide(Decimal(q.numerator), Decimal(q.denominator)), 'f')
def show(t, x): print('  %-28s in [%s, %s]' % (t, out(lo(x), False), out(hi(x), True)))
def box(name, a0, a1, c0, c1, rect, betas, l=2):
    A, C = I(a0, a1), I(c0, c1); print(name, 'r_- in [%s, %s], r_c in [%s, %s]' % (a0, a1, c0, c1))
    m, q2, km_, kp_, kc_ = FM(A, C), FQ(A, C), Fm(A, C), Fp(A, C), Fc(A, C)
    for t, x in (('Q/M', FX(A, C)), ('Lambda M^2', FY(A, C)), ('kappa_-', km_), ('kappa_+', kp_), ('kappa_c', kc_)): show(t, x)
    mu2 = iv.mpf((l-1)*(l+2)); k = mu2*(mu2+2); rt = iv.sqrt(9*m*m+4*q2*mu2)
    for s, beta in betas:
        q = 3*m+s*rt; show('q_%d (l=%d)' % (1 if s > 0 else 2, l), q)
        say('mu^2 r + q > 0 on [r_-, r_c]', lo(mu2*A+q) > 0)
        ws = k/(2*abs(q))/km_; show('|omega_s|/kappa_-', ws); say('omega_s is not in the certified range', lo(ws) > beta)
    # all l: mu^2 r + q_2 > 0 on [r_-, r_c] iff 4 Q^2 < r_- q_1; q_1 increases with l
    say('4Q^2 < r_- q_1(l=2), so mu^2 r + q_2 > 0 for all l >= 2', lo(A*(3*m+rt)-4*q2) > 0)
    # Krawczyk test: every (X, Y) of the rectangle is the image of a point of the box
    am, cm = (mp.mpf(a0)+mp.mpf(a1))/2, (mp.mpf(c0)+mp.mpf(c1))/2; pa, pc = iv.mpf(am), iv.mpf(cm)
    J = mp.matrix(2, 2)
    for i in range(2):
        for j in range(2): J[i, j] = mp.mpf(D[i][j](pa, pc).mid)
    B = J**-1; dA, dC = A-pa, C-pc
    rX, rY = I(rect[0], rect[1]), I(rect[2], rect[3]); r1, r2 = FX(pa, pc)-rX, FY(pa, pc)-rY
    # derivatives over the box in mean value form: value at the centre plus second derivatives times the offsets
    E = [[D[i][j](pa, pc)+DD[i][j][0](A, C)*dA+DD[i][j][1](A, C)*dC for j in range(2)] for i in range(2)]
    G = [[(1 if i == j else 0)-(iv.mpf(B[i, 0])*E[0][j]+iv.mpf(B[i, 1])*E[1][j]) for j in range(2)] for i in range(2)]
    K = [p-(iv.mpf(B[i, 0])*r1+iv.mpf(B[i, 1])*r2)+G[i][0]*dA+G[i][1]*dC for i, p in enumerate((pa, pc))]
    say('rectangle Q/M in [%s, %s], Lambda M^2 in [%s, %s] is inside' % rect, lo(K[0]) > lo(A) and hi(K[0]) < hi(A) and lo(K[1]) > lo(C) and hi(K[1]) < hi(C))
    print('    box centre maps to', mp.nstr(mp.mpf(FX(pa, pc).mid), 12), mp.nstr(mp.mpf(FY(pa, pc).mid), 12))
import json, sys
R = json.load(open(__file__.replace('params.py', 'rectangles.json')))
box('BOX A', '0.9499', '0.9501', '1.999', '2.001', tuple(R['A']), [(1, .6), (-1, .6)])
box('BOX B', '0.29975', '0.30025', '9.4975', '9.5025', tuple(R['B']), [(1, .08)])
box('BOX C', '0.2999975', '0.3000025', '9.499975', '9.500025', tuple(R['C']), [(1, .08), (-1, .08)])
print('ALL PASS' if good else 'SOME FAIL'); sys.exit(0 if good else 1)
