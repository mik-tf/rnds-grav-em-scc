"""Independent cross-check of the QNM-free strip on box A. Usage: check_strip_mpmath.py [points] [lmax]
For l = 2, 3 float Chebyshev collocation finds the least damped mode and the least damped oscillating mode;
for l >= 4 the seed is extrapolated linearly in l. Each seed is refined by a secant iteration on the exact
30-digit exterior Wronskian (Frobenius and Taylor series in r) and its damping compared with 3/5 kappa_-.
A consistency check only: it finds modes, it does not exclude them."""
import sys, random
import numpy as np, scipy.linalg as sl
from mpmath import mp, mpf, mpc
from check_mpmath import setup, sol, wr
def cheb(N):
    x = np.cos(np.pi*np.arange(N+1)/N); c = np.ones(N+1); c[0] = c[N] = 2; c *= (-1)**np.arange(N+1)
    X = np.tile(x, (N+1, 1)).T; D = np.outer(c, 1/c)/(X-X.T+np.eye(N+1)); return x, D-np.diag(D.sum(1))
def seeds(P, N=60):
    """u = |r-1|^(-i w/2kp) |r-c|^(-i w/2kc) h, h smooth: quadratic pencil in w after division by (r-1)(c-r)"""
    a, _, c, m = [float(t) for t in P['T']]; L = float(P['L']); x, D = cheb(N); r = (1+c)/2+(c-1)/2*x; D = D*2/(c-1); D2 = D@D
    y = (r-1)*(c-r); G = L*(r-a)*(r-m)/r**2; f = y*G; df = D@f; pr = 1/(2*float(P['kp'])); pc = 1/(2*float(P['kc']))
    # e' = -i w s, s = pr/(r-1) + pc/(r-c); f(f h')' + ... ; y s and (1-f^2 s^2)/y are regular
    ys = pr*(c-r)-pc*(r-1); dG = D@G; ps = y*ys
    fs = G*ys; dfs = D@fs; R = (1-fs)*(1+fs); Rq = np.empty_like(R)
    q1 = np.polynomial.chebyshev.Chebyshev.fit(r, R*r**4, 8, domain=[1, c]).convert(kind=np.polynomial.Polynomial).coef[::-1]
    quo, _ = np.polydiv(q1, np.poly([1, c])*-1.0); Rq = np.polyval(quo, r)/r**4
    lam, q, Q2 = float(P['lam']), float(P['q']), float(P['Q2']); I = np.eye(N+1)
    A0 = np.diag(f)@D2+np.diag(df)@D-np.diag((lam-q/r+4*Q2/r**2)/r**2)
    A1 = -1j*(np.diag(2*fs)@D+np.diag(dfs)); A2 = np.diag(Rq/G)+0j
    Z = np.zeros_like(A0); w = sl.eigvals(np.block([[Z+0j, I], [A0, A1]]), np.block([[I, Z], [Z, -A2]]))
    w = w[np.isfinite(w)]; return w[(w.real >= -1e-9) & (w.imag < 0)]
def W(P, w):
    m = (1+P['T'][2])/2; return wr(sol(P, w*w, 1, -1j*w/(2*P['kp']), m), sol(P, w*w, 2, -1j*w/(2*P['kc']), m))
def refine(P, z):
    """secant iteration on the exact exterior Wronskian from a float seed"""
    w0 = mpc(z); w1 = w0*(1+mpf(10)**-6); f0, f1 = W(P, w0), W(P, w1)
    for _ in range(12):
        if abs(w1-w0) < mpf(10)**-18*abs(w1): return w1, abs(w1-mpc(z)) < mpf('0.02')*abs(w1)
        w0, w1, f0 = w1, w1-f1*(w1-w0)/(f1-f0), f1; f1 = W(P, w1)
    return w1, False
if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2; lmax = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    mp.dps = 30; random.seed(1); bad = cnt = 0; lo = 99
    for i in range(n):
        a, c = mpf(random.uniform(.9499, .9501)), mpf(random.uniform(1.999, 2.001))
        for s in (1, -1):
            hist = []
            for l in range(2, lmax+1):
                P = setup(a, c, l, s); km = P['km']
                if l <= 3:
                    z = seeds(P, 80); z = z[np.argsort(-z.imag)]; cp = z[z.real > float(km)][0]
                    todo = [cp] if cp == z[0] else [z[0], cp]
                else: todo = [2*hist[-1]-hist[-2]]
                for z0 in todo:
                    w, ok = refine(P, z0); v = not ok or -w.imag <= mpf('.6')*km; bad += v; cnt += 1; lo = min(lo, float(-w.imag/km))
                    print('a=%.7f c=%.7f l=%d s=%+d omega/kappa_- = %s %s' % (a, c, l, s, mp.nstr(mpc(w)/km, 12), 'VIOLATION' if v else 'ok'))
                hist.append(w)
    print('modes %d, violations %d, least damping %.6f kappa_-' % (cnt, bad, lo)); sys.exit(1 if bad else 0)
