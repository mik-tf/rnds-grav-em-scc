/* cert_gravem_mode.c
 * Standalone C99 interval certificate for purely imaginary, coupled
 * gravito-electromagnetic quasinormal modes (l = 2) on an OPEN BOX of Reissner-Nordstrom-de Sitter
 * black holes with horizons (a, 1, c, -(1+a+c)), a in [a0,a1], c in [c0,c1], and for the
 * nonvanishing of the coefficient W_CH of their non-smooth part at the Cauchy horizon.
 *
 * Arithmetic: IEEE-754 binary64, one rounding mode (upward) for the whole run; [lo,hi] is stored as
 * (-lo, hi). No libm function is called. Quantities marked HEURISTIC are free choices: any value is
 * admissible and only the interval checks that use them matter.
 *
 * METHOD. omega = -i A, A = beta kappa_-. The equation is real. At a horizon r0 put
 * z = (r - r0)/(r - p), p another root of f, and u = |z|^e h(z), h(0) = 1. The power series of h solves h = e0 + K h with K strictly lower
 * triangular. In the weighted space sum |h_n| rho^n < infinity we use a floating approximate
 * inverse of the finite block, the identity on the tail, and the contraction estimate
 * eta = |I - Ainv (I - K)| < 1, uniformly over a tile of parameters. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int bad = 0;                 /* sticky failure flag */
typedef struct { double n, h; } I;  /* [-n, h] */

/* Rounding is set by loading MXCSR directly: 0x1f80 = all exceptions masked, bits 13-14 = 10 (upward).
   No library function takes part in the arithmetic. */
static __attribute__((noinline)) void upward(void) { unsigned m = 0x1f80u | 0x4000u; __asm__ volatile("ldmxcsr %0" : : "m"(m) : "memory"); }
static __attribute__((noinline)) int isup(void) { unsigned m = 0; __asm__ volatile("stmxcsr %0" : "=m"(m) : : "memory"); return (m & 0xe040u) == 0x4000u; }
/* A certified lower (or upper) bound. The hexadecimal number is the exact binary64 value. The decimal in
   brackets has at least 6 digits and is rounded outward: down for ">=", up for "<=". It is read back with
   strtod, and its last digit is moved until it lies strictly outside v or equals the exact decimal
   expansion of v, so it is itself a true bound. */
static int exactdec(const char *b, double v) {
  static char x[1200]; char y[64], *q; snprintf(x, sizeof x, "%.1080f", v); snprintf(y, sizeof y, "%s", b);
  if (strchr(y, 'e')) return 0;
  q = x + strlen(x); while (q > x && q[-1] == '0') *--q = 0; if (q > x && q[-1] == '.') *--q = 0;
  if (strchr(y, '.')) { q = y + strlen(y); while (q > y && q[-1] == '0') *--q = 0; if (q > y && q[-1] == '.') *--q = 0; }
  return !strcmp(x, y); }
static void pb(const char *name, const char *rel, double v) {
  char b[64], f[16], u[16]; int k, e, dir = rel[0] == '>' ? -1 : 1; double w, ulp;
  snprintf(b, sizeof b, "%.17e", v); e = v == 0 ? 0 : atoi(strchr(b, 'e') + 1);
  if (e < -5 || e > 5) snprintf(f, sizeof f, "%%.5e"); else snprintf(f, sizeof f, "%%.%df", 5 - e);
  snprintf(u, sizeof u, "1e%d", e - 5); ulp = strtod(u, 0);
  for (k = 0; k < 8; k++) { snprintf(b, sizeof b, f, v + dir * k * ulp); w = strtod(b, 0);
    if ((dir < 0 ? w < v : w > v) || (w == v && exactdec(b, v))) break; }
  if (k == 8) { printf("RESULT PRINT FAIL\n"); exit(3); }
  printf("  %s %s %a (outward %s)\n", name, rel, v, b); }
static double mx(double a, double b) { return a > b ? a : b; }
static double mn(double a, double b) { return a < b ? a : b; }
static double ab(double a) { return a < 0 ? -a : a; }

/* ---------- real intervals ---------- */
static I pt(double x) { I r; r.n = -x; r.h = x; return r; }
static I iv(double a, double b) { I r; r.n = -a; r.h = b; if (!(a <= b)) bad = 1; return r; }
static double lo(I a) { return -a.n; }
static I add(I a, I b) { I r; r.n = a.n + b.n; r.h = a.h + b.h; return r; }
static I neg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static I sub(I a, I b) { return add(a, neg(b)); }
static I mul(I a, I b) {
    I r; double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = mx(mx(an * bn, ah * bh), mx((-an) * bh, ah * (-bn)));
    r.n = mx(mx(an * (-bn), (-ah) * bh), mx(an * bh, ah * bn));
    if (!(r.h <= 1e300) || !(r.n <= 1e300)) bad = 1;
    return r;
}
static I inv(I a) {
    I r;
    if (!(-a.n > 0 || a.h < 0)) { bad = 1; r.n = r.h = 1e300; return r; }
    r.h = 1.0 / (-a.n); r.n = (-1.0) / a.h;
    if (!(r.h <= 1e300) || !(r.n <= 1e300)) bad = 1;
    return r;
}
static I dv(I a, I b) { return mul(a, inv(b)); }
static I sq(I a) {
    I r; double l = -a.n, h = a.h, m = mx(ab(l), ab(h)), s = mn(ab(l), ab(h));
    r.h = m * m; r.n = (l <= 0 && h >= 0) ? 0.0 : (-s) * s;
    if (!(r.h <= 1e300)) bad = 1;
    return r;
}
static I rat(double p, double q) { return dv(pt(p), pt(q)); }  /* p,q exact integers */
static double mag(I a) { return mx(ab(a.n), ab(a.h)); }
static double mid(I a) { return 0.5 * (a.h - a.n); }
/* square root, upward-tested enclosure */
static double nsqrt(double x) { /* HEURISTIC Newton iteration */
    double y; int k; if (!(x > 0)) return 0;
    y = x > 1 ? x : 1; for (k = 0; k < 200; k++) { double z = 0.5 * (y + x / y); if (ab(z - y) <= 1e-16 * z) break; y = z; }
    return y;
}
static double sqrtup(double x) { /* y with y*y >= x */
    double y, e; if (!(x > 0)) return 0;
    if (!(x < 1e300)) { bad = 1; return x; }
    y = nsqrt(x); e = 1e-16 * y;
    for (;;) { double s = -((-y) * y); if (s >= x) return y; y += e; e *= 2; } /* s = y*y rounded down */
}
static I isqrt(I a) {
    I r; double x = lo(a), y, e; if (!(x > 1e-200 && a.h < 1e300)) { bad = 1; return pt(0); }
    r.h = sqrtup(a.h);
    y = nsqrt(x); e = 1e-16 * y; while (!(y * y <= x)) { y = -((-y) + e); e *= 2; }
    r.n = -y; return r;
}

/* decimal "d.ddd" -> enclosing interval */
static I dec(const char *s) {
    double n = 0, d = 1; int k = 0, dot = 0; if (!*s) exit(2);
    for (; *s; s++) { if (*s == '.') { if (dot++) exit(2); continue; } if (*s < '0' || *s > '9' || ++k > 14) exit(2); n = n * 10 + (*s - '0'); if (dot) d = d * 10; }
    return rat(n, d); }

#define NM 121                /* largest block size */
#define JM (2 * NM + 2)       /* explicit coefficients */
/* ---------- geometry of one tile ---------- */
static I T[4], FT[4], Lc, Mm, Q2, q, lam, km, kp, kc; static int SG;
static I fac(I x, int j) { I r = pt(1); int i; for (i = 0; i < 4; i++) if (i != j) r = mul(r, sub(x, T[i])); return r; }
static void geom(I a, I c, int l) {
    I S = add(add(pt(1), a), c), e2 = add(add(a, c), mul(a, c)), mu2 = pt((double)((l - 1) * (l + 2))), rt;
    Lc = inv(sub(mul(S, S), e2)); Mm = mul(pt(0.5), mul(Lc, sub(mul(e2, S), mul(a, c)))); Q2 = mul(mul(Lc, S), mul(a, c));
    T[0] = a; T[1] = pt(1); T[2] = c; T[3] = neg(S);
    int j; for (j = 0; j < 4; j++) FT[j] = neg(dv(mul(Lc, fac(T[j], j)), sq(T[j])));       /* f'(t) */
    km = neg(mul(pt(0.5), FT[0])); kp = mul(pt(0.5), FT[1]); kc = neg(mul(pt(0.5), FT[2]));
    lam = pt((double)(l * (l + 1)));
    rt = isqrt(add(mul(pt(9), sq(Mm)), mul(pt(4), mul(Q2, mu2))));
    q = SG > 0 ? add(mul(pt(3), Mm), rt) : sub(mul(pt(3), Mm), rt);
}
/* AF[t] = A/f'(t) for A = beta kappa_-, with the common factors of f'(r_-) and f'(t) cancelled by hand */
static I AF[4], EP, EC, EM;
static void rates(I b) {
    I a = T[0], c = T[2], S = neg(T[3]), o = pt(1), h = mul(b, pt(-0.5)), a2 = sq(a), g = sub(c, o);
    AF[0] = h;
    AF[1] = mul(h, neg(dv(mul(sub(c, a), add(a, S)), mul(a2, mul(g, add(o, S))))));
    AF[2] = mul(h, dv(mul(mul(sub(o, a), add(a, S)), sq(c)), mul(a2, mul(g, add(c, S)))));
    AF[3] = mul(h, neg(dv(mul(mul(sub(o, a), sub(c, a)), sq(S)), mul(a2, mul(add(S, o), add(S, c))))));
    EM = AF[0]; EP = neg(AF[1]); EC = AF[2];
}
/* ---------- series at horizon j with exponent e = A/F_j * es ---------- */
static double Mat[NM + 1][NM + 1], Ai[NM + 1][NM + 1];
static I Kk[NM + 1][NM + 1];
static double worst_eta = 0, worst_rem = 0;
static I ipow(I x, int m) { I r = pt(1); while (m-- > 0) r = mul(r, x); return r; }
/* multiply a power series by (1 - s z) or divide it by (1 - s z) */
static void mullin(I *c, I s, int J) { int n; for (n = J; n >= 1; n--) c[n] = sub(c[n], mul(s, c[n - 1])); }
static void divlin(I *c, I s, int J) { int n; for (n = 1; n <= J; n++) c[n] = add(c[n], mul(s, c[n - 1])); }
/* 1/(1 - |s| rho1), needs |s| rho1 < 1 */
static double gmaj(I s, double r1) { I g = sub(pt(1), mul(pt(mag(s)), pt(r1))); if (!(lo(g) > 0)) { bad = 1; return 1e300; } return inv(g).h; }
/* Expansion at the horizon r0 = T[j] in z = (r - r0)/(r - T[b]); u = |z|^e h(z), h(0) = 1.  In this variable
   F = f dz/dr = f'(r0) z (1 - s1 z)(1 - s2 z)/(1 - s0 z)^2, s_t = (T[b] - t)/(r0 - t), s0 = T[b]/r0, and the equation is
   z^2 u'' + z p u' + q u = 0, p = z F'/F, q = -(A z/F)^2 - z (z/F) V_h/(dz/dr).
   Output at r: *hv encloses h, *hd encloses dh/dr, *ez encloses e (dz/dr)/z, for every parameter of the tile;
   heur = 1: plain midpoint recursion only. */
static void series(int j, int b, I e, I rm, int N, int heur, I *hv, I *hd, I *ez) {
    static I p[JM + 1], Ya[JM + 1], V[JM + 1], t1[JM + 1], t2[JM + 1], qq[JM + 1], r[NM + 1], ar[NM + 1]; static double H[NM + 1], sp[JM + 2], sq_[JM + 2];
    I r0 = T[j], tb = T[b], s0, si[2], R, x, zr, cf, den, one = pt(1), v0, v1, v2; int J = 2 * N, n, k, i, m, ns = 0;
    double P1n, Y1, Q1n, ratio, tail, eta, Rt, nar, dmin, rem, s, t, X, rho, rho1, rad, g1, g2, g0;
    s0 = dv(tb, r0); for (i = 0; i < 4; i++) if (i != j && i != b) si[ns++] = dv(sub(tb, T[i]), sub(r0, T[i]));
    x = dv(sub(rm, r0), sub(rm, tb)); zr = dv(sub(r0, tb), sq(sub(rm, tb))); *ez = mul(e, dv(sub(r0, tb), mul(sub(rm, tb), sub(rm, r0))));
    /* radii, HEURISTIC, checked below: |z| < rho < rho1 < radius of convergence */
    rad = 1 / mx(mag(s0), mx(mag(si[0]), mag(si[1]))); X = mag(x); rho = X + 0.15 * (rad - X); rho1 = rho + 0.5 * (rad - rho);
    if (!(X < rho && rho < rho1 && rho1 < rad)) { bad = 1; *hv = *hd = iv(-1e300, 1e300); return; }
    R = pt(rho); cf = dv(sub(r0, tb), FT[j]);
    { I a0 = mul(R, s0), a1 = mul(R, si[0]), a2 = mul(R, si[1]), w0 = one, w1 = one, w2 = one;
      for (n = 0; n <= J; n++) { p[n] = n ? pt(0) : one; Ya[n] = V[n] = t1[n] = t2[n] = pt(0);
        if (n) { w0 = mul(w0, a0); w1 = mul(w1, a1); w2 = mul(w2, a2); p[n] = sub(mul(pt(2), w0), add(w1, w2)); } }
      Ya[0] = AF[j]; mullin(Ya, a0, J); mullin(Ya, a0, J); divlin(Ya, a1, J); divlin(Ya, a2, J);
      v0 = dv(lam, sq(r0)); v1 = neg(dv(q, ipow(r0, 3))); v2 = dv(mul(pt(4), Q2), ipow(r0, 4));
      V[0] = v0; t1[0] = v1; mullin(t1, R, J); divlin(t1, a0, J); t2[0] = v2; mullin(t2, R, J); mullin(t2, R, J); divlin(t2, a0, J); divlin(t2, a0, J);
      for (n = 0; n <= J; n++) V[n] = add(V[n], add(t1[n], t2[n]));
      divlin(V, a1, J); divlin(V, a2, J); }
    for (n = 0; n <= J; n++) { I s2 = pt(0); for (k = 0; k <= n; k++) s2 = add(s2, mul(Ya[k], Ya[n - k]));
        if (n) s2 = add(s2, mul(mul(R, cf), V[n - 1])); qq[n] = neg(s2); }
    /* midpoint solution, HEURISTIC */
    H[0] = 1;
    { double em = mid(e); for (n = 1; n <= N; n++) { double g = 0; for (k = 0; k < n; k++) { double c = -((k + em) * mid(p[n - k]) + mid(qq[n - k])) / (n * (n + 2 * em)); Mat[n][k] = c; g += c * H[k]; } H[n] = g; } }
    if (heur) { double X0 = mid(x) / rho, a0 = 0, a1 = 0; for (n = N; n >= 0; n--) a0 = a0 * X0 + H[n]; for (n = N; n >= 1; n--) a1 = a1 * X0 + n * H[n]; *hv = pt(a0); *hd = pt(a1 / rho * mid(zr)); return; }
    /* tails: sp[m] >= sum_{n>=m} |p_n| rho^n, sq_ the same for q */
    ratio = rho / rho1; tail = 1; for (n = 0; n <= J; n++) tail *= ratio;
    /* majorants on |z| = rho1: the sums of |coefficients| rho1^n */
    g0 = gmaj(s0, rho1); g1 = gmaj(si[0], rho1); g2 = gmaj(si[1], rho1);
    P1n = 2 * (mag(s0) * rho1 * g0) + mag(si[0]) * rho1 * g1 + mag(si[1]) * rho1 * g2;
    Y1 = mag(AF[j]) * ((1 + mag(s0) * rho1) * (1 + mag(s0) * rho1)) * g1 * g2;
    Q1n = Y1 * Y1 + rho1 * mag(cf) * g1 * g2 * (mag(v0) + mag(v1) * (1 + rho1) * g0 + mag(v2) * ((1 + rho1) * (1 + rho1)) * g0 * g0);
    if (!(P1n < 1e300 && Q1n < 1e300 && rho1 > rho)) bad = 1;
    sp[J + 1] = tail * P1n; sq_[J + 1] = tail * Q1n;
    for (n = J; n >= 0; n--) { sp[n] = sp[n + 1] + mag(p[n]); sq_[n] = sq_[n + 1] + mag(qq[n]); }
    /* finite block over the tile */
    for (n = 1; n <= N; n++) { den = mul(pt(n), add(pt(n), mul(pt(2), e))); den = neg(inv(den));
        for (k = 0; k < n; k++) Kk[n][k] = mul(den, add(mul(add(pt(k), e), p[n - k]), qq[n - k])); }
    /* approximate inverse of the unit lower triangular block, HEURISTIC */
    for (k = 0; k <= N; k++) { Ai[k][k] = 1; for (n = k + 1; n <= N; n++) { double g = 0; for (m = k; m < n; m++) g += Mat[n][m] * Ai[m][k]; Ai[n][k] = g; } }
    /* n(n+2e) >= dmin for n >= N+1 */
    dmin = lo(mul(pt(N + 1), sub(pt(N + 1), pt(2 * mag(e))))); if (!(dmin > 0)) bad = 1;
    /* contraction constant: columns k <= N, then k > N */
    eta = 0;
    for (k = 0; k <= N; k++) { double col = 0;
        for (n = k + 1; n <= N; n++) { /* (Ai (I-K) - I)_{nk} */ I g = pt(Ai[n][k]); for (m = k + 1; m <= n; m++) g = sub(g, mul(pt(Ai[n][m]), Kk[m][k])); col += mag(g); }
        col += ((k + mag(e)) * sp[N + 1 - k] + sq_[N + 1 - k]) / dmin; eta = mx(eta, col); }
    /* for k > N, n >= k+1: (k+|e|)/((k+1)(k+1-2|e|)) decreases in k */
    { double d2 = lo(mul(pt(N + 2), sub(pt(N + 2), pt(2 * mag(e))))); eta = mx(eta, ((N + 1 + mag(e)) * sp[1] + sq_[1]) / d2); }
    if (!(eta < 1)) { bad = 1; *hv = *hd = iv(-1e300, 1e300); worst_eta = mx(worst_eta, eta); return; }
    worst_eta = mx(worst_eta, eta);
    /* residual, then first correction Ai r */
    r[0] = pt(0); for (n = 1; n <= N; n++) { I g = pt(-H[n]); for (k = 0; k < n; k++) g = add(g, mul(Kk[n][k], pt(H[k]))); r[n] = g; }
    Rt = 0; for (k = 0; k <= N; k++) Rt += ab(H[k]) * ((k + mag(e)) * sp[N + 1 - k] + sq_[N + 1 - k]) / dmin;
    nar = Rt; for (n = 0; n <= N; n++) { I g = pt(0); for (m = 0; m <= n; m++) g = add(g, mul(pt(Ai[n][m]), r[m])); ar[n] = g; nar += mag(g); }
    rem = Rt + eta * nar / lo(sub(pt(1), pt(eta))); worst_rem = mx(worst_rem, rem);
    /* values: h'(x) on the whole x interval, h at the midpoint plus mean value */
    { I xr = dv(x, R), a1 = pt(0), a0 = pt(0), xm = pt(mid(x)), xs = dv(xm, R), er;
      for (n = N; n >= 1; n--) a1 = add(mul(a1, xr), mul(pt(n), add(pt(H[n]), ar[n])));
      a1 = dv(a1, R);
      X = mag(x); t = dv(pt(X), R).h; if (!(t < 1)) bad = 1;
      s = dv(pt(rem), mul(R, sq(sub(pt(1), pt(t))))).h;                       /* sum n t^(n-1)/rho * rem */
      v0 = add(a1, iv(-s, s)); *hd = mul(v0, zr);
      for (n = N; n >= 0; n--) a0 = add(mul(a0, xs), add(pt(H[n]), ar[n]));
      er = mul(v0, sub(x, xm)); *hv = add(add(a0, er), iv(-rem, rem)); }
}
/* W0 = h_1 (E_2 h_2 + h_2') - h_2 (E_1 h_1 + h_1'), E = e (dz/dr)/z, ' = d/dr: a nonzero real factor times the Wronskian */
static I wron(I E1, I h1, I d1, I E2, I h2, I d2) { return sub(mul(h1, add(mul(E2, h2), d2)), mul(h2, add(mul(E1, h1), d1))); }
static double MP, MC;                /* match points, exact binary numbers */
static I Wmode(I beta, int heur) {   /* smooth at r_+ against smooth at r_c, match at r = MP */
    I h1, d1, h2, d2, E1, E2; rates(beta);
    series(1, 0, EP, pt(MP), 80, heur, &h1, &d1, &E1); series(2, 3, EC, pt(MP), 80, heur, &h2, &d2, &E2);
    return wron(E1, h1, d1, E2, h2, d2); }
static I Wch(I beta, int heur) {     /* smooth at r_+ against smooth at the Cauchy horizon, match at r = MC */
    I h1, d1, h2, d2, E1, E2; rates(beta);
    series(1, 2, EP, pt(MC), 80, heur, &h1, &d1, &E1); series(0, 2, EM, pt(MC), 80, heur, &h2, &d2, &E2);
    return wron(E1, h1, d1, E2, h2, d2); }
/* Usage: cert a0 a1 c0 c1 b0 b1 sign na nc nb d MP MC   (b0,b1: search range for beta; sign +1: q_1, -1: q_2) */
int main(int argc, char **argv) {
    double a0, a1, c0, c1, blo = 9, bhi = 0, wmin = 1e300, chmin = 1e300, kmn = 9e9, kmx = 0, r1 = 9e9, r2 = 0, r3 = 9e9, r4 = 0; int na, nc, nb, i, j, k, ok = 1, sL = 0, sC = 0, kk; I B0, B1;
    if (argc != 14) return 2;
    MP = atof(argv[12]); MC = atof(argv[13]);
    upward(); if (!isup()) return 2;
    a0 = lo(dec(argv[1])); a1 = dec(argv[2]).h; c0 = lo(dec(argv[3])); c1 = dec(argv[4]).h; B0 = dec(argv[5]); B1 = dec(argv[6]);
    SG = atoi(argv[7]); na = atoi(argv[8]); nc = atoi(argv[9]); nb = atoi(argv[10]); if ((SG != 1 && SG != -1) || na < 1 || nc < 1 || nb < 1) return 2;
    printf("BOX a=[%s,%s] c=[%s,%s] beta search=[%s,%s] l=2 sign=%+d tiles=%dx%d beta pieces=%d\n", argv[1], argv[2], argv[3], argv[4], argv[5], argv[6], SG, na, nc, nb);
    for (i = 0; i < na; i++) for (j = 0; j < nc; j++) {
        double al = i ? a0 + (a1 - a0) * i / na : a0, ah = i + 1 < na ? a0 + (a1 - a0) * (i + 1) / na : a1, cl = j ? c0 + (c1 - c0) * j / nc : c0, ch = j + 1 < nc ? c0 + (c1 - c0) * (j + 1) / nc : c1;
        double u = lo(B0), v = B1.h, d = atof(argv[11]), b1, b2, wu; I w1, w2; int s;
        bad = 0;
        geom(pt(mid(iv(al, ah))), pt(mid(iv(cl, ch))), 2);
        wu = mid(Wmode(pt(u), 1)); if (wu * mid(Wmode(pt(v), 1)) > 0) { printf("  no heuristic root\n"); ok = 0; continue; }
        for (k = 0; k < 40; k++) { double m = 0.5 * (u + v); if (mid(Wmode(pt(m), 1)) * wu > 0) u = m; else v = m; }
        b1 = u - d; b2 = v + d; bad = 0;                /* bracket: HEURISTIC, everything below is checked */
        geom(iv(al, ah), iv(cl, ch), 2);
        if (!(lo(km) > 0 && lo(kp) > 0 && lo(kc) > 0 && lo(Q2) > 0 && b1 > 0 && b2 < 0.5)) bad = 1;
        w1 = Wmode(pt(b1), 0); w2 = Wmode(pt(b2), 0);
        if (bad) { ok = 0; printf("  tile %d %d: mode part FAIL eta=%.3g rem=%.3g\n", i, j, worst_eta, worst_rem); continue; }
        s = lo(w1) > 0 && w2.h < 0 ? 1 : (w1.h < 0 && lo(w2) > 0 ? -1 : 0);
        if (!s || (sL && s != sL)) { ok = 0; printf("  tile %d %d: no sign change W1=[%.4g,%.4g] W2=[%.4g,%.4g]\n", i, j, lo(w1), w1.h, lo(w2), w2.h); }
        sL = s; wmin = mn(wmin, mn(mn(ab(lo(w1)), ab(w1.h)), mn(ab(lo(w2)), ab(w2.h))));
        { I A = mul(iv(b1, b2), km), x1 = dv(A, kp), x2 = dv(A, kc); r1 = mn(r1, lo(x1)); r2 = mx(r2, x1.h); r3 = mn(r3, lo(x2)); r4 = mx(r4, x2.h); }
        for (kk = 0; kk < nb; kk++) { double g0 = kk ? b1 + (b2 - b1) * kk / nb : b1, g1 = kk + 1 < nb ? b1 + (b2 - b1) * (kk + 1) / nb : b2; int sc; I w = Wch(iv(g0, g1), 0);
            sc = bad ? 0 : lo(w) > 0 ? 1 : (w.h < 0 ? -1 : 0);
            if (!sc || (sC && sc != sC)) { ok = 0; printf("  tile %d %d piece %d: W_CH=[%.4g,%.4g] bad=%d eta=%.3g\n", i, j, kk, lo(w), w.h, bad, worst_eta); bad = 0; continue; }
            sC = sc; chmin = mn(chmin, mn(ab(lo(w)), ab(w.h))); }
        blo = mn(blo, b1); bhi = mx(bhi, b2); kmn = mn(kmn, lo(km)); kmx = mx(kmx, km.h);
    }
    pb("beta of the mode", ">=", blo); pb("beta of the mode", "<=", bhi); pb("|W0| at both bracket ends", ">=", wmin); pb("|W_CH| over the bracket", ">=", chmin);
    pb("a/kappa_+", ">=", r1); pb("a/kappa_+", "<=", r2); pb("a/kappa_c", ">=", r3); pb("a/kappa_c", "<=", r4); pb("kappa_-", ">=", kmn); pb("kappa_-", "<=", kmx);
    pb("contraction constant eta", "<=", worst_eta); pb("series remainder", "<=", worst_rem);
    printf("  sign of W0 at the lower end %+d, sign of W_CH %+d\n", sL, sC);
    if (!isup()) ok = 0;
    printf("RESULT mode sign=%+d %s\n", SG, ok ? "PASS" : "FAIL"); return ok ? 0 : 1;
}
