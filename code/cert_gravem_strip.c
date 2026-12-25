/* cert_gravem_strip.c
 * Standalone C99 interval certificate for the strip Im(omega) > -beta_0 kappa_- free of coupled
 * gravito-electromagnetic quasinormal modes (odd master potentials, all l >= 2) on an OPEN BOX of
 * Reissner-Nordstrom-de Sitter black holes: horizons (a, 1, c, -(1+a+c)), a in [a0,a1], c in [c0,c1].
 *
 * Arithmetic: IEEE-754 binary64, one rounding mode (upward) for the whole run.
 * An interval [lo,hi] is stored as (-lo, hi), so both ends are rounded outward.
 * No transcendental or sqrt libm function is called; the rounding mode is set by inline
 * ldmxcsr and -lm is not linked. exp is an interval Taylor polynomial with an explicit
 * remainder and repeated squaring. Square roots are enclosed by testing squares.
 * Quantities marked HEURISTIC (multipliers, contours, centre lines) are free choices: any
 * value is admissible and only the interval checks that use them matter.
 *
 * UNITS. All frequencies, f, f', kappas are divided by kappa_+ (so the event horizon has surface
 * gravity 1) and x is multiplied by kappa_+. The radial equation keeps its form with
 * Lambda/3 -> Lh = (Lambda/3)/kappa_+ and lambda^2 = l(l+1) -> l(l+1)/kappa_+.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdarg.h>

static int bad = 0;                 /* sticky failure flag */
typedef struct { double n, h; } I;  /* [-n, h] */
typedef struct { I r, i; } C;       /* rectangle */
typedef struct { double x, y; } Z;  /* HEURISTIC complex double */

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
static I hull(double a, double b) { return a < b ? iv(a, b) : iv(b, a); }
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

/* ---------- complex rectangles ---------- */
static C cc(I a, I b) { C r; r.r = a; r.i = b; return r; }
static C cre(I a) { return cc(a, pt(0)); }
static C cadd(C a, C b) { return cc(add(a.r, b.r), add(a.i, b.i)); }
static C csub(C a, C b) { return cc(sub(a.r, b.r), sub(a.i, b.i)); }
static C cmul(C a, C b) { return cc(sub(mul(a.r, b.r), mul(a.i, b.i)), add(mul(a.r, b.i), mul(a.i, b.r))); }
static C cs(I a, C b) { return cc(mul(a, b.r), mul(a, b.i)); }
static I cabs2(C a) { return add(sq(a.r), sq(a.i)); }
static double cmag(C a) { double x = mag(a.r), y = mag(a.i); return sqrtup(x * x + y * y); }
/* 1/z about the midpoint c: |1/z - 1/c| <= rho/(|c|(|c|-rho)) */
static C cinv(C z) {
    double x = mid(z.r), y = mid(z.i), rx, ry, rho, m; C c = cc(pt(x), pt(y)); I d = cabs2(c), t; C o;
    if (!(lo(d) > 0)) { bad = 1; return z; }
    rx = mx(z.r.h - x, z.r.n + x); ry = mx(z.i.h - y, z.i.n + y); rho = sqrtup(rx * rx + ry * ry);
    m = lo(isqrt(d)); t = sub(pt(m), pt(rho));
    if (!(lo(t) > 0)) { bad = 1; return z; }
    o = cc(dv(c.r, d), dv(neg(c.i), d)); rho = dv(pt(rho), mul(pt(m), t)).h;
    o.r.n += rho; o.r.h += rho; o.i.n += rho; o.i.h += rho; return o;
}
/* exp(z) = (sum_{k<=22} (z/64)^k/k!)^64 ; remainder for |z/64|<=1 is < e/23! < 2e-22 */
static C cexpi(C z) {
    C s = cre(pt(1)), u; I e = iv(-2e-22, 2e-22); int k;
    u = cs(pt(1.0 / 64), z);
    if (!(cmag(u) <= 1)) { bad = 1; return z; }
    for (k = 22; k >= 1; k--) { s = cs(inv(pt(k)), cmul(u, s)); s.r = add(s.r, pt(1)); }
    s.r = add(s.r, e); s.i = add(s.i, e);
    for (k = 0; k < 6; k++) { C t; t.r = sub(sq(s.r), sq(s.i)); t.i = mul(pt(2), mul(s.r, s.i)); s = t; }
    return s;
}
static I rexp(double x) { return cexpi(cre(pt(x))).r; }
/* exp of the segment hull [t0,t1]+i[h0,h1] as exp(mid)*exp(rest) */
static C cexpseg(double t0, double t1, double h0, double h1) {
    double tm = 0.5 * (t0 + t1), hm = 0.5 * (h0 + h1);
    C m = cexpi(cc(pt(tm), pt(hm)));
    C d = cexpi(cc(sub(hull(t0, t1), pt(tm)), sub(hull(h0, h1), pt(hm))));
    return cmul(m, d);
}

/* ---------- HEURISTIC complex doubles ---------- */
static Z z_(double x, double y) { Z a; a.x = x; a.y = y; return a; }
static Z zadd(Z a, Z b) { return z_(a.x + b.x, a.y + b.y); }
static Z zmul(Z a, Z b) { return z_(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x); }
static Z zs(double s, Z a) { return z_(s * a.x, s * a.y); }
static Z zinv(Z a) { double d = a.x * a.x + a.y * a.y; return z_(a.x / d, -a.y / d); }
static double zab(Z a) { return nsqrt(a.x * a.x + a.y * a.y); }
static Z zsqrt(Z a) { double m = zab(a), u = nsqrt(0.5 * (m + ab(a.x))), v = u > 0 ? a.y / (2 * u) : 0;
    return a.x >= 0 ? z_(u, v) : (a.y >= 0 ? z_(ab(v), u) : z_(ab(v), -u)); }
static Z cmid(C a) { return z_(mid(a.r), mid(a.i)); }
/* ---------- geometry of one parameter box ---------- */
static I N2_, N1_, N0_; /* K2, K1, K0 divided by U_c */
static int SG = 1, TM = 0;        /* SG = +1: root q_1 > 0; SG = -1: root q_2 < 0 */
static I MP, QP, IRP, IRP2;       /* M, Q^2, 1/r_ph, 1/r_ph^2 */
static I QL, RH1, RH2, BF, CT1;   /* q/sqrt(Leff), q/Leff, 4Q^2/Leff, min_[1,c] B / Leff, QL sqrt(X/kappa_+) */
static I pa, pc, OA, CA, KJ, S, KP, Lh, B1, S1, C1, KCh, AL, SC2, RP, Q2h, eT, K2, K1, K0; static double AM = 0;
/* functions of the horizon variable E (E=(r-1)/(c-r) on side 0, its inverse on side 1). E=exp(2x) asymptotics:
   ro=1/r, iJ = d log E/dx, fE = f/E, fp = f'(r) = iJ oW, dl = d log J/d log E (all scaled); iJu = kappa_+ iJ (unscaled) */
static I isect(I a, I b) { I r; r.n = mn(a.n, b.n); r.h = mn(a.h, b.h); if (!(lo(r) <= r.h)) bad = 1; return r; }
typedef struct { C ro, r, iJ, fE, fp, dl, oW, iJu; } G;
static G geo(int side, C E) {
    G g; C one = cre(pt(1)), o = cinv(cadd(one, E)), q, Eq, u, v, w, W; I cm = sub(pc, pt(1)), ic = inv(pc), i1s = inv(add(pt(1), S));
    if (!side) {
        q = cinv(cadd(one, cs(pc, E))); Eq = cs(ic, csub(one, q)); g.ro = cadd(cre(ic), cs(sub(pt(1), ic), q)); g.r = csub(cre(pc), cs(cm, o));
        u = cadd(cre(OA), cs(CA, E)); v = csub(one, cs(S1, Eq)); w = cinv(v);
        g.iJu = cs(KJ, cmul(cmul(u, q), v)); g.iJ = cs(pt(2), cmul(cmul(cadd(one, cs(B1, E)), q), v)); u = cinv(u);
        g.dl = cmul(E, csub(cs(S1, cmul(cmul(q, q), w)), cs(mul(C1, pa), cmul(q, u))));
        W = cs(C1, cmul(E, u));
    } else {
        q = cinv(cadd(cre(pc), E)); g.ro = csub(one, cs(cm, q)); g.r = cadd(one, cs(cm, o));
        u = cadd(cre(CA), cs(OA, E)); v = csub(one, cs(S1, q)); w = cinv(v);
        g.iJu = cs(KJ, cmul(cmul(u, q), v)); g.iJ = cs(pt(2), cmul(cmul(cadd(cre(B1), E), q), v)); u = cinv(u);
        g.dl = cmul(E, csub(cs(mul(C1, pa), cmul(q, u)), cs(S1, cmul(cmul(q, q), w))));
        W = cs(C1, cmul(E, u));
    }
    W = cadd(W, cs(cm, cmul(cmul(E, o), csub(cs(i1s, cmul(g.ro, w)), cs(pt(2), g.ro)))));
    g.fE = cs(cm, cmul(cmul(o, o), g.iJ));
    W = cadd(W, side ? csub(E, one) : csub(one, E)); g.oW = cmul(o, W); g.fp = cmul(g.iJ, g.oW);
    return g;
}
static double sing(int side) { return side ? 1.0 : lo(inv(B1)); } /* first singular modulus in E (negative real axis) */
/* returns 0 on failure. beta = bp/bq */
static int init(double a0, double a1, double c0, double c1, double bp, double bq) {
    I a, c, L, N, am, r0, x, y; 
    a = pa = iv(a0, a1); c = pc = iv(c0, c1); S = add(pt(1), add(a, c));
    { I d = add(add(pt(1), mul(c, add(pt(1), c))), mul(a, add(add(pt(1), a), c))); L = inv(d); }
    N = sub(mul(add(add(a, c), mul(a, c)), S), mul(a, c));
    am = sub(pt(1), a); C1 = sub(c, pt(1)); x = add(pt(1), inv(S)); /* (1+s)/s */
    KP = mul(mul(mul(pt(0.5), L), C1), mul(am, add(pt(1), S)));
    OA = am; CA = sub(c, a); KJ = mul(L, mul(C1, add(pt(1), S)));
    Lh = dv(pt(2), mul(C1, mul(am, add(pt(1), S))));
    B1 = add(pt(1), dv(C1, am)); S1 = dv(C1, x);
    KCh = mul(B1, dv(add(pt(1), dv(S, c)), mul(c, add(pt(1), S))));
    AL = mul(rat(bp, bq), dv(mul(sub(c, a), add(a, S)), mul(sq(a), mul(C1, add(pt(1), S))))); AM = AL.h;
    Q2h = mul(Lh, mul(a, mul(c, S)));
    { /* photon sphere: root of r^2 - (3/2) M2 r + 2 Q2, mean value form in (a,c) */
      double ma = mid(a), mc = mid(c); I A = pt(ma), Cc = pt(mc), Sm = add(pt(1), add(A, Cc)), Lm, m, q, La, Lc, Na, Nc, Ma, Mc, Qa, Qc, den, box; int k;
      Lm = inv(add(add(pt(1), mul(Cc, add(pt(1), Cc))), mul(A, add(add(pt(1), A), Cc))));
      m = mul(rat(3, 2), mul(Lm, sub(mul(add(add(A, Cc), mul(A, Cc)), Sm), mul(A, Cc)))); q = mul(pt(2), mul(Lm, mul(A, mul(Cc, Sm))));
      r0 = mul(pt(0.5), add(m, isqrt(sub(sq(m), mul(pt(4), q)))));
      La = neg(mul(sq(L), add(S, a))); Lc = neg(mul(sq(L), add(S, c)));
      Na = add(mul(add(pt(1), c), S), add(a, mul(a, c))); Nc = add(mul(add(pt(1), a), S), add(c, mul(a, c)));
      Ma = add(mul(La, N), mul(L, Na)); Mc = add(mul(Lc, N), mul(L, Nc));
      x = mul(a, mul(c, S)); Qa = add(mul(La, x), mul(L, add(mul(c, S), mul(a, c)))); Qc = add(mul(Lc, x), mul(L, add(mul(a, S), mul(a, c))));
      /* direct (wide) enclosure of the root over the box, then one mean value step */
      m = mul(rat(3, 2), mul(L, N)); q = mul(pt(2), mul(L, x)); box = mul(pt(0.5), add(m, isqrt(sub(sq(m), mul(pt(4), q)))));
      for (k = 0; k < 3; k++) { I ra, rc, n; den = sub(mul(pt(2), box), m); if (!(lo(den) > 0)) return 0;
        ra = dv(sub(mul(mul(rat(3, 2), Ma), box), mul(pt(2), Qa)), den); rc = dv(sub(mul(mul(rat(3, 2), Mc), box), mul(pt(2), Qc)), den);
        n = add(r0, add(mul(ra, sub(a, A)), mul(rc, sub(c, Cc)))); box = iv(mx(lo(n), lo(box)), mn(n.h, box.h)); }
      RP = box; if (!(lo(RP) > 1 && RP.h < lo(c) && sub(m, RP).h < 1)) return 0; }
    eT = dv(sub(RP, pt(1)), sub(c, RP));
    { double rm = mid(RP); I r = pt(rm), r2 = sq(r), k2, k1, k0, u, d; int k;
      u = mul(mul(mul(Lh, sub(r, pt(1))), sub(c, r)), dv(mul(sub(r, a), add(r, S)), sq(r2))); SC2 = u;
      for (k = 0; k < 4; k++) { k2 = neg(add(Lh, SC2)); k1 = mul(mul(pt(2), RP), k2); k0 = dv(Q2h, sq(RP)); d = dv(add(mul(k2, r2), add(mul(k1, r), k0)), sq(r2));
        d = sub(u, mul(sq(sub(r, RP)), d)); if (k) d = iv(mx(lo(d), lo(SC2)), mn(d.h, SC2.h)); else { d.n = d.n > 0 ? d.n : d.n; }
        SC2 = d; if (k == 0) { /* rigorous start: U_c by direct evaluation on RP */
            y = RP; SC2 = mul(mul(mul(Lh, sub(y, pt(1))), sub(c, y)), dv(mul(sub(y, a), add(y, S)), sq(sq(y)))); } } }
    K2 = neg(add(Lh, SC2)); K1 = mul(mul(pt(2), RP), K2); K0 = dv(Q2h, sq(RP));
    { I b = sub(RP, pt(1)), q = dv(sq(sq(RP)), mul(mul(b, sub(c, RP)), mul(sub(RP, a), add(RP, S)))); N2_ = neg(add(q, pt(1))); N1_ = mul(mul(pt(2), RP), N2_); N0_ = dv(mul(q, mul(a, mul(c, S))), sq(RP)); }
    MP = mul(pt(0.5), mul(L, N)); QP = mul(L, mul(a, mul(c, S))); IRP = inv(RP); IRP2 = sq(IRP);
    if (bad || !(AM < lo(KCh)) || !(lo(AL) > 0)) return 0;
    return 1;
}
/* ---------- C1, C2, C3: weighted positivity on a complex contour ----------
 * u_xx = (V-w^2)u, contour dx = q dt, q = J*om. For T = Re((Gm/J) u_x conj u) + sig p |u|^2,
 * dT/dt >= sig^2 g |u|^2 with g = g0 + d G1 + d^2 G2, d = 1/sig.                          */
typedef struct { C Mq, Gi, Gm, Gp; I p, dp; } W; /* G*om, G/om, G, G'/om */
/* Gravito-electromagnetic data. The potential is V = (f/r^2) B(r), B = lam^2 - q/r + 4Q^2/r^2, written as
 * V = (f/r^2) (Leff + q (1/r_ph - 1/r) + 4Q^2 (1/r^2 - 1/r_ph^2)), Leff = B(r_ph).
 * TM = 1 (C1, C2): the q part is first order in d = 1/sigma, the 4Q^2 part second order.
 * TM = 3 (C3): V = (f/r^2) Leff FR, FR = 1 + RH1 (1/r_ph - 1/r) + RH2 (1/r^2 - 1/r_ph^2). */
static double cellg(const W *w, const G *g, C XU, C E, int orient, I d0, double *G1out) {
    double m = 1e9; int j; C iJ2 = cmul(g->iJ, g->iJ), c, dl = orient > 0 ? g->dl : csub(cre(pt(0)), g->dl), U2; I A, iA, g0, T1;
    A = cmul(w->Gi, iJ2).r; if (!(lo(A) > 0)) return -9; iA = inv(A);
    c = cmul(csub(w->Gp, cmul(w->Gm, dl)), iJ2);
    { C U = cmul(cmul(g->fE, E), cmul(g->ro, g->ro)), r2 = cmul(g->ro, g->ro); if (TM == 1) { T1 = mul(CT1, cmul(w->Mq, cmul(U, csub(cre(IRP), g->ro))).r); U2 = cs(mul(pt(4), Q2h), cmul(U, csub(r2, cre(IRP2)))); } else { T1 = pt(0); U2 = cre(pt(0)); } }
    XU.r = sub(XU.r, pt(1)); g0 = sub(cmul(w->Mq, XU).r, mul(sq(w->p), iA));
    for (j = 0; j < 2; j++) {
        I a = mul(AL, iv(0.5 * j, 0.5 * (j + 1))), G1, G2; double K, b;
        G1 = add(T1, sub(sub(w->dp, mul(mul(pt(2), a), w->Mq.i)), mul(mul(w->p, c.r), iA)));
        G2 = sub(add(cmul(w->Mq, U2).r, mul(sq(a), w->Mq.r)), mul(mul(pt(0.25), cabs2(c)), iA));
        K = -(G1.n + d0.h * mx(G2.n, 0)); if (G1out) *G1out = mn(*G1out, K);
        b = -(g0.n + d0.h * mx(-K, 0)); m = mn(m, b);
    }
    return m;
}
static C FR(const G *g) { return cadd(cre(pt(1)), cadd(cs(RH1, csub(cre(IRP), g->ro)), cs(RH2, csub(cmul(g->ro, g->ro), cre(IRP2))))); }
static C zc(Z a) { return cc(pt(a.x), pt(a.y)); }
static C zhull(Z a, Z b) { return cc(hull(a.x, b.x), hull(a.y, b.y)); }
static C zdiff(Z a, Z b, double t0, double t1) { I d = inv(sub(pt(t1), pt(t0))); return cc(mul(sub(pt(b.x), pt(a.x)), d), mul(sub(pt(b.y), pt(a.y)), d)); }

#define NMAX 60000
static double T_[NMAX], H_[NMAX], P_[NMAX];
/* ---------- C4, C5: Riccati tubes ----------
 * y = distance coordinate away from the horizon, s=+1 left, -1 right, t=log E (or log(E/eps)).
 * mode 0: u_y/u = -iw + f p,             p_t = J[lam2/r^2 + f'/r - (s f'-2iw)p - f p^2]
 * mode 1: u_y/u = -iw + (f/eps) p,       p_t = J[1/r^2 + eps f'/r - (s f'-2iw)p - (f/eps)p^2], E = eps e^t
 * All modes are in units kappa_+ = 1 (w, f, J). Mode 0 carries p*kappa_+, lam2 = l(l+1), and the shifted
 * start E = eps e^t, eps = kappa_+/KPm on the left and KPm/kappa_+ on the right, so that E_L E_R = 1 at t_L = -t_R.
 * mode 2: l=0, u_y/u = -iw + s f/r + w f p, p_t = J[2is/r - (s f'-2iw)p - 2s f p/r - w f p^2]   */
typedef struct { I k0, sf, J, jf, jfr; } Tc;
typedef struct { double k0, sf, J, jf, jfr; } Td;
typedef struct { int mode, side, n; double t0, t1, h; Tc *c, tail; Td *d; I fend, Vend; } Tube;
static double KPm; /* one fixed double near kappa_+ */
static I ekap(int side, I z) { return side ? mul(z, dv(pt(KPm), sq(KP))) : dv(z, pt(KPm)); } /* E/kappa_+ in mode 0 */
static I TQ; /* mode 0: q ; mode 1: q/lam^2 */
static Tc tcoef(int mode, int side, I lam2, I eps, I z) {
    Tc o; I E = mul(eps, z); G g = geo(side, cre(E)); I J = inv(g.iJ.r), ro = g.ro.r, s = pt(side ? -1 : 1), o1 = inv(add(pt(1), E));
    o.J = J; o.sf = mul(s, g.oW.r); o.jf = mul(mul(C1, sq(o1)), mode ? z : ekap(side, z)); o.jfr = mul(mul(pt(2), s), mul(o.jf, ro));
    { I r2 = sq(ro), a = mul(J, r2); /* mode 0: lam2 - q/r + 4Q^2/r^2; mode 1: the same divided by lam^2 = kappa_+/eps, 4Q^2 eps/kappa_+ = 4 Q2h eps */
      o.k0 = mul(a, add(sub(mode ? pt(1) : lam2, mul(TQ, ro)), mul(mul(pt(4), mode ? mul(Q2h, eps) : QP), r2))); }
    return o;
}
static Tube *mktube(int mode, int side, I lam2, I eps, double t0, double t1, int n) {
    Tube *T = malloc(sizeof *T); int i; double h = (t1 - t0) / n; I z0, z1; T->mode = mode; T->side = side; T->n = n; T->t0 = t0; T->t1 = t1;
    T->c = malloc(n * sizeof(Tc)); T->d = malloc((2 * n + 1) * sizeof(Td));
    z0 = rexp(t0); T->tail = tcoef(mode, side, lam2, eps, iv(0, z0.h));
    for (i = 0; i <= 2 * n; i++) { double t = i == 2 * n ? t1 : t0 + 0.5 * h * i; I z = rexp(t); Tc q = tcoef(mode, side, lam2, pt(mid(eps)), z); Td *d = T->d + i;
        d->k0 = mid(q.k0); d->sf = mid(q.sf); d->J = mid(q.J); d->jf = mid(q.jf); d->jfr = mid(q.jfr);
        if (i % 2 == 0 && i) { z1 = z; T->c[i / 2 - 1] = tcoef(mode, side, lam2, eps, iv(lo(z0), z1.h)); z0 = z1; } }
    T->h = h; { I E = mul(eps, z0); G g = geo(side, cre(E)); T->fend = mul(g.fE.r, mode ? z0 : ekap(side, z0));
      /* mode 1 only: lam^2 (f/r^2)(1-KH eps), min_[1,c](B/lam^2) (lam^2 f/r^2), a lower bound of V that is unimodal on [1,c] */
      T->Vend = mul(mul(T->fend, sq(g.ro.r)), SG > 0 ? add(sub(pt(1), TQ), mul(mul(pt(4), Q2h), eps)) : pt(1)); }
    return T;
}
static void fr(Tube *T) { free(T->c); free(T->d); free(T); }
static Z rhs(const Td *d, int mode, Z w, Z p) { /* HEURISTIC */
    Z k1 = z_(-d->sf - 2 * d->J * w.y, 2 * d->J * w.x), k2 = z_(-d->jf, 0), k0 = z_(d->k0, 0);
    if (mode == 2) { k1.x -= d->jfr; k2 = zs(-d->jf, w); k0 = z_(0, d->k0); }
    return zadd(k0, zmul(p, zadd(k1, zmul(k2, p))));
}
/* enclosure data on one cell: defect, log-norm, quadratic coefficient */
static void cellr(const Tc *q, int mode, C w, C c, C dc, double *def, double *mu, double *be) {
    C k1 = cc(sub(neg(q->sf), mul(mul(pt(2), q->J), w.i)), mul(mul(pt(2), q->J), w.r)), k2, k0, l, d;
    if (mode == 2) { k1.r = sub(k1.r, q->jfr); k2 = cs(neg(q->jf), w); k0 = cc(pt(0), q->k0); }
    else { k2 = cre(neg(q->jf)); k0 = cre(q->k0); }
    l = cmul(k2, c); d = csub(cadd(k0, cmul(c, cadd(k1, l))), dc); *def = cmag(d);
    *mu = add(k1.r, mul(pt(2), l.r)).h; *be = cmag(k2);
}
/* integrates; result: centre and radius at the end. w = box [s0,s1] - i[a0,a1] */
static int tube(const Tube *T, double s0, double s1, double a0, double a1, Z *cend, double *Rend) {
    C w = cc(iv(s0, s1), iv(-a1, -a0)); Z wm = z_(0.5 * (s0 + s1), -0.5 * (a0 + a1)), c, c1; int i, k; double R, def, mu, be, B, h = 0;
    { const Tc *q = &T->tail; C K0, K1, p0;
      K1 = cc(sub(neg(q->sf), mul(mul(pt(2), q->J), w.i)), mul(mul(pt(2), q->J), w.r)); K0 = T->mode == 2 ? cc(pt(0), q->k0) : cre(q->k0);
      if (T->mode == 2) K1.r = sub(K1.r, q->jfr);
      p0 = csub(cre(pt(0)), cmul(K0, cinv(K1))); /* contains the horizon value for every w in the box */
      if (bad) { bad = 0; return 0; }
      c = cmid(p0); { C df = csub(p0, zc(c)); B = cmag(df); }
      cellr(q, T->mode, w, zc(c), cre(pt(0)), &def, &mu, &be);
      if (!(mu < 0)) return 0;
      /* any radius B >= |p0-c| with def+mu*B+be*B*B < 0 is a valid ball; B must exceed def/(-mu), so start there */
      B = mx(B, 1.02 * def / -mu + 1e-12);
      for (k = 0; k < 60; k++) { if (def + mu * B + be * B * B < 0) break; B = B * 1.05 + 1e-12; }  /* upper bound of the field at |e|=B is negative */
      if (!(def + mu * B + be * B * B < 0)) return 0;
      R = B; }
    for (i = 0; i < T->n; i++) {
        const Td *d = T->d + 2 * i; double t0 = i ? T->t0 + 0.5 * T->h * (2 * i) : T->t0, t1 = i == T->n - 1 ? T->t1 : T->t0 + 0.5 * T->h * (2 * i + 2); Z k1, k2, k3, k4; double hh = t1 - t0, y, g, ex, ph; C dc;
        k1 = rhs(d, T->mode, wm, c); k2 = rhs(d + 1, T->mode, wm, zadd(c, zs(hh / 2, k1))); k3 = rhs(d + 1, T->mode, wm, zadd(c, zs(hh / 2, k2))); k4 = rhs(d + 2, T->mode, wm, zadd(c, zs(hh, k3)));
        c1 = zadd(c, zs(hh / 6, zadd(zadd(k1, k4), zs(2, zadd(k2, k3))))); if (!(zab(c1) < 1e9)) return 0;
        dc = zdiff(c, c1, t0, t1); cellr(T->c + i, T->mode, w, zhull(c, c1), dc, &def, &mu, &be);
        h = sub(pt(t1), pt(t0)).h; y = mx(mu * h, mu * lo(sub(pt(t1), pt(t0)))); if (!(ab(y) < 0.5)) return 0;
        /* e^y <= 1+y+y^2, (e^y-1)/y <= 1+y/2+y^2/4 for |y|<=1/2 */
        ex = 1 + y + y * y; ph = 1 + y / 2 + y * y / 4; B = R * 1.05 + 2 * h * def + 1e-14;
        for (k = 0; k < 8; k++) { g = def + be * B * B; if (R * mx(1, ex) + g * h * mx(1, ph) <= B) break; B *= 1.3; }
        if (k == 8 || !(R * mx(1, ex) + g * h * mx(1, ph) <= B)) return 0;
        R = R * ex + g * h * ph; c = c1; if (bad) { bad = 0; return 0; } if (!(R < 1e7)) return 0;
    }
    *cend = c; *Rend = R; return 1;
}
/* matching function. returns lower bound for |W|; ctr,rad describe a disc containing W */
static double match(const Tube *L, const Tube *Rr, double s0, double s1, double a0, double a1, Z *ctr, double *rad) {
    Z cl, cr; double rl, rr, m; C w = cc(iv(s0, s1), iv(-a1, -a0)), S, Wb; I r;
    if (!tube(L, s0, s1, a0, a1, &cl, &rl) || !tube(Rr, s0, s1, a0, a1, &cr, &rr)) return -9;
    S = cs(L->fend, cadd(zc(cl), zc(cr)));
    if (L->mode == 2) Wb = cadd(S, cc(pt(0), pt(-2))); else Wb = cadd(S, cc(mul(pt(2), w.i), mul(pt(-2), w.r)));
    r = mul(L->fend, add(pt(rl), pt(rr))); if (bad) { bad = 0; return -9; }
    if (ctr) { *ctr = cmid(Wb); { C df = csub(Wb, zc(*ctr)); *rad = cmag(df) + r.h; } }
    { double x = mx(0, mx(-Wb.r.n, -Wb.r.h)), y = mx(0, mx(-Wb.i.n, -Wb.i.h)); I d = add(sq(pt(x)), sq(pt(y))); if (!(lo(d) > 0)) return -9; m = lo(sub(isqrt(d), r)); }
    if (bad) { bad = 0; return -9; }
    return m;
}

/* ---------- one-sided contour certificate (C1, C2, C3) ----------
 * E = Ee z, z = exp(t + i h(t)), t <= 0, h(0) = 0, h piecewise linear, om = 1 + i h'.
 * lam^2 f/(sigma^2 r^2) = Xe fE z ro^2. T = Re((G/J) u_t conj u) + sigma P |u|^2, P <= 0, P(0) = 0,
 * G piecewise linear and equal to a prescribed value at t = 0. Positivity of every cell gives T(0) > 0.
 * near = 1 (C1): on |t| <= NT/1024 the contour is exactly h = k t and G om = i exactly.              */
#define NNEAR 320
typedef struct { double phi1, r1, phi2, r2, te, th, gw, k; } Cfg; /* HEURISTIC parameters; angles in radians */
static C GN_[NMAX];
static double hatan(double x) { double y, s; int j; for (j = 0; j < 4; j++) x = x / (1 + nsqrt(1 + x * x)); y = x * x; s = x * (1 - y * (1.0 / 3 - y * (0.2 - y * (1.0 / 7 - y / 9)))); return 16 * s; }
static double harg(Z a) { double p = 3.14159265358979; double r = zab(a), t = r + a.x; if (!(t > 1e-9 * r)) return p; t = 2 * hatan(a.y / t); return t < 0 ? t + 2 * p : t; } /* in [0,2pi) */
static double sm(double x) { return x <= 0 ? 0 : x >= 1 ? 1 : x * x * (3 - 2 * x); }
static I XR; static int XRon; /* C1, C2: X = XR/U_c, and X U = XR (1 + (r-r_c)^2 (K2 r^2+K1 r+K0)/(U_c r^4)) */
static double wcell, wt; /* where the last certificate failed */
static double cont(int side, int near, I Ee, I Xe, I X, I d0, const Cfg *cf, double k0, Z *Gj, int setG, int n, double *nm, double *hmax) {
    int nn = near ? NNEAR : 0, N, i, n1; double t1 = near ? 0.3125 : 0, m = 9, slope = k0, ph0 = 0, TE = 14; Z Em = z_(mid(Ee), 0), Xm = z_(mid(Xe), 0); C ii = cc(pt(0), pt(1)), Gnear = cre(pt(0));
    n1 = 3 * n / 4; N = nn + n; if (N + 1 >= NMAX) return -9;
    if (near) Gnear = cmul(ii, cinv(cc(pt(1), pt(k0))));
    for (i = 0; i <= N; i++) { int j = N - i; double t; if (j <= nn) t = j / 1024.0; else if (j - nn <= n1) t = t1 + (4 - t1) * (j - nn) / n1; else t = 4 + (TE - 4) * (j - nn - n1) / (n - n1); T_[i] = -t; }
    H_[N] = 0;
    for (i = N; i >= 0; i--) {
        double t = -T_[i], A, B0, x; C z = cexpi(cc(pt(T_[i]), pt(H_[i]))), E = cs(pt(Em.x), z); G g = geo(side, E); Z J = zinv(cmid(g.iJ)), J2 = zmul(J, J), D, om, q2, s, M;
        D = zmul(Xm, cmid(cmul(cmul(g.fE, z), cmul(g.ro, g.ro)))); if (TM == 3) D = zmul(D, cmid(FR(&g))); D = z_(1 - D.x, -D.y);
        if (XRon && t < 3) { /* centred form at midpoints */
            Z e = zmul(cmid(csub(z, cre(pt(1)))), zinv(cmid(cadd(cre(pt(1)), E)))), r2 = cmid(cmul(g.ro, g.ro)), rr = cmid(g.r); double xm = mid(XR);
            e = zs(mid(C1) * Em.x / (1 + Em.x), e); D = zadd(zs(mid(N2_), zmul(rr, rr)), zadd(zs(mid(N1_), rr), z_(mid(N0_), 0)));
            D = zs(xm, zmul(zmul(D, zmul(r2, r2)), zmul(e, e))); D = z_(1 - xm - D.x, -D.y); }
        D = zmul(D, J2);
        if (i == N - nn) { om = z_(1, k0); ph0 = harg(zmul(D, zmul(om, om))); if (!near && k0 == 0) ph0 = 3.14159265358979; }
        if (i <= N - nn) { double ph = ph0 + (cf->phi1 - ph0) * sm((t - t1) / cf->r1) + (cf->phi2 - cf->phi1) * sm((t - t1 - cf->r1) / cf->r2); Z e = cmid(cexpi(cc(pt(0), pt(ph)))), v; double a = zab(D);
            v = zmul(e, z_(D.x / a, -D.y / a)); slope = 1 + v.x > 1e-3 ? v.y / (1 + v.x) : 4; if (slope > 4) slope = 4; if (slope < -4) slope = -4; if (i == N - nn) slope = k0; }
        om = z_(1, slope); q2 = zmul(D, zmul(om, om)); s = zsqrt(zs(-1, q2)); if (s.x < 0) s = zs(-1, s);
        M = zmul(zmul(zmul(om, om), J2), zinv(s)); x = zab(M); M = zs(1 / x, M);
        if (near) { x = sm((t - t1) / cf->gw); M = zadd(z_(0, 1 - x), zs(x, M)); M = zs(1 / zab(M), M); }
        /* A = Re(M/(om J)^2), B0 = Re(M (XU-1)) */
        { Z o2 = zmul(om, om), iJ2 = zinv(J2); A = zmul(M, zinv(zmul(o2, J2))).x; B0 = -zmul(M, zmul(D, iJ2)).x; }
        P_[i] = i == N ? 0 : -cf->th * nsqrt(mx(A * B0, 0));
        if (near && i >= N - nn) GN_[i] = Gnear;
        else { Z Gv = zmul(M, zinv(om)); if (i == N && !near) { if (setG) *Gj = Gv; else Gv = *Gj; } GN_[i] = zc(Gv); }
        if (i > 0) H_[i - 1] = i > N - nn ? k0 * T_[i - 1] : H_[i] + slope * (T_[i - 1] - T_[i]);
    }
    *hmax = 0;
    for (i = N - 1; i >= -1; i--) {
        W w; G g; C z, E, om, io, GH; double r; int a = i < 0 ? 0 : i, b = i + 1, nr = near && i >= N - nn; wcell = i; wt = T_[a];
        if (i >= 0) { I dt = inv(sub(pt(T_[b]), pt(T_[a]))); z = cexpseg(T_[a], T_[b], H_[a], H_[b]); om = nr ? cc(pt(1), pt(k0)) : cc(pt(1), mul(sub(pt(H_[b]), pt(H_[a])), dt)); io = cinv(om);
            GH = cc(iv(mn(lo(GN_[a].r), lo(GN_[b].r)), mx(GN_[a].r.h, GN_[b].r.h)), iv(mn(lo(GN_[a].i), lo(GN_[b].i)), mx(GN_[a].i.h, GN_[b].i.h)));
            w.Gp = nr ? cre(pt(0)) : cmul(cs(dt, csub(GN_[b], GN_[a])), io); w.dp = mul(sub(pt(P_[b]), pt(P_[a])), dt); }
        else { /* z = exp(t+ih), t <= T_[0], constant slope and multiplier */
            double R = rexp(T_[0]).h; z = cc(iv(-R, R), iv(-R, R)); om = cc(pt(1), pt(slope)); io = cinv(om); GH = GN_[0]; w.Gp = cre(pt(0)); w.dp = pt(0);
            if (!(lo(sub(pt(slope), mul(pt(AM), d0))) > 0)) return -9; }
        w.Gm = GH; w.Mq = nr ? ii : cmul(GH, om); w.Gi = cmul(GH, io); w.p = hull(P_[a], P_[b]);
        E = cs(Ee, z); g = geo(side, E);
        if (i < 0 || ab(H_[a]) >= 3.14 || ab(H_[b]) >= 3.14) { if (!(cmag(E) < sing(side) * (1 - 1e-9))) return -8; } else *hmax = mx(*hmax, ab(H_[a]));
        if (nr) { /* U - U_c = (r-r_c)^2 (K2 r^2+K1 r+K0)/r^4 and M = i, so Re(M(XU-1)) = -X Im(U-U_c) */
            I ts = iv(T_[a], T_[b]), A, kap; C zz = cs(ts, om), ph, e, fac, D, om2 = cmul(om, om); double q = cmag(zz), rem = mul(mul(sq(pt(q)), rat(1, 6)), rexp(q)).h, K1m = 9;
            /* (e^z-1)/z on side 0, (1-e^{-z})/z e^{z}.. on side 1 in the local variable: r-r_c = +-(c-1) ee/(1+ee) (e^z-1)/(1+E) */
            ph = cadd(cre(pt(1)), cs(pt(0.5), zz)); ph.r = add(ph.r, iv(-rem, rem)); ph.i = add(ph.i, iv(-rem, rem));
            e = cinv(cadd(cre(pt(1)), E)); fac = cs(mul(C1, dv(Ee, add(pt(1), Ee))), cmul(ph, e));
            D = cadd(cs(N2_, cmul(g.r, g.r)), cadd(cs(N1_, g.r), cre(N0_))); { C r2 = cmul(g.ro, g.ro); D = cmul(cmul(D, cmul(r2, r2)), cmul(cmul(fac, fac), om2)); }
            A = cmul(w.Gi, cmul(g.iJ, g.iJ)).r; if (!(lo(A) > 0)) return -7;
            if (b == N) kap = dv(pt(P_[a]), pt(T_[a])); else { I u0 = dv(pt(P_[a]), pt(T_[a])), u1 = dv(pt(P_[b]), pt(T_[b])); kap = iv(mn(lo(u0), lo(u1)), mx(u0.h, u1.h)); }
            r = lo(sub(mul(XR, neg(D.i)), dv(sq(kap), A))); cellg(&w, &g, cre(pt(0)), E, 1, d0, &K1m); if (nm) *nm = mn(*nm, mn(r, K1m)); r = mn(r, K1m);
        } else { C XU = cs(Xe, cmul(cmul(g.fE, z), cmul(g.ro, g.ro))), r2 = cmul(g.ro, g.ro);
            if (XRon && i >= 0 && T_[a] > -3) { C e = cs(mul(C1, dv(Ee, add(pt(1), Ee))), cmul(csub(z, cre(pt(1))), cinv(cadd(cre(pt(1)), E)))), D = cadd(cs(N2_, cmul(g.r, g.r)), cadd(cs(N1_, g.r), cre(N0_)));
                D = cs(XR, cadd(cre(pt(1)), cmul(cmul(D, cmul(r2, r2)), cmul(e, e)))); XU.r = isect(XU.r, D.r); XU.i = isect(XU.i, D.i); }
            if (TM == 3) XU = cmul(XU, FR(&g)); r = cellg(&w, &g, XU, E, 1, d0, 0); m = mn(m, r); }
        if (bad) { bad = 0; return -6; }
        if (!(r > 0)) return r;
    }
    return m;
}
/* ---------- drivers ---------- */
static long nbox; static double mmin, mmin2; static int fail, verb = 0; static double S5, CUT[2], ES;
#define NC 40
static Cfg CF[8][NC]; static int ncf[8], last[8]; /* tables: 1 C1 left, 2 C1 right, 3 C2 left, 4 C2 right, 5 C3 left, 6 C3 right */
static double KK[8][NC]; static int nk[8];
static double hx;
/* two-sided line certificate. X interval; near=1 for C1 */
static double twoside(int near, I X, I d0, int n) {
    int c, a, j, sd; double best = -99; I ie = inv(eT); int kt = near ? 1 : 2;
    for (c = 0; c < nk[kt]; c++) { int cc_ = (c + last[7 - near]) % nk[kt]; double k = KK[kt][cc_], m[2] = {-9, -9}, nm = 9, n1; Z Gj = z_(0, 0);
        for (sd = 0; sd < 2; sd++) { int tb = (near ? 1 : 3) + sd; I Ee = sd ? ie : eT;
            for (a = 0; a < ncf[tb]; a++) { j = (a + last[tb]) % ncf[tb]; n1 = 9; m[sd] = cont(sd, near, Ee, mul(X, Ee), X, d0, &CF[tb][j], k, &Gj, sd == 0, n, &n1, &hx); if (verb > 1) printf("    k=%g sd=%d cfg=%d m=%g at t=%g hx=%g\n", k, sd, j, m[sd], wt, hx); if (m[sd] > 0) { nm = mn(nm, n1); last[tb] = j; break; } }
            if (!(m[sd] > 0)) break; }
        if (m[0] > 0 && m[1] > 0) { last[7 - near] = cc_; if (near) mmin2 = mn(mmin2, nm); return mn(m[0], m[1]); }
        best = mx(best, mn(m[0], m[1])); }
    return best;
}
static void linerec(int near, double x0, double x1, I d0, int n, int dep) { /* X = x/SC2 */
    double m; XR = iv(x0, x1); XRon = 1; TM = 1; { I v = dv(dv(XR, SC2), KP); double u = sqrtup(v.h), d = x0 > 0 ? lo(isqrt(v)) : 0; CT1 = mul(QL, iv(d, u)); } m = twoside(near, dv(XR, SC2), d0, n); XRon = 0; TM = 0;
    if (m > 0) { nbox++; mmin = mn(mmin, m); if (verb) printf("   ok x=[%g,%g] m=%g cfg L%d R%d K%d\n", x0, x1, m, last[near ? 1 : 3], last[near ? 2 : 4], last[7 - near]); return; }
    if (dep == 0) { fail++; if (verb) printf("   UNPROVED near=%d x=[%g,%g] m=%g\n", near, x0, x1, m); return; }
    if (!verb && fail) return;
    { double q = 0.5 * (x0 + x1); linerec(near, x0, q, d0, n, dep - 1); linerec(near, q, x1, d0, n, dep - 1); }
}
/* Y >= x0 SC2 and Leff >= 20 give sigma^2 >= 20 x0 SC2/kappa_+ */
static I c3d0(int side, double x0) { double s = x0 > 0 ? lo(isqrt(mul(pt(20), mul(pt(x0), dv(SC2, KP))))) : 0; return pt(inv(pt(mx(CUT[side], s))).h); }
static void c3rec(int side, double x0, double x1, int n, int dep) { /* Y = x SC2, sigma >= CUT[side], l >= 4 */
    I Y = mul(iv(x0, x1), SC2), d0 = c3d0(side, x0); int a, j, tb = 5 + side; double m = -9; Z G1 = z_(1, 0);
    for (a = 0; a < ncf[tb]; a++) { const Cfg *cf; I ez, Ee; j = (a + last[tb]) % ncf[tb]; cf = &CF[tb][j]; ez = rexp(cf->te); Ee = mul(Y, ez);
        if (!(side ? mul(Ee, pt(ES)).h <= 1 : Ee.h <= ES)) continue;
        { G g = geo(side, cre(Ee)); I u = mul(mul(mul(g.fE.r, ez), sq(g.ro.r)), BF); if (!(lo(u) > 1)) { bad = 0; continue; } }
        TM = 3; m = cont(side, 0, Ee, ez, ez, d0, cf, 0, &G1, 0, n, 0, &hx); TM = 0; if (verb > 1) printf("    C3 sd=%d cfg=%d m=%g at t=%g hx=%g\n", side, j, m, wt, hx);
        if (m > 0) { last[tb] = j; nbox++; mmin = mn(mmin, m); if (verb) printf("   ok C3 %d y=[%g,%g] cfg %d m=%g\n", side, x0, x1, j, m); return; } }
    if (dep == 0) { fail++; if (verb) printf("   UNPROVED C3 %d y=[%g,%g] m=%g\n", side, x0, x1, m); return; }
    if (!verb && fail) return;
    { double q = 0.5 * (x0 + x1); c3rec(side, x0, q, n, dep - 1); c3rec(side, q, x1, n, dep - 1); }
}
/* several matching points: the Riccati variable may be large at one of them, never at all */
enum { NW = 9 };
static const double WMS[NW] = {-0.25, -1.25, 0.75, -2.5, 2.0, -0.75, 0.25, -1.8, 1.4};
static double SKIP = 1.0; /* HEURISTIC: split early when one centre line fails badly */
static int lcur, wlast, wcnt[NW];
static void c5rec(Tube *(*t)[2], double s0, double s1, double a0, double a1, int dep) {
    double m = -9, q; int j, k;
    for (j = 0; j < NW; j++) { k = (j + wlast) % NW; q = match(t[k][0], t[k][1], s0, s1, a0, a1, 0, 0); if (q > 0) { wlast = k; wcnt[k]++; nbox++; mmin = mn(mmin, q); return; } m = mx(m, q); if (j == 1 && dep > 2 && m < -SKIP) break; /* hopeless: split at once */ }
    if (dep == 0) { fail++; if (verb) printf("   UNPROVED C5 l=%d s=[%.9g,%.9g] a=[%.9g,%.9g] %g\n", lcur, s0, s1, a0, a1, m); return; }
    if (fail) return;
    if (s1 - s0 >= 2 * (a1 - a0)) { double c = 0.5 * (s0 + s1); c5rec(t, s0, c, a0, a1, dep - 1); c5rec(t, c, s1, a0, a1, dep - 1); }
    else { double c = 0.5 * (a0 + a1); c5rec(t, s0, s1, a0, c, dep - 1); c5rec(t, s0, s1, c, a1, dep - 1); }
}
static I fourQ2(void) { return mul(pt(4), QP); }
static I sqmu(double mu2) { return isqrt(add(mul(pt(9), sq(MP)), mul(fourQ2(), pt(mu2)))); }
static I qroot(int l) { I t = mul(pt(3), MP), r = sqmu(l * (l + 1.0) - 2); return SG > 0 ? add(t, r) : dv(neg(mul(fourQ2(), pt(l * (l + 1.0) - 2))), add(t, r)); }
/* q/lam and Leff/lam^2 for 1/lam in m = [m0,m1]; q/lam = 3Mm +- sqrt(4Q^2 + (9M^2-8Q^2) m^2) */
static void qrat(I m, I *ql, I *le) {
    I s, e = sq(m); s = isqrt(add(fourQ2(), mul(sub(mul(pt(9), sq(MP)), mul(pt(2), fourQ2())), e)));
    *ql = SG > 0 ? add(mul(mul(pt(3), MP), m), s) : sub(mul(mul(pt(3), MP), m), s);
    *le = add(sub(pt(1), mul(mul(*ql, m), IRP)), mul(mul(fourQ2(), e), IRP2)); }
static I uni(I a, I b) { I r; r.n = mx(a.n, b.n); r.h = mx(a.h, b.h); return r; }
static int l0fam(void) { return SG > 0 ? 5 : 4; } /* the large family: l >= 5 for q_1, l >= 4 for q_2 */
/* hulls over l in [la, lb] (lb = 0: infinity); returns a lower bound for Leff */
static double family(int la, int lb) {
    double m1 = isqrt(inv(pt(la * (la + 1.0)))).h, m0 = lb ? lo(isqrt(inv(pt(lb * (lb + 1.0))))) : 0, lm = 1e300; int i, n = 64;
    for (i = 0; i < n; i++) { I m = iv(i ? m0 + (m1 - m0) * i / n : m0, i == n - 1 ? m1 : m0 + (m1 - m0) * (i + 1) / n), ql, le, a, b, c, d; /* neighbours share the same end point */
        qrat(m, &ql, &le); if (!(lo(le) > 0)) { bad = 1; return 0; }
        a = dv(ql, isqrt(le)); b = dv(mul(ql, m), le); c = dv(mul(fourQ2(), sq(m)), le);
        d = SG > 0 ? dv(add(sub(pt(1), mul(ql, m)), mul(fourQ2(), sq(m))), le) : inv(le); /* min B / Leff: at r=1 for q>=8Q^2, >= lam^2 for q<0 */
        if (i) { QL = uni(QL, a); RH1 = uni(RH1, b); RH2 = uni(RH2, c); BF = uni(BF, d); } else { QL = a; RH1 = b; RH2 = c; BF = d; }
        lm = mn(lm, lo(dv(pt(lo(le)), sq(pt(m.h))))); }
    return lm;
}
static void c5(int l, int ns, int n) {
    Tube *t[NW][2]; int i, k, mode = 0; I lam2 = pt(l * (l + 1.0)), eL = pt(1), eR = pt(1); lcur = l; wlast = 0; TQ = qroot(l);
    if (l) { eL = dv(KP, pt(KPm)); eR = dv(pt(KPm), KP); }
    for (k = 0; k < NW; k++) { wcnt[k] = 0; t[k][0] = mktube(mode, 0, lam2, eL, -14.25, WMS[k], n); t[k][1] = mktube(mode, 1, lam2, eR, -13.75, -WMS[k], n); }
    if (bad) { bad = 0; fail++; if (verb) printf("   C5 bad\n"); }
    else for (i = 0; i < ns && !fail; i++) c5rec(t, S5 * i / ns, i == ns - 1 ? S5 : S5 * (i + 1) / ns, 0, AM, 16);
    if (verb) { printf("   C5 l=%d wm use", l); for (k = 0; k < NW; k++) printf(" %d", wcnt[k]); printf("\n"); }
    for (k = 0; k < NW; k++) { fr(t[k][0]); fr(t[k][1]); }
}
static void c4rec(Tube *t, double s0, double s1, double a0, double a1, int dep) {
    Z c; double R, m = -9, v; if (tube(t, s0, s1, a0, a1, &c, &R)) m = lo(sub(mul(t->fend, sub(pt(c.x), pt(R))), pt(a1))); /* Re(u_y/u) >= -a + (f/eps)(Re c - R) */
    v = lo(sub(t->Vend, sq(pt(s1))));
    if (m > 0 && v > 0) { nbox++; mmin = mn(mmin, m); mmin2 = mn(mmin2, v); return; }
    if (dep == 0) { fail++; if (verb) printf("   UNPROVED C4 s=[%.9g,%.9g] a=[%.9g,%.9g] m=%g v=%g\n", s0, s1, a0, a1, m, v); return; }
    if (fail) return;
    if (s1 - s0 >= 2 * (a1 - a0)) { double q = 0.5 * (s0 + s1); c4rec(t, s0, q, a0, a1, dep - 1); c4rec(t, q, s1, a0, a1, dep - 1); }
    else { double q = 0.5 * (a0 + a1); c4rec(t, s0, s1, a0, q, dep - 1); c4rec(t, s0, s1, q, a1, dep - 1); }
}
static void c4(int side, double tb, int n) {
    int l, i; for (l = l0fam(); l <= 51 && !fail; l++) { I e = l < 20 ? inv(pt(l * (l + 1.0))) : iv(l == 20 ? 0 : lo(rat(l - 20, 32 * 420)), rat(l - 19, 32 * 420).h), im = l < 20 ? isqrt(e) : iv(l == 20 ? 0 : lo(isqrt(pt(lo(e)))), sqrtup(e.h)), ql, le; Tube *t; qrat(im, &ql, &le); TQ = l < 20 ? dv(qroot(l), pt(l * (l + 1.0))) : mul(ql, im); e = mul(KP, e); t = mktube(1, side, pt(1), e, -13, tb, n); I E; E = mul(e, rexp(tb));
        if (bad || !(side ? mul(E, pt(ES)).h <= 1 : E.h <= ES)) { bad = 0; fail++; if (verb) printf("   C4 bad end\n"); }
        for (i = 0; i < 4 && !fail; i++) c4rec(t, CUT[side] * i / 4, i == 3 ? CUT[side] : CUT[side] * (i + 1) / 4, 0, AM, 14);
        fr(t); }
}
static void addc(int tb, double p1, double r1, double p2, double r2, double te, double th, double gw) { Cfg c; double d = 3.14159265358979 / 180; c.phi1 = p1 * d; c.r1 = r1; c.phi2 = p2 * d; c.r2 = r2; c.te = te; c.th = th; c.gw = gw; c.k = 0; CF[tb][ncf[tb]++] = c; }
static void tables(void) {
    int i, j; static const double th[3] = {.6, .45, .75}; double p[4] = {100, 90, 110, 80}; static const double k1[] = {1, .875, 1.125, .75, 1.25}, k2[] = {1.1875, 1, 1.4375, .8125};
    for (i = 0; i < 5; i++) KK[1][nk[1]++] = k1[i]; for (i = 0; i < 4; i++) KK[2][nk[2]++] = k2[i];
    for (i = 0; i < 4; i++) { for (j = 0; j < 3; j++) { addc(1, p[i], 1.5, p[i], 1, 0, th[j], .8); addc(2, p[i], 1.5, p[i], 1, 0, th[j], .8); addc(3, p[i], 1.5, p[i], 1, 0, th[j], 1); addc(4, p[i], 1.5, p[i], 1, 0, th[j], 1); }
    }
    addc(5, 248.6, .384, 155.7, 1.175, .987, .004, 1);
    addc(5, 233.5, .347, 152.9, 1.819, 1.257, .012, 1); addc(5, 235.6, .287, 150.4, 1.871, .993, .004, 1); addc(5, 240.5, .520, 150, 1.502, .807, .001, 1); addc(5, 291.5, .416, 148, .579, .403, .002, 1);
    addc(5, 255.5, .485, 144.9, 1.943, 1.336, .006, 1); addc(5, 259.6, .421, 143, 1.405, .289, .002, 1); addc(5, 284.5, .547, 136.6, 1.502, 1.088, .008, 1); addc(5, 247.1, .337, 133.6, 3.239, .694, .003, 1);
    addc(6, 247.1, .105, 131.4, 1.752, 1.230, .012, 1); addc(6, 240, .296, 129.6, 1.743, .815, .001, 1); addc(6, 256, .217, 133.4, 1.344, .434, .012, 1); addc(6, 253.7, .150, 130, 1.558, .535, .012, 1); addc(6, 255.6, .183, 115.1, 1.521, .480, .008, 1); addc(6, 253.2, .175, 96.7, 1.490, .332, .009, 1);
    addc(5, 237.2, .217, 157, 1.663, 1.296, .007, 1); addc(5, 239.6, .419, 156.8, 1.390, 1.078, .011, 1); addc(5, 238, .507, 157.4, 1.52, 1.5, .007, 1); addc(5, 231.5, .747, 118.5, 1.974, 1.446, .006, 1);
    addc(5, 240.7, .579, 157.5, 1.269, 1.373, .008, 1); addc(5, 225.2, .168, 153.6, 2.467, 1.526, .003, 1); addc(5, 235.9, .502, 145.9, 1.745, 1.455, .007, 1); addc(5, 255.3, .283, 152.3, 1.317, 1.135, .004, 1); addc(5, 238.6, .483, 150.6, 1.578, .882, .001, 1);
    addc(6, 256.9, .206, 128.5, 1.512, .812, .009, 1); addc(6, 257.2, .215, 135.3, 1.221, .447, .013, 1); addc(6, 256.3, .228, 143, .970, .327, .012, 1); addc(6, 255.8, .183, 118.4, 1.619, .297, .012, 1); addc(6, 249.9, .136, 90.2, 2.344, .174, .011, 1); addc(6, 250.6, .156, 73.8, 1.772, .056, .009, 1);
}
/* Input endpoints "d.ddd": exact integer over a power of ten, divided in interval arithmetic, so the
   closed decimal box is inside the tested box. */
static I dec(const char *s) {
    double n = 0, d = 1; int k = 0, dot = 0; if (!*s) exit(2);
    for (; *s; s++) { if (*s == '.') { if (dot++) exit(2); continue; } if (*s < '0' || *s > '9' || ++k > 14) exit(2); n = n * 10 + (*s - '0'); if (dot) d = d * 10; }
    return rat(n, d); }
static int allok = 1;
#define GO(name, stmt) do { nbox = 0; mmin = mmin2 = 9e9; fail = 0; stmt; if (fail || bad || nbox < 1 || !(mmin > 0) || !(mmin2 > 0)) allok = 0; printf(name " boxes=%ld unproved=%d\n", nbox, fail); pb(name " margin", ">=", mmin); if (mmin2 < 9e8) pb(name " second margin", ">=", mmin2); } while (0)
/* Usage: cert a0 a1 c0 c1 bp bq part sign.  Strip depth beta = bp/bq (integers), in units of kappa_-.
   sign = +1: the potential V_+ (root q_1 > 0); sign = -1: V_- (root q_2 < 0).
   part 0: constants only; 1: C1; 2: C2; 3: C3; 4: C4; 52, 53, 54: C5 for l = 2, 3, 4 (l = 4 only for sign +1).
   The large family is l >= 5 (sign +1), l >= 4 (sign -1). C5 covers sigma <= S5 kappa_+ for the other l and
   C2 (run with the data of every l >= 2) covers sigma >= S5 kappa_+, Leff U_c <= sigma^2/1.21. The checks on S5
   say that the other l are inside C2 once sigma >= S5, and that the part of C2 with a large l has sigma >= S5. */
int main(int argc, char **argv) {
    double bp, bq, s, lm; int part, l; I t, x, q1;
    if (argc != 9) return 2;
    upward(); if (!isup()) return 2;
    bp = atoi(argv[5]); bq = atoi(argv[6]); part = atoi(argv[7]); SG = atoi(argv[8]); if (!(bp > 0 && bq > 0) || (SG != 1 && SG != -1)) return 2;
    if (argv[7][0] == 'v') { verb = 1; part = atoi(argv[7] + 1); }
    tables();
    printf("BOX a=[%s,%s] c=[%s,%s] beta=%s/%s part=%d sign=%+d\n", argv[1], argv[2], argv[3], argv[4], argv[5], argv[6], part, SG);
    if (!init(lo(dec(argv[1])), dec(argv[2]).h, lo(dec(argv[3])), dec(argv[4]).h, bp, bq) || bad) { printf("RESULT INIT FAIL\n"); return 1; }
    ES = 1.2; KPm = mid(KP); S5 = 48; CUT[0] = 3; CUT[1] = 20; s = nsqrt(mid(SC2) / mid(KP)); if (CUT[1] > .69 * 4.4 * s) CUT[1] = .69 * 4.4 * s;
    /* root data: q_1(l) increases with l, and q_1(2) > 8 Q^2, q_1(2) > 4 Q^2 / r_- */
    { int sg = SG; SG = 1; q1 = qroot(2); SG = sg; }
    if (!(lo(sub(q1, mul(pt(2), fourQ2()))) > 0) || !(lo(sub(mul(pa, q1), fourQ2())) > 0)) { printf("RESULT ROOT FAIL\n"); return 1; }
    lm = family(l0fam(), 0); t = mul(pt(100 * S5 * S5), KP);
    if (bad || !(lm >= 20) || !(sub(t, mul(mul(pt(121), SC2), pt(lm))).h < 0)) { printf("RESULT CUT FAIL\n"); return 1; }
    for (l = 2; l < l0fam(); l++) { TQ = qroot(l); x = add(sub(pt(l * (l + 1.0)), mul(TQ, IRP)), mul(fourQ2(), IRP2));
        if (bad || !(lo(x) > 0) || !(lo(sub(t, mul(mul(pt(121), SC2), x))) > 0)) { printf("RESULT CUT FAIL l=%d\n", l); return 1; } }
    if (part == 0) {
        pb("beta kappa_-/kappa_+", ">=", lo(AL)); pb("beta kappa_-/kappa_+", "<=", AL.h); pb("kappa_c/kappa_+", ">=", lo(KCh));
        pb("kappa_+", ">=", lo(KP)); pb("kappa_+", "<=", KP.h); pb("M", ">=", lo(MP)); pb("M", "<=", MP.h); pb("Q^2", ">=", lo(QP)); pb("Q^2", "<=", QP.h);
        pb("r_ph", ">=", lo(RP)); pb("r_ph", "<=", RP.h); pb("q_1(2)", ">=", lo(q1)); pb("8Q^2", "<=", mul(pt(2), fourQ2()).h); pb("Leff, large family", ">=", lm);
    }
    else if (part >= 52 && part < 50 + l0fam()) GO("C5", c5(part - 50, 8, 3000));
    else if (part == 4) { GO("C4L", c4(0, 2.3, 3000)); GO("C4R", c4(1, 5.4, 3000)); }
    else if (part == 2) { family(2, 0); GO("C2", linerec(0, 0, 1 / 1.21, inv(pt(S5)), 6000, 8)); }
    else if (part == 1) GO("C1", linerec(1, 1 / 1.21 * (1 - 1e-12), 1 / .49 * (1 + 1e-12), inv(mul(rat(7, 10), isqrt(mul(pt(20), dv(SC2, KP))))), 8000, 5));
    else if (part == 3) { GO("C3L", c3rec(0, 0, .49, 6000, 8)); GO("C3R", c3rec(1, 0, .49, 6000, 8)); }
    else return 2;
    if (!isup()) allok = 0;
    printf("RESULT part=%d %s\n", part, allok ? "PASS" : "FAIL");
    return allok ? 0 : 1;
}
