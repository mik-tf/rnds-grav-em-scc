"""Symbolic proof (exact algebra) of the two-field isospectrality used in the paper.
q and p are the two roots with q + p = 6M and q p = -4 Q^2 mu^2, mu^2 = (l-1)(l+2).
With F = f/(r(mu^2 r + q)), k = mu^2(mu^2+2), W = q F + k/(2 q), '=f d/dr:
  (1) W^2 - W' - k^2/(4 q^2) = (f/r^2)(mu^2+2 - q/r + 4Q^2/r^2), the odd potential;
  (2) W^2 + W' - k^2/(4 q^2), the even potential, matches the explicit rational 4D
      Kodama-Ishibashi / Mellor-Moss polar potential for general Q != 0, Lambda != 0,
      and reduces to Zerilli-de Sitter for Q = 0;
  (3) with the other root p in W, identity (1) is false (negative control);
  (4) l = 1: the odd potential and the scalar l = 0 potential are partners with W = f/r."""
import sympy as sp
r, L, m2, qj, Q2 = sp.symbols('r Lambda3 mu2 q_j Q2')
qi = -4*Q2*m2/qj; M = (qi+qj)/6   # qj is the root q, qi is the other root p
f = 1 - 2*M/r + Q2/r**2 - L*r**2
k = m2*(m2+2)
def split(q):
    F = f/(r*(m2*r+q)); W = q*F + k/(2*q); d = f*sp.diff(W, r)
    return W**2 - d - k**2/(4*q**2), W**2 + d - k**2/(4*q**2)
odd = f/r**2*(m2+2 - qj/r + 4*Q2/r**2)
minus, plus = split(qj)
ok1 = sp.cancel(sp.together(minus-odd)) == 0
print('identity (1), odd potential:', 'PASS' if ok1 else 'FAIL')
# explicit rational 4D Kodama-Ishibashi / Mellor-Moss polar potential for general Q != 0, Lambda != 0
P_ki = (m2**2*(m2+2)*r**2 + m2**2*qj*r + 6*M*m2*qj
        + 4*(3*M**2*qj + 2*M*Q2*m2 - Q2*m2*qj)/r
        - 4*Q2*(3*M*qj + 2*Q2*m2)/r**2
        - 2*L*r**2*(6*M*qj + 4*Q2*m2))
V_ki = f / (r**2 * (m2*r + qj)**2) * P_ki
ok2c = sp.cancel(sp.together(plus - V_ki)) == 0
print('identity (2a), charged RNdS even potential (Q != 0, Lambda != 0):', 'PASS' if ok2c else 'FAIL')
ok3 = sp.cancel(sp.together(split(qi)[0]-odd)) != 0
print('other root fails, as it must:', 'PASS' if ok3 else 'FAIL')
Ms = sp.Symbol('M')
# neutral limit: q_j = 6M, Q = 0 gives the Regge-Wheeler and Zerilli potentials with Lambda
n = m2/2
f0 = 1-2*Ms/r-L*r**2
Z = 2*f0*(9*Ms**3+3*n**2*Ms*r**2+n**2*(1+n)*r**3+9*Ms**2*(n*r-L*r**3))/(r**3*(3*Ms+n*r)**2)
z = plus.subs(Q2, 0).subs(qj, 6*Ms)
ok2 = sp.cancel(sp.together(z-Z)) == 0
print('identity (2b), neutral limit of the even potential is Zerilli-de Sitter:', 'PASS' if ok2 else 'FAIL')
Wr = sp.Symbol('Mm'); g = 1-2*Wr/r+Q2/r**2-L*r**2
s0 = g*(sp.diff(g, r)/r); v1 = g/r**2*(2-6*Wr/r+4*Q2/r**2)
W1 = g/r
ok4 = sp.simplify(W1**2+g*sp.diff(W1, r)-s0)==0 and sp.simplify(W1**2-g*sp.diff(W1, r)-v1)==0
print('l = 1: odd potential and scalar l = 0 potential are partners, W = f/r:', 'PASS' if ok4 else 'FAIL')
raise SystemExit(0 if ok1 and ok2 and ok2c and ok3 and ok4 else 1)
