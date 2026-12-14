"""Symbolic checks for the remarks "Relation to the normal form" and "Meaning of B" and for Corollary 1 of the paper.
(i)   Truncated form  u'' = A(u^2-delta^2) + u'(mu+B u): the substitution u = v - mu/B and the rescaling
      v = (A/B^2) X, tau = (|B|/A) T give the Bogdanov-Takens normal form X'' = b1 + b2 X + X^2 + sgn(B) X X'
      with b1/b2^2 = (mu^2-B^2 delta^2)/(4 mu^2); b1 = 0 gives mu = +-B delta and b1 = -(6/25) b2^2 gives mu = +-(5/7) B delta;
      the map (delta,mu) -> (b1,b2) has rank 1 at the origin.
(ii)  For w' = K(u,w)(u^2-delta^2) + w(mu + u G1 + w G2) with generic smooth coefficients,
      (tr_s - tr_e)/(2 delta) -> G1(0) = B as (delta,mu) -> 0 (the limit in delta alone is G1 at (0,0,0,mu)) (tr at s: u = +delta, at e: u = -delta).
(iii) Corollary 1 hypotheses: at the base value of P the nilpotent point is an equilibrium on Sigma and on {f2 = 0} for every k
      (generator, Mishra-type and network models: k multiplies only the frequency; circuit: m multiplies u = 0), which gives (C1);
      for the generator the slice k = 0 has f1 = omega and g independent of omega (Proposition 2), which gives (C2).
      The Mishra-type slice k = 0 does not have this structure; there (C2) remains a finite-difference result.
(iv)  The same truncated form, with u = delta - (4A/B^2) X and tau = -(B/(2A)) T, is the quadratic family
      X'' = (b-a) X + (a+1) X' + 2 X X' - X^2 (that is, x' = a x + y + x^2, y' = b x + y) of Azamov, Ruziboev, Suvanov
      and Tilavov, J. Dyn. Control Syst. 32 (2026) 37, with a = -1 - B(mu + B delta)/(2A), b - a = B^2 delta/(2A);
      the parameter map is affine with determinant B^3/(4A^2), and their m = 2|a-b|, beta = -2(b+1) equal B^2|delta|/A, B mu/A.
Prints PASS or FAIL as its last line; exit 1 on FAIL. --control replaces 5/7 by 4/7 in the expected loop value and must FAIL."""
import sys, sympy as sp
CONTROL = '--control' in sys.argv
bad = []
def check(name, ok):
    print(('ok   ' if ok else 'FAIL ') + name)
    if not ok: bad.append(name)

A, B, d, mu = sp.symbols('A B delta mu', positive=True)
v, X, Xp = sp.symbols('v X Xp')
# (i) fold map, done for B>0 (B<0 by u -> -u in the time-reversed system)
vp = sp.Symbol('vp')
u = v - mu / B
rhs = sp.expand(A * (u**2 - d**2) + vp * (mu + B * u))           # v'' as function of v, v'
lam, s = A / B**2, B / A                                           # v = lam X, tau = s T, v' = (lam/s) X'
rhsX = sp.expand(rhs.subs({v: lam * X, vp: lam / s * Xp}) * s**2 / lam)
P = sp.Poly(rhsX, X, Xp)
b1 = sp.simplify(P.coeff_monomial(1)); b2 = sp.simplify(P.coeff_monomial(X))
check('coefficient of X^2 is 1', sp.simplify(P.coeff_monomial(X**2) - 1) == 0)
check('coefficient of X X\' is 1', sp.simplify(P.coeff_monomial(X * Xp) - 1) == 0)
check('no other terms', set(P.monoms()) <= {(0, 0), (1, 0), (2, 0), (1, 1)})
check('b1/b2^2 = (mu^2-B^2 delta^2)/(4 mu^2)', sp.simplify(b1 / b2**2 - (mu**2 - B**2 * d**2) / (4 * mu**2)) == 0)
hopf = sp.solve(sp.Eq(b1, 0), mu)
check('b1 = 0  <=>  mu = B delta', any(sp.simplify(r - B * d) == 0 for r in hopf))
loop_expected = sp.Rational(4 if CONTROL else 5, 7)
loop = sp.solve(sp.Eq(b1, -sp.Rational(6, 25) * b2**2), mu)
check('b1 = -(6/25) b2^2  <=>  mu = %s B delta' % loop_expected, any(sp.simplify(r - loop_expected * B * d) == 0 for r in loop))
J = sp.Matrix([b1, b2]).jacobian([d, mu]).subs({d: 0, mu: 0})
check('map (delta,mu)->(b1,b2) has rank 1 at 0', J.rank() == 1)
# (ii) trace identity with generic coefficients
uu, w, dd = sp.symbols('u w dd')
k = sp.symbols('k0:6'); gg = sp.symbols('g0:6'); hh = sp.symbols('h0:3')
K = A + k[0]*uu + k[1]*w + k[2]*dd + k[3]*mu + k[4]*uu**2 + k[5]*uu*dd
G1 = B + gg[0]*uu + gg[1]*w + gg[2]*dd + gg[3]*mu + gg[4]*uu**2
G2 = hh[0] + hh[1]*uu + hh[2]*dd
F2 = K * (uu**2 - dd**2) + w * (mu + uu * G1 + w * G2)
tr = lambda u0: sp.diff(F2, w).subs({w: 0, uu: u0})               # trace of (u'=w, w'=F2) at (u0, 0)
lim = sp.limit(sp.simplify((tr(dd) - tr(-dd)) / (2 * dd)), dd, 0)
print("  limit =", lim)
check("(tr_s - tr_e)/(2 delta) -> B as (delta,mu) -> 0", sp.simplify(lim.subs(mu, 0) - B) == 0)
# (iii) structure of the application models (Corollary 1)
V, om, kk, Pm = sp.symbols('V omega k Pm', real=True)
E, Xr, b, Q, Mg, Dg = 1, sp.Rational(2, 5), sp.Rational(1, 5), sp.Rational(1, 2), sp.Rational(191, 10000), sp.Rational(1, 20)
c = (Xr * (Q + b * V**2 + kk * om) + V**2) / (E * V)
Dl = sp.acos(c); F = (Pm - Dg * om - (E * V / Xr) * sp.sin(Dl)) / Mg
g = sp.diff(Dl, V); f1 = om - sp.diff(Dl, om) * F
check('generator: g and f2 = F at omega = 0 do not depend on k', all(sp.simplify(sp.diff(z.subs(om, 0), kk)) == 0 for z in (g, F)))
check('generator: f1 = -Delta_omega F at omega = 0 (vanishes where F = 0)', sp.simplify(f1.subs(om, 0) + (sp.diff(Dl, om) * F).subs(om, 0)) == 0)
check('generator: on k = 0, f1 = omega (Delta_omega = 0)', sp.simplify(sp.diff(Dl, om).subs(kk, 0)) == 0)
check('generator: on k = 0, g = Delta_V does not depend on omega', sp.simplify(sp.diff(g, om).subs(kk, 0)) == 0)
y, w = sp.symbols('y w', positive=True)
Xm, Qm = sp.Rational(1, 2), sp.Rational(1, 10)
cm = (y**2 + Xm * Qm * (1 + kk * w)) / y; Dm = sp.acos(cm); Pe = (y / Xm) * sp.sin(Dm)
F1 = w + (Pm - Pe); F2 = (Pm - Pe - w)
gm = sp.diff(Dm, y); f1m = F1 - sp.diff(Dm, w) * F2
check('Mishra-type: g, F1, F2 at x2 = 0 do not depend on k', all(sp.simplify(sp.diff(z.subs(w, 0), kk)) == 0 for z in (gm, F1, F2)))
check('Mishra-type: on k = 0, f1 = F1 is not the frequency (swing structure absent)', sp.simplify(f1m.subs(kk, 0) - w) != 0)
x, i_, a, m = sp.symbols('x i a m')
ID = sp.Rational(3, 10) + m * x - x**2 / 2 + sp.Rational(2, 5) * x**3
gc, f1c, f2c = -x, i_ - ID, (sp.Rational(3, 10) + a - i_ - x)
check('circuit: at a = 0 the point u = 0, i = I_D(0) is an equilibrium on Sigma for every m',
      all(sp.simplify(z.subs({a: 0, x: 0, i_: sp.Rational(3, 10)})) == 0 for z in (gc, f1c, f2c)))
# (iv) equivalence of the truncated form with the quadratic family x' = a x + y + x^2, y' = b x + y
Xd = sp.Symbol('Xd')
cT, kX = -B / (2 * A), 4 * A / B**2                                 # tau = cT T, u - delta = -kX X
xx = -kX * X; xxd = -kX / cT * Xd                                   # du/dtau in terms of dX/dT
Xpp = sp.expand((A * (xx**2 + 2 * d * xx) + xxd * (mu + B * d + B * xx)) * cT**2 / (-kX))
aa = -1 - B * (mu + B * d) / (2 * A); bb = aa + B**2 * d / (2 * A)
check('truncated form = family of Azamov et al. under the affine parameter map',
      sp.simplify(Xpp - ((bb - aa) * X + (aa + 1) * Xd + 2 * X * Xd - X**2)) == 0)
check('affine parameter map has determinant B^3/(4A^2)',
      sp.simplify(sp.Matrix([aa, bb]).jacobian([d, mu]).det() - B**3 / (4 * A**2)) == 0)
check('signed difference 2(a-b) = -B^2 delta/A and beta = -2(b+1) = B mu/A',
      sp.simplify(2 * (aa - bb) + B**2 * d / A) == 0 and sp.simplify(-2 * (bb + 1) - B * mu / A) == 0)
# their m = 2|a-b| is checked for B and delta of either sign (A > 0 by (H3))
Br, dr, mr = sp.symbols('B_r delta_r mu_r', real=True, nonzero=True)
ar = -1 - Br * (mr + Br * dr) / (2 * A); br = ar + Br**2 * dr / (2 * A)
check('their m = 2|a-b| equals B^2|delta|/A for B, delta of either sign',
      sp.simplify(sp.Abs(2 * (ar - br)) - Br**2 * sp.Abs(dr) / A) == 0)
print('FAIL' if bad else 'PASS')
sys.exit(1 if bad else 0)
