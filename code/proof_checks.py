"""Independent checks of two computations used in the proofs.
(1) Melnikov ratio  int X Y dX / int Y dX = -5/7  on the loop Y^2 = (2/3)(X-1)^2 (X+2)  (quadrature).
(2) Coefficient B of Theorem 1: for random polynomial g, f1, f2 with g=f1=f2=f1x=0 at the origin, the mixed derivative F_xw(0) of the
    right-hand side w' = F(x,w) in the chart (x,w=f1) equals B = f1xx + g_x f2y + g_y f2x  (exact rational arithmetic, 20 random cases).
--control uses the wrong constant 1/2 in (1) and drops g_y f2x in (2); both must fail.  Exit 1 on failure."""
import sys, random, numpy as np, sympy as sp
from scipy.integrate import quad
control = '--control' in sys.argv
# (1) loop X in [-2,1]: Y = +-sqrt(2/3) (1-X) sqrt(X+2); closed integrals = 2 * int over upper branch
Yf = lambda X: np.sqrt(2.0 / 3.0) * (1 - X) * np.sqrt(X + 2)
I1 = quad(Yf, -2, 1, epsabs=1e-13, epsrel=1e-13)[0]
I2 = quad(lambda X: X * Yf(X), -2, 1, epsabs=1e-13, epsrel=1e-13)[0]
ratio = I2 / I1
target = -0.5 if control else -5.0 / 7.0
ok1 = abs(ratio - target) < 1e-10
print('Melnikov ratio', ratio, 'target', target, 'ok' if ok1 else 'FAIL')
# (2)
x, y, w = sp.symbols('x y w')
random.seed(7)
ok2 = True
for t in range(20):
    r = lambda: sp.Rational(random.randint(-9, 9), random.randint(1, 5))
    c = [r() for _ in range(12)]
    while c[0] == 0 or c[5] == 0 or c[8] == 0: c = [r() for _ in range(12)]
    f1 = c[0] * y + c[1] * x**2 + c[2] * x * y + c[3] * y**2          # f1x = 0 at origin
    g = c[4] * x + c[5] * x * 0 + c[6] * y + c[7] * x**2 + c[8] * x * y   # g(0)=0
    if sp.diff(g, x).subs({x: 0, y: 0}) == 0: continue
    f2 = c[9] * x + c[10] * y + c[11] * x * y                          # f2(0)=0
    if sp.diff(f2, x).subs({x: 0, y: 0}) == 0: continue
    # Y(x,w): solve f1(x,Y)=w as a series to total order 2:  Y = a w + b x^2 + d x w + e w^2
    a, b, d, e = sp.symbols('a b d e')
    Ys = a * w + b * x**2 + d * x * w + e * w**2
    eq = sp.expand(f1.subs(y, Ys) - w)
    P = sp.Poly(eq, x, w)
    sol = sp.solve([P.coeff_monomial(m) for m in (w, x**2, x * w, w**2)], [a, b, d, e], dict=True)[0]
    Yser = Ys.subs(sol)
    F = sp.diff(f1, x).subs(y, Yser) * w + (sp.diff(f1, y) * g * f2).subs(y, Yser)
    Fxw = sp.diff(F, x, w).subs({x: 0, w: 0})
    z = {x: 0, y: 0}
    gx, gy = sp.diff(g, x).subs(z), sp.diff(g, y).subs(z)
    f2x, f2y = sp.diff(f2, x).subs(z), sp.diff(f2, y).subs(z)
    f1xx = sp.diff(f1, x, 2).subs(z)
    B = f1xx + gx * f2y + (0 if control else gy * f2x)
    if sp.simplify(Fxw - B) != 0: ok2 = False
print('coefficient B (20 random cases)', 'ok' if ok2 else 'FAIL')
print('PASS' if ok1 and ok2 else 'FAIL'); sys.exit(0 if ok1 and ok2 else 1)
