"""Generic checker for planar quasilinear DAEs  g(x,y;a,b) x' = f1,  y' = f2  near a point of the class of the paper.

The point (xs,ys; a0,b0) is the root of g = f1 = f2 = f1x = 0 (found numerically from a starting guess).
Parameter a moves the regular equilibrium away from the singular curve (delta ~ |a-a0|), b is the damping-type parameter
(nu = d f1x / d b).  Desingularised field:  x' = f1,  y' = g f2.
Three predictions are tested:
 (i)   trJ_hom / delta_hom -> -(2/7) B   (trJ_hom = trace of the desingularised Jacobian at e at the homoclinic parameter)
 (ii)  (b_hom-b0)/(b_Hopf-b0) -> 6/7      (physical-parameter ratio; needs the pullback conditions of the paper)
 (iii) (b_Hopf-b0)/delta_Hopf -> 2 B / nu
delta = half the distance between the singular curve and the regular equilibrium, measured in x; it is evaluated at the
Hopf parameter (delta_hopf) and at the homoclinic parameter (delta_hom), and each diagnostic uses its own value."""
import numpy as np, sympy as sp, warnings
from scipy.optimize import fsolve, brentq
from scipy.integrate import solve_ivp
warnings.filterwarnings('ignore')


class Gen:
    def __init__(self, g, f1, f2, x, y, a, b, guess):
        self.sym = (x, y, a, b)
        self.g, self.f1, self.f2 = g, f1, f2
        F = sp.Matrix([g, f1, f2, sp.diff(f1, x)])
        Fl = sp.lambdify((x, y, a, b), F, 'numpy')
        sol = fsolve(lambda z: np.array(Fl(*z), float).ravel(), guess, xtol=1e-14)
        res = np.array(Fl(*sol), float).ravel()
        assert np.max(abs(res)) < 1e-11, ('nilpotent point not found', res)
        self.xs, self.ys, self.a0, self.b0 = sol
        fld = sp.Matrix([f1, g * f2])
        self.fl = sp.lambdify((x, y, a, b), fld, 'numpy')
        self.Jl = sp.lambdify((x, y, a, b), fld.jacobian([x, y]), 'numpy')
        self.gl = sp.lambdify((x, y, a, b), g, 'numpy')
        self.f1l = sp.lambdify((x, y, a, b), f1, 'numpy')
        self.f2l = sp.lambdify((x, y, a, b), f2, 'numpy')
        self._ef = sp.lambdify((x, y, a, b), sp.Matrix([f1, f2]), 'numpy')
        sub = {x: self.xs, y: self.ys, a: self.a0, b: self.b0}
        d = lambda e: float(e.subs(sub))
        gx, gy = d(sp.diff(g, x)), d(sp.diff(g, y))
        f1y, f2x, f2y, f1xx = d(sp.diff(f1, y)), d(sp.diff(f2, x)), d(sp.diff(f2, y)), d(sp.diff(f1, x, 2))
        self.cf = dict(A=f1y * gx * f2x, B=f1xx + gx * f2y + gy * f2x, nu=d(sp.diff(f1, x, b)),
                       gx=gx, gy=gy, f1y=f1y, f2x=f2x, f2y=f2y, f1xx=f1xx)

    # --- points -----------------------------------------------------------------------------------------
    def folded(self, a, b):
        s = fsolve(lambda z: [float(self.gl(z[0], z[1], a, b)), float(self.f1l(z[0], z[1], a, b))],
                   [self.xs, self.ys], xtol=1e-14)
        return s

    def regeq(self, a, b, steps=40):
        z = np.array([self.xs, self.ys])
        for t in np.linspace(0, 1, steps + 1)[1:]:
            aa = self.a0 + t * (a - self.a0)
            z = fsolve(lambda w: np.array(self._ef(w[0], w[1], aa, b), float).ravel(), z, xtol=1e-14)
        return z

    def delta(self, a, b):
        return 0.5 * abs(self.folded(a, b)[0] - self.regeq(a, b)[0])

    def trace(self, a, b):
        e = self.regeq(a, b)
        return float(np.trace(np.array(self.Jl(e[0], e[1], a, b), float)))

    # --- Hopf and loop ------------------------------------------------------------------------------------
    def b_hopf(self, a):
        pred = 2 * self.cf['B'] / self.cf['nu'] * self.delta(a, self.b0)
        lo, hi = self.b0 + 0.3 * pred, self.b0 + 1.7 * pred
        return brentq(lambda bb: self.trace(a, bb), lo, hi, xtol=1e-15)

    def _hit(self, a, b, which, tmax):
        sv = self.folded(a, b)
        xe = self.regeq(a, b)[0]
        J = np.array(self.Jl(sv[0], sv[1], a, b), float)
        ew, ev = np.linalg.eig(J)
        ew, ev = ew.real, ev.real
        i = np.argmax(ew) if which == 'u' else np.argmin(ew)
        vec = ev[:, i]
        if vec[0] * (xe - sv[0]) < 0:
            vec = -vec
        s0 = [sv[0] + 1e-7 * vec[0], sv[1] + 1e-7 * vec[1]]
        sg = 1 if which == 'u' else -1
        rhs = lambda t, s: [sg * float(q) for q in self.fl(s[0], s[1], a, b).ravel()]
        evf = lambda t, s: float(self.f1l(s[0], s[1], a, b))
        big = lambda t, s: 5.0 - max(abs(s[0]), abs(s[1]))
        big.terminal = True
        sol = solve_ivp(rhs, [0, tmax], s0, events=[evf, big], rtol=1e-11, atol=1e-14)
        return sol.y_events[0][0][0] if len(sol.t_events[0]) else np.nan

    def b_hom(self, a, bH, lo=0.2, hi=1.0, n=30):
        tmax = 300 / np.sqrt(abs(a - self.a0))
        gap = lambda bb: self._hit(a, bb, 'u', tmax) - self._hit(a, bb, 's', tmax)
        bs = self.b0 + np.linspace(lo, hi, n) * (bH - self.b0)
        gs = [gap(v) for v in bs]
        for i in range(len(bs) - 1):
            if np.isfinite(gs[i]) and np.isfinite(gs[i + 1]) and gs[i] * gs[i + 1] < 0:
                return brentq(gap, bs[i], bs[i + 1], xtol=1e-14)
        return np.nan

    def row(self, da):
        """one parameter value a = a0 + da: both distances, Hopf and loop values and the three diagnostics."""
        a = self.a0 + da
        bH = self.b_hopf(a)
        bh = self.b_hom(a, bH)
        dH = self.delta(a, bH)
        trJ = self.trace(a, bh)
        dh = self.delta(a, bh)
        return dict(da=da, delta_hopf=dH, delta_hom=dh, bH=bH - self.b0, bh=bh - self.b0,
                    ratio=(bh - self.b0) / (bH - self.b0), slope=(bH - self.b0) / dH,
                    trJ_hom=trJ, trJ_over_delta_hom=trJ / dh)
