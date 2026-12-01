"""Tunnel-diode circuit with a charge-controlled nonlinear capacitor (stylised model; values are representative magnitudes).

   C(u) du/dt = i - I_D(u),     L di/dt = E - R i - (V_s + u),         C(u) = dq/du,  q(u) = -u^2/2 (+ perturbations)
   I_D(u) = i0 + m u + n u^2 + p u^3   (m is the small-signal conductance at u = 0, a parallel conductance m shifts it)
In the notation of the paper  x = u, y = i, g = C(u), f1 = y - I_D(x), f2 = (E - R y - V_s - x)/L,  a = E - E0, b = m.
The differential capacitance C(u) changes sign at u = 0 (a charge-voltage relation with a fold), so Sigma = {u = 0}.
Optional perturbations used in the robustness test:  c2 (g = -x(1+c2 x)),  q4 (quartic term of I_D),  s (f1 = y(1+s x) - I_D),
ell (nonlinear inductor: f2 divided by 1 + ell (y - i0))."""
import sympy as sp
from generic import Gen

x, y, a, b = sp.symbols('x y a b', real=True)


def build(c2=0.0, q4=0.0, s=0.0, ell=0.0, R=1.0, L=1.0, i0=0.3, Vs=0.2, n=-0.5, p=0.4):
    g = -x * (1 + c2 * x)
    ID = i0 + b * x + n * x ** 2 + p * x ** 3 + q4 * x ** 4
    f1 = y * (1 + s * x) - ID
    f2 = (R * i0 + Vs + a - R * y - Vs - x) / (L * (1 + ell * (y - i0)))
    return Gen(g, f1, f2, x, y, a, b, guess=(0.0, i0, 0.0, s * i0))
