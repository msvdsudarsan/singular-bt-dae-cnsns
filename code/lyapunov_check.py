"""Hopf point of the rescaled system  x'=Y, Y'=-2x+x^2+eps*c*x*Y  (centre of X'=Y, Y'=X^2-1+eps(b+c X)Y at b=c).
(i) first Lyapunov coefficient by the standard formula (sympy): must be non-zero and proportional to eps*c;
(ii) amplitude drift dr/dT/(eps c r^3) from direct integration: must equal 1/16 (value implied by P'(centre)=1/8).
--control uses 1/8 as the expected drift (must fail).  Exit 1 on failure."""
import sys, numpy as np, sympy as sp
from scipy.integrate import solve_ivp
e, c = sp.symbols('epsilon chat', real=True); w = sp.sqrt(2); I = sp.I
A = sp.Matrix([[0, w], [-w, 0]])
B = lambda x, y: sp.Matrix([0, x[0]*y[0]/w + e*c*(x[0]*y[1]+x[1]*y[0])/2])
q = [v for val, m, vs in A.eigenvects() if sp.simplify(val-I*w) == 0 for v in vs][0]
p = [v for val, m, vs in A.T.eigenvects() if sp.simplify(val+I*w) == 0 for v in vs][0]
p = p/sp.conjugate((p.H*q)[0]); qb = q.conjugate(); ip = lambda a, v: (a.H*v)[0]
t2 = -2*ip(p, B(q, A.inv()*B(q, qb))); t3 = ip(p, B(qb, ((2*I*w)*sp.eye(2)-A).inv()*B(q, q)))
l1 = sp.simplify(sp.re(sp.expand(t2+t3))/(2*w))
ok1 = sp.simplify(l1/(e*c)) != 0 and sp.simplify(sp.diff(l1/(e*c), e)) == 0
print('l1 =', l1, 'ok' if ok1 else 'FAIL')
target = 1/8 if '--control' in sys.argv else 1/16
ok2 = True
for eps in (0.05, 0.02):
    for r0 in (0.05, 0.1):
        f = lambda T, s: [s[1], -2*s[0]+s[0]**2+eps*s[0]*s[1]]
        ev = lambda T, s: s[1]; ev.direction = -1
        sol = solve_ivp(f, [0, 20], [r0, 0], events=ev, rtol=1e-12, atol=1e-14, max_step=0.01)
        k = [i for i, t in enumerate(sol.t_events[0]) if t > 1][0]
        d = (sol.y_events[0][k][0]-r0)/sol.t_events[0][k]/r0**3/eps
        print(f'eps={eps} r0={r0}: drift/(eps c r^3) = {d:.5f}  target {target:.5f}')
        ok2 &= abs(d-target) < 0.05*target
print('PASS' if ok1 and ok2 else 'FAIL'); sys.exit(0 if ok1 and ok2 else 1)
