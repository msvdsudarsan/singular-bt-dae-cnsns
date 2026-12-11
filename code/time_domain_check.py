r"""Time-domain check of the DAE-time period for the worked example (calibrated single-machine equivalent).

The paper obtains T_DAE = \oint |g| dtau from the desingularised flow. Here the cycle is integrated a second way: directly in the
DAE time t, as the ordinary system  x' = f1/g, y' = f2  (legitimate on a cycle, which stays at a positive distance from {g = 0}),
started from a point of the cycle found in the tau-flow. The period measured in t must agree with T_DAE from worked_example.json.
Run with MODEL=ieee14 (run_all.sh sets it). Exit 1 if a check fails. --control compares with the desingularised period T_tau instead,
which must be rejected."""
import os, sys, json, warnings, numpy as np, sympy as sp
os.environ['MODEL'] = 'ieee14'
warnings.filterwarnings('ignore')
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
import mishra as m
from scipy.integrate import solve_ivp

ctrl = '--control' in sys.argv
W = json.load(open('../results/worked_example.json'))
dP, k0 = W['dP'], W['k0']; P = m.Pnose + dP
# original DAE functions, lambdified here from the symbolic definitions (not through the desingularised field)
sym = (m.y, m.w, m.Pm, m.k)
g_, f1_, f2_ = (sp.lambdify(sym, e, 'numpy') for e in (m.g, m.f1, m.f2))

def tau_cycle_point(kk):
    sv = m.saddle(dP, kk); Ve = m.regeq(dP)
    ew, ev_ = np.linalg.eig(np.array(m.Jl(sv[0], sv[1], P, kk), float)); ew, ev_ = ew.real, ev_.real
    vec = ev_[:, np.argmax(ew)]
    if vec[0] * (Ve - sv[0]) < 0: vec = -vec
    s0 = [sv[0] + 1e-7 * vec[0], sv[1] + 1e-7 * vec[1]]
    rhs = lambda t, s: [float(a) for a in m.fl(s[0], s[1], P, kk).ravel()]
    up = lambda t, s: s[1]; up.direction = 1
    sol = solve_ivp(rhs, [0, 4000], s0, events=up, rtol=1e-12, atol=1e-14)
    return sol.y_events[0][-1]

rows, ok = [], True
for p in W['periods']:
    if p['frac'] not in (0.5, 0.1, 0.01): continue
    kk = p['kappa'] + k0
    s0 = tau_cycle_point(kk)
    sg = np.sign(g_(s0[0], s0[1], P, kk))
    gmin = None
    rhs = lambda t, s: [f1_(s[0], s[1], P, kk) / g_(s[0], s[1], P, kk), f2_(s[0], s[1], P, kk)]
    up = lambda t, s: s[1]; up.direction = 1
    # tau-forward corresponds to t-forward if g > 0 and to t-backward if g < 0
    sol = solve_ivp(rhs, [0, sg * 0.6], s0, events=up, rtol=1e-12, atol=1e-14, dense_output=True)
    te, ye = sol.t_events[0], sol.y_events[0]
    if len(te) < 2: ok = False; print('FAIL: no return in t-domain for kappa =', kk - k0); continue
    T_t = abs(te[1] - te[0]); closure = float(np.linalg.norm(ye[1] - ye[0]) / max(np.linalg.norm(ye[0]), 1e-12))
    ts = np.linspace(0, te[1], 4000); gvals = np.array([g_(*sol.sol(t), P, kk) for t in ts])
    gmin = float(np.min(np.abs(gvals)))
    ref = p['T_tau'] if ctrl else p['T_DAE']
    rel = T_t / ref - 1
    rows.append(dict(frac=p['frac'], kappa=p['kappa'], sign_g=float(sg), T_t=T_t, T_DAE=p['T_DAE'], T_tau=p['T_tau'], rel_diff=rel, closure=closure, min_abs_g=gmin))
    ok &= abs(rel) < 1e-3 and closure < 1e-3 and gmin > 0
    print(f"f={p['frac']}: sgn g={sg:+.0f}  T_t={T_t:.8f}  T_DAE={p['T_DAE']:.8f}  rel.diff={rel:+.2e}  closure={closure:.1e}  min|g| on cycle={gmin:.3e}")
ok &= len(rows) == 3
if not ctrl:
    import csv
    with open('../results/time_domain_check.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print('PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
