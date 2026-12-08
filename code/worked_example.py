"""Worked example: network-parameter-calibrated single-machine equivalent (X, Q_l from the IEEE 14-bus Thevenin data, other parameters of the Mishra model).
Chain: parameters -> nilpotent point -> A, B, nu -> (H1)-(H4) -> predicted Hopf and homoclinic thresholds -> direct shooting -> errors -> periods.
Run with MODEL=ieee14 (run_all.sh sets it). Writes ../results/worked_example.json; exit 1 if a check fails; --control halves B (must fail)."""
import os, sys, json, warnings, numpy as np, sympy as sp
os.environ['MODEL'] = 'ieee14'
warnings.filterwarnings('ignore')
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
import mishra as m
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ctrl = '--control' in sys.argv
cf = m.coeffs(); B = cf['B'] * (0.5 if ctrl else 1.0); A = cf['A']
nu = float(sp.diff(m.f1x_expr, m.k).subs({m.y: m.ystar, m.w: 0, m.Pm: m.Pnose, m.k: m.k0}))
dP = -5e-4
d0 = m.delta(dP, m.k0)                              # delta along kappa = 0 (equal to delta_P * dP to first order)
kH_pred = 2 * B / nu * d0; kh_pred = (12 / 7) * B / nu * d0
kH = m.kappa_hopf(dP) - m.k0; kh = m.kappa_hom(dP, kH + m.k0) - m.k0
J0 = np.array([[sp.N(sp.diff(e, v).subs({m.y: m.ystar, m.w: 0, m.Pm: m.Pnose, m.k: m.k0})) for v in (m.y, m.w)] for e in (m.f1, m.g * m.f2)], float)
out = dict(model='network-parameter-calibrated single-machine equivalent', X=m.X, Ql=m.Q, E=m.E, M=m.M, Dg=m.Dg, Dl=m.Dl_,
           y_star=m.ystar, P_nose=m.Pnose, k0=m.k0, A=A, B=cf['B'], nu=nu, g_x=cf['gx'], g_y=cf['gy'], f1y=cf['f1y'], f2x=cf['f2x'], f2y=cf['f2y'],
           f1xx=cf['f1xx'], f1x_residual=cf['f1x'], dP=dP, delta0=d0, kH_pred=kH_pred, kh_pred=kh_pred, kH=kH, kh=kh,
           err_kH=kH / kH_pred - 1, err_kh=kh / kh_pred - 1, ratio=kh / kH, window=kH - kh, window_pred=kH_pred - kh_pred)
out['err_window'] = out['window'] / out['window_pred'] - 1
out['trace_at_hopf'] = float(m.trace_det(dP, kH + m.k0)[0]); out['det_at_hopf'] = float(m.trace_det(dP, kH + m.k0)[1])
out['delta_hopf'] = float(m.delta(dP, kH + m.k0)); out['delta_hom'] = float(m.delta(dP, kh + m.k0))
out['trJ_hom'] = float(m.trace_det(dP, kh + m.k0)[0]); out['trJ_hom_pred'] = float(-2 / 7 * B * out['delta_hom'])
# H1-H4: H4 is the Jacobian determinant of (P,kappa) -> (delta,mu); pullback.py gives the entries, here from first-order differences
mu = lambda P, kk: m.trace_det(P, kk)[0] + B * m.delta(P, kk)
h = 2e-4
dd = (m.delta(-2 * h, m.k0) - m.delta(-h, m.k0)) / (-h); mm = (mu(-2 * h, m.k0) - mu(-h, m.k0)) / (-h)
dk = (m.delta(-h, m.k0 + 2e-3) - m.delta(-h, m.k0 - 2e-3)) / 4e-3; mk = (mu(-h, m.k0 + 2e-3) - mu(-h, m.k0 - 2e-3)) / 4e-3
out['H4_det'] = float(dd * mk - dk * mm)
# shooting residual and sensitivity of kappa_hom to the separatrix seed and tolerances
kk_h = kh + m.k0
out['gap_residual'] = float(m._hit(dP, kk_h, 'u') - m._hit(dP, kk_h, 's'))
sens = {}
for seed, rt in ((1e-7, 1e-12), (1e-8, 1e-12), (1e-6, 1e-12), (1e-7, 1e-10)):
    def hit(which, seed=seed, rt=rt):
        P = m.Pnose + dP; Ve = m.regeq(dP); sv = m.saddle(dP, kk_h)
        ew, ev_ = np.linalg.eig(np.array(m.Jl(sv[0], sv[1], P, kk_h), float)); ew, ev_ = ew.real, ev_.real
        i = np.argmax(ew) if which == 'u' else np.argmin(ew); vec = ev_[:, i]
        if vec[0] * (Ve - sv[0]) < 0: vec = -vec
        s0 = [sv[0] + seed * vec[0], sv[1] + seed * vec[1]]; sg = 1 if which == 'u' else -1
        ev = lambda t, s: float(m.f1l(s[0], s[1], P, kk_h))
        sol = solve_ivp(m.rhs_fun(dP, kk_h, sg), [0, 400], s0, events=ev, rtol=rt, atol=1e-14)
        return sol.y_events[0][0][0]
    def gap_k(kk):
        kk_h_ = kk
        P = m.Pnose + dP; Ve = m.regeq(dP); sv = m.saddle(dP, kk_h_); r = []
        for which in ('u', 's'):
            ew, ev_ = np.linalg.eig(np.array(m.Jl(sv[0], sv[1], P, kk_h_), float)); ew, ev_ = ew.real, ev_.real
            i = np.argmax(ew) if which == 'u' else np.argmin(ew); vec = ev_[:, i]
            if vec[0] * (Ve - sv[0]) < 0: vec = -vec
            s0 = [sv[0] + seed * vec[0], sv[1] + seed * vec[1]]; sg = 1 if which == 'u' else -1
            ev = lambda t, s: float(m.f1l(s[0], s[1], P, kk_h_))
            sol = solve_ivp(m.rhs_fun(dP, kk_h_, sg), [0, 400], s0, events=ev, rtol=rt, atol=1e-14)
            r.append(sol.y_events[0][0][0])
        return r[0] - r[1]
    kr = brentq(gap_k, kk_h - 2e-5, kk_h + 2e-5, xtol=1e-14)
    sens[f'seed={seed:g},rtol={rt:g}'] = kr - m.k0
out['kh_sensitivity'] = sens
# periods of the stable cycle (B<0) as kappa decreases to kappa_hom: forward integration from the unstable manifold of the folded saddle
P = m.Pnose + dP
def cycle(kk):
    sv = m.saddle(dP, kk); Ve = m.regeq(dP)
    ew, ev_ = np.linalg.eig(np.array(m.Jl(sv[0], sv[1], P, kk), float)); ew, ev_ = ew.real, ev_.real
    vec = ev_[:, np.argmax(ew)]
    if vec[0] * (Ve - sv[0]) < 0: vec = -vec
    s0 = [sv[0] + 1e-7 * vec[0], sv[1] + 1e-7 * vec[1], 0.0]
    rhs = lambda t, s: [float(a) for a in m.fl(s[0], s[1], P, kk).ravel()] + [abs(float(m.gl(s[0], s[1], P, kk)))]
    up = lambda t, s: s[1]; up.direction = 1
    sol = solve_ivp(rhs, [0, 4000], s0, events=up, rtol=1e-12, atol=1e-14)
    te, ye = sol.t_events[0], sol.y_events[0]
    if len(te) < 6: return None
    T = np.diff(te); D = np.diff(ye[:, 2])
    return float(T[-1]), float(D[-1]), float(abs(T[-1] / T[-2] - 1)), float(abs(D[-1] / D[-2] - 1))
per = []
for f in (0.5, 0.25, 0.1, 0.05, 0.02, 0.01):
    kk = kh + m.k0 + f * (kH - kh); r = cycle(kk)
    if r: per.append(dict(frac=f, kappa=kk - m.k0, T_tau=r[0], T_DAE=r[1], conv_tau=r[2], conv_DAE=r[3]))
out['periods'] = per
ok = abs(out['err_kH']) < 0.01 and abs(out['err_kh']) < 0.01 and abs(out['ratio'] / (6 / 7) - 1) < 0.005 and abs(out['H4_det']) > 1e-3
ok &= abs(out['trJ_hom'] / out['trJ_hom_pred'] - 1) < 0.01 and abs(out['gap_residual']) < 1e-8
ok &= len(per) >= 4 and all(p['conv_DAE'] < 1e-3 and p['conv_tau'] < 2e-3 for p in per) and per[-1]['T_tau'] > 1.5 * per[0]['T_tau'] and abs(per[-1]['T_DAE'] / per[0]['T_DAE'] - 1) < 0.2
for k_ in ('err_kH','err_kh','ratio','H4_det','trJ_hom','trJ_hom_pred','gap_residual','err_window'): print(k_, out[k_])
if not ctrl: json.dump(out, open('../results/worked_example.json', 'w'), indent=1, default=float)
print(json.dumps({k: v for k, v in out.items() if k != 'kh_sensitivity'}, indent=0, default=float)[:2500]); print(sens)
print('PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
