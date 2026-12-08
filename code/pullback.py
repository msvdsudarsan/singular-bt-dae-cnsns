"""Physical-parameter pullback of the local map alpha -> (delta, mu) at the codimension-two point (all four models).
alpha = (P, kappa): P is the operating parameter (Delta P, or the source E-E0 in the circuit), kappa the frequency-sensitivity (or conductance) parameter.
The trace-based proxy mu_tilde = tr J_e + B delta satisfies mu_tilde = mu + O(|alpha|^2), so D mu_tilde(0) = D mu(0). It is used only for first-derivative checks, not as an exact off-critical value of mu.
Proposition 3 uses nu = d mu/d kappa != 0 in (C3). For these application tests the code independently computes nu_model = d f1x/d kappa at the critical point; the CSV field `nu` stores this model coefficient, and the check compares the finite-difference estimate of d mu_tilde/d kappa with nu_model. This comparison is an additional model-level numerical check, not a definition of the derivative in Proposition 3.
Also reports trJ_e/delta along kappa = 0, which tends to -2B under (C2). Exit 1 if a condition fails.
--control uses a wrong B (halved): (C2) must fail."""
import sys, os, csv, json, subprocess, numpy as np, sympy as sp, warnings
warnings.filterwarnings('ignore')
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
ctrl = '--control' in sys.argv

def one_model(name):
    if name == 'generator':
        import smib as M
        V, w, Pm, k = M.V, M.w, M.Pm, M.k
        sub = {V: M.Vstar, w: 0, Pm: M.Pnose, k: 0}
        d = lambda e: float(e.subs(sub))
        gx, gy, f1y, f2x, f2y, f1xx = [d(e) for e in (sp.diff(M.g, V), sp.diff(M.g, w), sp.diff(M.f1, w), sp.diff(M.f2, V), sp.diff(M.f2, w), sp.diff(M.f1, V, 2))]
        B = f1xx + gx * f2y + gy * f2x; A_ = f1y * gx * f2x; nu = d(sp.diff(M.f1, V, k)); k0 = 0.0
        delta = lambda P, kk: 0.5 * (M.saddle(P, kk)[0] - M.regeq(P)); tr = lambda P, kk: M.trace_det(P, kk)[0]
        hP, hk = 2e-4, 2e-3
    elif name in ('mishra', 'ieee14'):
        import mishra as M
        cf = M.coeffs(); B = cf['B']; A_ = cf['A']; k0 = M.k0
        nu = float(sp.diff(M.f1x_expr, M.k).subs({M.y: M.ystar, M.w: 0, M.Pm: M.Pnose, M.k: M.k0}))
        delta = M.delta; tr = lambda P, kk: M.trace_det(P, kk)[0]
        hP, hk = 2e-4, 2e-3
    else:
        import circuit
        G = circuit.build(); B = G.cf['B']; A_ = G.cf['A']; nu = G.cf['nu']; k0 = G.b0
        delta = lambda P, kk: G.delta(G.a0 + P, kk); tr = lambda P, kk: G.trace(G.a0 + P, kk)
        hP, hk = 1e-3, 1e-3
    Bu = B * (0.5 if ctrl else 1.0)
    mu = lambda P, kk: tr(P, kk) + Bu * delta(P, kk)
    res = []
    for s in (1.0, 0.5):                      # one-sided P secants and symmetric kappa differences; halve steps to check convergence
        P1, P2 = -s * hP, -2 * s * hP; hh = s * hk
        dP = (delta(P2, k0) - delta(P1, k0)) / (P2 - P1)
        dk = (delta(P1, k0 + hh) - delta(P1, k0 - hh)) / (2 * hh)
        mP = (mu(P2, k0) - mu(P1, k0)) / (P2 - P1)
        mk = (mu(P1, k0 + hh) - mu(P1, k0 - hh)) / (2 * hh)
        res.append((s, dP, dk, mP, mk))
    s, dP, dk, mP, mk = res[-1]
    c1 = float(abs(dk / dP)); c2 = abs(mP / (-Bu * dP) - 1); c3 = abs(mk / nu - 1)
    c1_prev = abs(res[0][2] / res[0][1]); c2_prev = abs(res[0][3] / (-Bu * res[0][1]) - 1)
    ratio_tr = tr(-5e-4, k0) / delta(-5e-4, k0)
    ok = c1 < 5e-3 and c2 < 1e-2 and c3 < 5e-3 and c1 <= c1_prev * 0.75 + 1e-9 and abs(ratio_tr / (-2 * Bu) - 1) < 1e-2
    return dict(model=name, A=float(A_), B=float(B), nu=float(nu), delta_P=float(dP), delta_kappa=float(dk), mu_P=float(mP), mu_kappa=float(mk), C1_rel=float(c1), C2_rel=float(c2), C3_rel=float(c3),
                tr_over_delta_at_k0=float(ratio_tr), minus2B=float(-2 * Bu), ok=bool(ok))

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--one':
        os.environ['MODEL'] = 'ieee14' if sys.argv[2] == 'ieee14' else ''
        print(json.dumps(one_model(sys.argv[2])))
        sys.exit(0)
    rows = []
    for nm in ('generator', 'mishra', 'ieee14', 'circuit'):
        env = dict(os.environ); env['MODEL'] = 'ieee14' if nm == 'ieee14' else ''
        a = [sys.executable, 'pullback.py', '--one', nm] + (['--control'] if ctrl else [])
        out = subprocess.run(a, capture_output=True, text=True, env=env)
        if out.returncode: print(out.stderr[-600:]); sys.exit(2)
        r = json.loads(out.stdout.strip().splitlines()[-1]); rows.append(r)
        print({k: (round(v, 8) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    ok = all(r['ok'] for r in rows)
    if not ctrl:
        with open('../results/pullback.csv', 'w', newline='') as f:
            w = csv.writer(f); w.writerow(list(rows[0].keys()))
            for r in rows: w.writerow([repr(v) for v in r.values()])
    print('PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
