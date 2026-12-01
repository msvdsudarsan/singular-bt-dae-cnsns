"""Robustness of the three laws for the circuit model under perturbations of higher-order terms.
Cases: base; R=2; g = -x(1+0.7x); quartic term 1.0 x^4 in I_D; f1 = y(1+0.5x) - I_D; nonlinear inductor ell=0.8; all together.
For each case: relative deviations of the slope, the ratio and T_hom/delta at delta halved, and the observed order.
--control halves B in the predictions of every case; the check must then fail (exit status 1)."""
import sys, csv, math
import circuit
ctrl = '--control' in sys.argv
cases = [('base', {}), ('capacitance c2=0.7', dict(c2=0.7)), ('quartic q4=1', dict(q4=1.0)), ('coupling s=0.5', dict(s=0.5)),
         ('inductor ell=0.8', dict(ell=0.8)), ('series resistance R=2', dict(R=2.0)), ('all four', dict(c2=0.7, q4=1.0, s=0.5, ell=0.8))]
das = [-0.01, -0.005, -0.0025]
out = []; ok = True
for name, kw in cases:
    G = circuit.build(**kw); cf = G.cf; B = cf['B'] * (0.5 if ctrl else 1.0); nu = cf['nu']
    e = []
    for da in das:
        r = G.row(da)
        e.append((r['delta'], abs(r['slope'] / (2 * B / nu) - 1), abs(r['ratio'] / (6 / 7) - 1), abs(r['Thom'] / (-2 * B / 7) - 1)))
    order = [math.log2(e[0][j] / e[2][j]) / 2 if e[2][j] > 0 else float('nan') for j in (1, 2, 3)]
    out.append((name, cf['A'], cf['B'], nu, e, order))
    print(name, 'A=%.4f B=%.4f nu=%.4f' % (cf['A'], cf['B'], nu), [tuple(round(float(v), 5) for v in t) for t in e], [round(float(o), 2) for o in order], flush=True)
    ok &= all(t < 0.02 for t in e[2][1:]) and all(e[2][j] < e[0][j] for j in (1, 2, 3))
if not ctrl:
    with open('../results/robustness.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['case', 'A', 'B', 'nu', 'dev_slope', 'dev_ratio', 'dev_trace', 'order_slope', 'order_ratio', 'order_trace'])
        for name, A, B, nu, e, o in out: w.writerow([name, A, B, nu, e[2][1], e[2][2], e[2][3], o[0], o[1], o[2]])
print('PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
