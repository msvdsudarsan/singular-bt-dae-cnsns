"""Robustness of the three laws for the circuit model under perturbations of higher-order terms.
Cases: base; R=2; g = -x(1+0.7x); quartic term 1.0 x^4 in I_D; f1 = y(1+0.5x) - I_D; nonlinear inductor ell=0.8; all together.
For each case: relative deviations of the slope, the ratio and trJ_hom/delta_hom at three values of da, with the observed order p=log(e0/e2)/log(d0/d2) computed from the actual distances (Hopf distance for slope and ratio, homoclinic distance for the trace).
--control halves B in the predictions of every case; the check must then fail (exit status 1)."""
import sys, csv, math
import circuit
ctrl = '--control' in sys.argv
cases = [('base', {}), ('capacitance c2=0.7', dict(c2=0.7)), ('quartic q4=1', dict(q4=1.0)), ('coupling s=0.5', dict(s=0.5)),
         ('inductor ell=0.8', dict(ell=0.8)), ('series resistance R=2', dict(R=2.0)), ('all four', dict(c2=0.7, q4=1.0, s=0.5, ell=0.8))]
das = [-0.01, -0.005, -0.0025]
import numpy as np
out = []; ok = True
for name, kw in cases:
    G = circuit.build(**kw); cf = G.cf; B = cf['B'] * (0.5 if ctrl else 1.0); nu = cf['nu']
    rec = []
    for da in das:
        r = G.row(da)
        rec.append(dict(dH=r['delta_hopf'], dh=r['delta_hom'],
                        e_slope=abs(r['slope'] / (2 * B / nu) - 1), e_ratio=abs(r['ratio'] / (6 / 7) - 1),
                        e_trace=abs(r['trJ_over_delta_hom'] / (-2 * B / 7) - 1)))
    # observed order p = log(e0/e2)/log(delta0/delta2) with the actual distances:
    # Hopf distance for the slope and ratio diagnostics, homoclinic distance for the trace diagnostic
    def order(key, dkey, i, j):
        return math.log(rec[i][key] / rec[j][key]) / math.log(rec[i][dkey] / rec[j][dkey])
    o = {k: (order(k, d, 0, 2), order(k, d, 0, 1), order(k, d, 1, 2)) for k, d in (('e_slope', 'dH'), ('e_ratio', 'dH'), ('e_trace', 'dh'))}
    out.append((name, cf['A'], cf['B'], nu, rec, o))
    print(name, 'A=%.4f B=%.4f nu=%.4f' % (cf['A'], cf['B'], nu), 'delta_hopf', [round(t['dH'], 6) for t in rec],
          'orders(slope,ratio,trace)', [round(o[k][0], 3) for k in ('e_slope', 'e_ratio', 'e_trace')], flush=True)
    ok &= all(rec[2][k] < 0.02 for k in ('e_ratio', 'e_trace')) and all(rec[2][k] < rec[0][k] for k in ('e_slope', 'e_ratio', 'e_trace'))
if not ctrl:
    with open('../results/robustness.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['case', 'A', 'B', 'nu', 'da', 'delta_Hopf', 'delta_hom', 'dev_slope', 'dev_ratio', 'dev_trace',
                    'order_slope_0_2', 'order_ratio_0_2', 'order_trace_0_2'])
        for name, A, B, nu, rec, o in out:
            for da, t in zip(das, rec):
                w.writerow([name, repr(float(A)), repr(float(B)), repr(float(nu)), da, repr(float(t['dH'])), repr(float(t['dh'])), repr(float(t['e_slope'])), repr(float(t['e_ratio'])), repr(float(t['e_trace'])),
                            repr(float(o['e_slope'][0])), repr(float(o['e_ratio'][0])), repr(float(o['e_trace'][0]))])
print('PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
