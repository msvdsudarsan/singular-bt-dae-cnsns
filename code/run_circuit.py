"""Tunnel-diode circuit with a charge-controlled capacitor (circuit.py): checks of the three predictions.
 (i) trJ_hom/delta_hom -> -(2/7)B  (ii) b_hom/b_Hopf -> 6/7  (iii) b_Hopf/delta -> 2B/nu.
--control halves B; --control-ratio uses 1/2 as target ratio; both must fail (exit status 1)."""
import sys, csv
import circuit
ctrl = '--control' in sys.argv; ctrlr = '--control-ratio' in sys.argv
G = circuit.build()
cf = G.cf; B = cf['B'] * (0.5 if ctrl else 1.0); nu = cf['nu']
print(f"a0={G.a0:.12f} b0={G.b0:.12f} A={cf['A']:.6f} B={cf['B']:.6f} nu={nu:.6f}", flush=True)
rows = []
for da in [-0.02, -0.01, -0.005, -0.0025, -0.00125]:
    r = G.row(da); rows.append(r); print({k: round(float(v), 6) for k, v in r.items()}, flush=True)
if not ctrl and not ctrlr:
    with open('../results/circuit_curves.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['da', 'delta_Hopf', 'delta_hom', 'b_Hopf', 'b_hom', 'ratio', 'slope', 'trJ_hom', 'trJ_hom_over_delta_hom'])
        for r in rows: w.writerow([repr(float(v)) for v in (r['da'], r['delta_hopf'], r['delta_hom'], r['bH'], r['bh'], r['ratio'], r['slope'], r['trJ_hom'], r['trJ_over_delta_hom'])])
        w.writerow(['# A', cf['A'], 'B', cf['B'], 'nu', nu, 'a0', G.a0, 'b0', G.b0])
last = rows[-1]; ok = True
ok &= abs(last['trJ_over_delta_hom'] / (-2 * B / 7) - 1) < 0.01
ok &= abs(last['ratio'] / (0.5 if ctrlr else 6 / 7) - 1) < 0.005
ok &= abs(last['slope'] / (2 * B / nu) - 1) < 0.005
ok &= all(abs(rows[i + 1]['trJ_over_delta_hom'] / (-2 * B / 7) - 1) < abs(rows[i]['trJ_over_delta_hom'] / (-2 * B / 7) - 1) for i in range(len(rows) - 1))
print('PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
