"""Published single-machine model (Mishra, IEEE Trans. Power Syst. 36(4), Case 2; preprint arXiv:2007.10813): checks of the three predictions.
 (i) T_hom/delta -> -(2/7)B  (ii) kappa_hom/kappa_Hopf -> 6/7  (iii) kappa_Hopf/delta -> 2B/nu.  --control: B halved; --control-ratio: ratio target 1/2; both must fail."""
import sys,csv,warnings,numpy as np,sympy as sp
warnings.filterwarnings('ignore')
import mishra as m
import os
ctrl='--control' in sys.argv;ctrlr='--control-ratio' in sys.argv;tag='_ieee14' if os.environ.get('MODEL')=='ieee14' else ''
cf=m.coeffs();B=cf['B']*(0.5 if ctrl else 1.0)
nu=float(sp.diff(m.f1x_expr,m.k).subs({m.y:m.ystar,m.w:0,m.Pm:m.Pnose,m.k:m.k0}))
rows=[];print(f"k0={m.k0:.12f} Pnose={m.Pnose:.12f} A={cf['A']:.6f} B={cf['B']:.6f} nu={nu:.6f} f1x={cf['f1x']:.2e}")
for dP in [-0.008,-0.004,-0.002,-0.001,-0.0005]:
    kH=m.kappa_hopf(dP);kh=m.kappa_hom(dP,kH)
    dl=m.delta(dP,kH);T=m.trace_det(dP,kh)[0];dh=m.delta(dP,kh)
    r=dict(dP=dP,delta=dl,kH=kH-m.k0,kh=kh-m.k0,ratio=(kh-m.k0)/(kH-m.k0),slope=(kH-m.k0)/dl,Thom=T/dh)
    rows.append(r);print({a:round(b,6) for a,b in r.items()})
with open(f'../results/mishra_curves{tag}.csv','w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['dP','delta','kappa_Hopf','kappa_hom','ratio','slope','T_hom_over_delta']);
    for r in rows:wr.writerow([r['dP'],r['delta'],r['kH'],r['kh'],r['ratio'],r['slope'],r['Thom']])
    wr.writerow(['# A',cf['A'],'B',cf['B'],'nu',nu,'k0',m.k0])
last=rows[-1];ok=True
ok&=abs(last['Thom']/(-2*B/7)-1)<0.01
ok&=abs(last['ratio']/((0.5 if ctrlr else 6/7))-1)<0.005
ok&=abs(last['slope']/(2*B/nu)-1)<0.005
ok&=all(abs(rows[i+1]['Thom']/(-2*B/7)-1)<abs(rows[i]['Thom']/(-2*B/7)-1) for i in range(len(rows)-1))
print('PASS' if ok else 'FAIL');sys.exit(0 if ok else 1)
