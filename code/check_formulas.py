"""Absolute check of the first-order trace-zero (tz) prediction  k_tz = 2 B delta / nu_k  for the generator model.
B = f1xx + g_x f2y + g_y f2x,  A = f1y g_x f2x,  nu_k = d/dk f1x,  delta=(p-q)/2 with p = V*, q = regular equilibrium.
Writes ../results/smib_coefficients.csv; exit 1 on failure (--control halves B, must fail)."""
import sys,csv,warnings,sympy as sp
warnings.filterwarnings('ignore')
import smib
control='--control' in sys.argv
V,w,Pm,k=smib.V,smib.w,smib.Pm,smib.k
vals={V:smib.Vstar,w:0,Pm:smib.Pnose,k:0}
ev=lambda e:float(sp.N(e.subs(vals)))
g,f1,f2=smib.g,smib.f1,smib.f2
gx,gy=ev(sp.diff(g,V)),ev(sp.diff(g,w))
f1y,f1xx=ev(sp.diff(f1,w)),ev(sp.diff(f1,V,2))
f2x,f2y=ev(sp.diff(f2,V)),ev(sp.diff(f2,w))
assert abs(ev(g))<1e-9 and abs(ev(f1))<1e-9 and abs(ev(f2))<1e-8 and abs(ev(sp.diff(f1,V)))<1e-9
A=f1y*gx*f2x;B=f1xx+gx*f2y+gy*f2x;nu_k=ev(sp.diff(sp.diff(f1,V),k))
if control:B*=0.5
pred=2*B/nu_k
rows=[]
for dP in [-0.002,-0.001,-0.0005,-0.00025]:
    dl=(smib.Vstar-smib.regeq(dP))/2;kH=smib.k_tz(dP);rows.append((dP,dl,kH,kH/dl,pred))
    print(f"dP={dP:9.5f} delta={dl:.4e} ktz/delta={kH/dl:.5f} predicted 2B/nu_k={pred:.5f}")
ok=abs(rows[-1][3]/pred-1)<2e-3 and abs(rows[-1][3]/pred-1)<abs(rows[0][3]/pred-1)
if not control:
    with open('../results/smib_coefficients.csv','w',newline='') as f:
        c=csv.writer(f);c.writerow(['A','B','nu_k','g_x','f1y','f1xx','f2x','f2y']);c.writerow([A,B,nu_k,gx,f1y,f1xx,f2x,f2y])
        c.writerow([]);c.writerow(['dP','delta','k_tz','k_tz/delta','pred_2B/nu_k']);c.writerows(rows)
print("PASS" if ok else "FAIL");sys.exit(0 if ok else 1)
