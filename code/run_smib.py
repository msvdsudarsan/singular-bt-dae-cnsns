"""Tables 4-5: Hopf and folded-saddle homoclinic curves of the generator model in the (dP, k) plane and the ratio k_hom/k_Hopf, predicted 6/7.
Exit 1 on failure; --control uses 5/7 as predicted ratio (must fail)."""
import sys,csv,warnings,numpy as np
warnings.filterwarnings('ignore')
import smib
control='--control' in sys.argv
pred=5/7 if control else 6/7
rows=[]
for dP in [-0.008,-0.004,-0.002,-0.001,-0.0005]:
    kH=smib.k_hopf(dP);tr,de=smib.trace_det(dP,kH);kh=smib.k_hom(dP,kH)
    rows.append((dP,kH,kh,kh/kH,de));print(f"dP={dP:8.4f} kHopf={kH:.6e} khom={kh:.6e} ratio={kh/kH:.5f} det={de:.3f}",flush=True)
ok=all(np.isfinite(r[3]) for r in rows) and abs(rows[-1][3]-pred)<0.005 and abs(rows[-1][3]-pred)<abs(rows[0][3]-pred)+1e-12
print("Pnose=%.6f Vstar=%.6f"%(smib.Pnose,smib.Vstar))
if not control:
    with open('../results/smib_curves.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['dP','k_Hopf','k_hom','ratio','det_at_Hopf']);w.writerows(rows)
print("PASS" if ok else "FAIL");sys.exit(0 if ok else 1)
