"""Table 2 (BT asymptotics on model M) and Table 3 (DAE-time period vs desingularised-time period).
Writes ../results/modelM_scaling.csv and ../results/modelM_periods.csv. Exit 1 on failure.
Use --control to run the failure control (a wrong homoclinic constant, 1/2 instead of 5/7, must make the check fail)."""
import sys,csv,numpy as np
from modelM import ModelM
control='--control' in sys.argv
target_hom=0.5 if control else 5/7
rows=[]
for p in [0.2,0.1,0.05,0.025,0.0125]:
    m=ModelM(0.5,1.0,p);qH=m.hopf_q();qh=m.hom_q()
    rows.append((p,qH,qh,m.ratio(qH),m.ratio(qh)))
    print(f"p={p:7.4f} qHopf={qH:.6e} qhom={qh:.6e} Hopf ratio={m.ratio(qH):.4f} hom ratio={m.ratio(qh):.4f}",flush=True)
ok=abs(rows[-1][3]-1)<0.02 and abs(rows[-1][4]-target_hom)<0.02
if not control:
    with open('../results/modelM_scaling.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['p','q_Hopf','q_hom','mu/(B*delta)_at_Hopf','mu/(B*delta)_at_hom']);w.writerows(rows)
    m=ModelM(0.5,1.0,0.05);qh=rows[2][2]
    prow=[]
    for q in [0.0225,0.0215,0.0212,0.0210,0.02080,0.02070,0.02065]:
        r=m.cycle_periods(q)
        if r is None or r[3]>1e-6:print("period not converged at",q);ok=False;continue
        prow.append((q,q-qh,r[0],r[1],r[2]))
        print(f"q={q:.4f} q-q_hom={q-qh:.2e} T_tau={r[0]:.3f} T_DAE={r[1]:.4f} xmax={r[2]:.5f}",flush=True)
    with open('../results/modelM_periods.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['q','q_minus_q_hom','T_tau','T_DAE','x_at_section']);w.writerows(prow)
    if len(prow)<3 or not(prow[-1][2]>prow[0][2] and abs(prow[-1][3]-prow[0][3])<0.05*prow[0][3]):ok=False
if not control:
    base=ModelM(0.5,1.0,0.05).hom_q();dev=0.0
    for eps,rt in [(1e-6,1e-12),(1e-8,1e-12),(1e-7,1e-10)]:
        mm=ModelM(0.5,1.0,0.05);mm.eps=eps;mm.rtol=rt;qq=mm.hom_q();dev=max(dev,abs(qq-base)/base)
        print(f"sensitivity eps={eps:g} rtol={rt:g} q_hom={qq:.10e}",flush=True)
    print(f"max relative change of q_hom: {dev:.2e}")
    open('../results/modelM_sensitivity.txt','w').write(f"max relative change of q_hom (p=0.05) under displacement 1e-6..1e-8 and rtol 1e-10..1e-12: {dev:.3e}\n")
    if dev>1e-6:ok=False
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
