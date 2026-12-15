"""Converts the oscillation window of the stylised generator (Table of trace-zero and loop values of k)
into the dimensionless reactive frequency sensitivity used in load measurements,
    Kqf = (dQ/Q_L)/(df/f0),   with dQ = k*omega, omega = 2*pi*df (rad/s), Q_L = Q0 + b*V_e^2,
so Kqf = 2*pi*f0*k/Q_L.  f0 = 50 Hz, the frequency for which M = 0.0191 s^2/rad corresponds to H = 3 s.
The measured range is the one reported for nine frequency-dependent domestic appliances in
Geis-Schroer et al., IEEE Trans. Ind. Appl. 60(6) (2024) 9184-9194, Section IV-A: Kqf from -3.1 to 6.6
(perturbation tests at 50 +/- 1 Hz).  Writes ../results/measured_kqf.csv and ../results/kqf.tex.
Exit 1 if any window is not inside the measured range; --control multiplies k by 10 (must fail)."""
import sys,csv,math
import smib
control='--control' in sys.argv
F0=50.0;KQF_MIN,KQF_MAX=-3.1,6.6
scale=10.0 if control else 1.0
rows=[r for r in csv.reader(open('../results/smib_curves.csv'))][1:]
out=[];ok=True
for r in rows:
    dP,ktz,khom=float(r[0]),float(r[1])*scale,float(r[2])*scale
    Ve=smib.regeq(dP);QL=smib.Q+smib.b*Ve**2
    c=2*math.pi*F0/QL;Ktz,Khom=c*ktz,c*khom
    inside=KQF_MIN<=min(Ktz,Khom) and max(Ktz,Khom)<=KQF_MAX
    ok=ok and inside
    out.append((dP,Ve,QL,ktz,khom,Ktz,Khom,inside))
    print(f"dP={dP:8.4f} V_e={Ve:.5f} Q_L={QL:.5f} Kqf window [{Ktz:.4f}, {Khom:.4f}] inside measured range: {inside}")
if not control:
    with open('../results/measured_kqf.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['dP','V_e','Q_L','k_tz','k_hom','Kqf_tz','Kqf_hom','inside_measured_range'])
        w.writerows(out)
    big,small=out[0],out[-1]
    with open('../results/kqf.tex','w') as f:
        f.write(f"\\newcommand{{\\KqfTzFar}}{{{big[5]:.2f}}}\n\\newcommand{{\\KqfHomFar}}{{{big[6]:.2f}}}\n")
        f.write(f"\\newcommand{{\\KqfTzNear}}{{{small[5]:.3f}}}\n\\newcommand{{\\KqfHomNear}}{{{small[6]:.3f}}}\n")
        f.write(f"\\newcommand{{\\KqfdPFar}}{{{big[0]:.3f}}}\n\\newcommand{{\\KqfdPNear}}{{{small[0]:.4f}}}\n")
        f.write(f"\\newcommand{{\\KqfQL}}{{{big[2]:.3f}}}\n")
print("PASS" if ok else "FAIL");sys.exit(0 if ok else 1)
