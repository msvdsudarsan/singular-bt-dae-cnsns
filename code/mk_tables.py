"""Generate LaTeX table bodies from the CSV results (numbers are copied, not retyped)."""
import csv
rd=lambda f:[r for r in csv.reader(open(f))]
sc=rd('../results/modelM_scaling.csv')[1:]
pe=rd('../results/modelM_periods.csv')[1:]
co=rd('../results/smib_coefficients.csv')
sm=rd('../results/smib_curves.csv')[1:]
out=open('../results/tables.tex','w')
out.write('% Table 1 rows\n')
for r in sc:out.write(f"{float(r[0]):.4f} & {float(r[1]):.5f} & {float(r[2]):.5f} & {float(r[3]):.4f} & {float(r[4]):.4f}\\\\\n")
out.write('% Table 2 rows\n')
for r in [x for x in pe if abs(float(x[0])-0.0212)>1e-9]:out.write(f"{float(r[0]):.5f} & {float(r[1]):.2e} & {float(r[2]):.2f} & {float(r[3]):.4f}\\\\\n")
out.write('% Table 3 rows\n')
for r in sm:out.write(f"{float(r[0]):.4f} & {float(r[1])*1e3:.4f} & {float(r[2])*1e3:.4f} & {float(r[3]):.5f}\\\\\n")
hdr=co[0];vals=co[1]
out.write('% coefficients: '+' '.join(f"{h}={float(v):.6g}" for h,v in zip(hdr,vals))+'\n')
out.write('% Table 4 rows\n')
for r in co[4:]:out.write(f"{float(r[0]):.5f} & {float(r[1])*1e4:.4f} & {float(r[2])*1e3:.4f} & {float(r[3]):.5f} & {float(r[4]):.5f}\\\\\n")
rb=rd('../results/robustness.csv')[1:]
lab={'base':'base circuit','series resistance R=2':'$R=2$','capacitance c2=0.7':'$g=-x(1+0.7x)$','quartic q4=1':'$+x^4$ in $I_D$','coupling s=0.5':'$f_1=y(1+0.5x)-I_D$','inductor ell=0.8':'$L(1+0.8(i-i_0))$','all four':'all four perturbations'}
out.write('% Table 5 rows\n')
for r in rb:out.write(f"{lab[r[0]]} & {float(r[2]):.0f} & {float(r[4])*100:.3f} & {float(r[5])*100:.3f} & {float(r[6])*100:.3f}\\\\\n")
out.close()
