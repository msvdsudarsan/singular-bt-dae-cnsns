"""Regenerate all figures from ../results/*.csv and short integrations."""
import csv,warnings,numpy as np
warnings.filterwarnings('ignore')
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
import smib
plt.rcParams.update({'font.size':9,'axes.grid':True,'grid.alpha':0.25,'figure.dpi':150})
rd=lambda f:[tuple(float(x) for x in r) for r in list(csv.reader(open(f)))[1:]]
sc=rd('../results/modelM_scaling.csv');pe=rd('../results/modelM_periods.csv');sm=rd('../results/smib_curves.csv')
# Fig 1: (p,q) plane of model M
fig,ax=plt.subplots(figsize=(4.6,3.6))
p=np.array([r[0] for r in sc]);qH=np.array([r[1] for r in sc]);qh=np.array([r[2] for r in sc])
ax.plot(p,p-0.5*1.0*p**2,'k-',lw=1.2,label=r'SIB line $q=p-dbp^2$')
ax.plot(p,qH,'o-',color='C3',label='trace-zero')
ax.plot(p,qh,'s-',color='C0',label='singular homoclinic')
ax.fill_between(p,qh,qH,color='C2',alpha=0.2,label='unstable cycle')
ax.set_xlabel('$p$ (position of $\\Sigma$)');ax.set_ylabel('$q$ (parameter in $f_2$)');ax.legend(fontsize=7,loc='upper left')
fig.tight_layout();fig.savefig('../figs/fig_modelM_diagram.pdf');plt.close(fig)
# Fig 2: periods
fig,ax=plt.subplots(figsize=(4.6,3.2))
dq=np.array([r[1] for r in pe]);Tt=np.array([r[2] for r in pe]);Td=np.array([r[3] for r in pe])
ax.semilogx(dq,Tt/Tt[0],'o-',label=r'desingularised time $T_\tau$ (normalised)')
ax.semilogx(dq,Td/Td[0],'s-',label=r'DAE time $T_{\rm DAE}$ (normalised)')
ax.invert_xaxis();ax.set_xlabel('$q-q_{\\rm hom}$');ax.set_ylabel('period / period at first point');ax.legend(fontsize=7)
fig.tight_layout();fig.savefig('../figs/fig_periods.pdf');plt.close(fig)
# Fig 3: generator model curves + portrait
dP=np.array([r[0] for r in sm]);kH=np.array([r[1] for r in sm]);kh=np.array([r[2] for r in sm])
fig,axs=plt.subplots(1,2,figsize=(9.0,3.6))
ax=axs[0]
ax.plot(dP,kH*1e3,'o-',color='C3',label='trace-zero');ax.plot(dP,kh*1e3,'s-',color='C0',label='singular homoclinic')
ax.fill_between(dP,kh*1e3,kH*1e3,color='C2',alpha=0.2)
ax.set_xlabel('$P_m-P_{\\rm nose}$ (p.u.)');ax.set_ylabel('$k$ ($10^{-3}$ p.u. s/rad)');ax.legend(fontsize=7)
dp0=-0.004;kk=0.93*float(smib.k_tz(dp0))
P=smib.Pnose+dp0;sv=smib.saddle(dp0,kk);Ve=smib.regeq(dp0)
f=smib.rhs_fun(dp0,kk,-1)
s0=[Ve-0.0006,0.0]
sol=solve_ivp(f,[0,600],s0,rtol=1e-11,atol=1e-13,max_step=0.02,dense_output=True)
ax=axs[1]
ax.plot(sol.y[0][-4000:],sol.y[1][-4000:],'C2',lw=1.2,label='unstable cycle')
Vg=np.linspace(Ve-0.012,sv[0]+0.01,200);Wg=np.linspace(-0.05,0.05,200);VV,WW=np.meshgrid(Vg,Wg)
GG=smib.gl(VV,WW,P,kk)
ax.contour(VV,WW,GG,levels=[0],colors='k',linewidths=1.2)
ax.plot([sv[0]],[sv[1]],'k^',label='folded saddle on $\\Sigma$');ax.plot([Ve],[0],'ro',label='regular equilibrium')
ax.set_xlabel('$V$ (p.u.)');ax.set_ylabel('$\\omega$ (rad/s)');ax.legend(fontsize=7,loc='upper right')
fig.tight_layout();fig.savefig('../figs/fig_generator.pdf');plt.close(fig)
print('ok')
