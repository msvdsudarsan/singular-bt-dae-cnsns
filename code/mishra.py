"""One generator, one bus, reactive load Ql(1+k x2): the model of C. Mishra (IEEE Trans. Power Syst. 36(4), Case 2; k=0 in the journal version, k=1 in the preprint arXiv:2007.10813),
with published values X=0.5, E=1, M=1, Dg=1, Dl=1, Ql=0.1.
 x1' = x2 + (Pm - (E y/X) sin x1)/Dl ; M x2' = Pm - (E y/X) sin x1 - Dg x2 ; 0 = (E y cos x1 - y^2)/X - Ql (1 + k x2).
Published loads: k=0 (journal), k=1 (preprint). Chart (y, x2): cos x1 = c(y,x2); g=Delta_y, f1=F1-Delta_w F2, f2=F2; desingularised y'=f1, w'=g f2."""
import numpy as np, sympy as sp
from scipy.optimize import brentq,fsolve
from scipy.integrate import solve_ivp
y,w,Pm,k=sp.symbols('y w Pm k',real=True)
import os
E,X,M,Dg,Dl_,Q=1.0,0.5,1.0,1.0,1.0,0.1
if os.environ.get('MODEL')=='ieee14':
    _t=eval(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','results','ieee14_thevenin.txt')).read().replace('np.float64',''))
    X,Q=round(_t['X'],6),_t['Qd']
c=(y**2+X*Q*(1+k*w))/(E*y);Dlt=sp.acos(c);Pe=(E*y/X)*sp.sin(Dlt)
F1=w+(Pm-Pe)/Dl_;F2=(Pm-Pe-Dg*w)/M
g=sp.diff(Dlt,y);f1=F1-sp.diff(Dlt,w)*F2;f2=F2
fld=sp.Matrix([f1,g*f2]);Jm=fld.jacobian([y,w])
fl=sp.lambdify((y,w,Pm,k),fld,'numpy');Jl=sp.lambdify((y,w,Pm,k),Jm,'numpy')
gl=sp.lambdify((y,w,Pm,k),g,'numpy');f1l=sp.lambdify((y,w,Pm,k),f1,'numpy')
ystar=np.sqrt(X*Q);Pnose=float((E*ystar/X)*np.sqrt(1-((ystar**2+X*Q)/(E*ystar))**2))
f1x_expr=sp.diff(f1,y)
def f1x(kk):return float(f1x_expr.subs({y:ystar,w:0,Pm:Pnose,k:kk}))
_a,_b=f1x(0.0),f1x(1.0);k0=brentq(f1x,-1e3,1e3,xtol=1e-14) if _a*f1x(-1e3)<0 or _a*f1x(1e3)<0 else float('nan')
k0=-_a/(_b-_a)
cc=lambda v:(v**2+X*Q)/(E*v)
Phi=lambda v:(E*v/X)*np.sqrt(max(1-cc(v)**2,0.0))
def regeq(dP):return brentq(lambda v:Phi(v)-(Pnose+dP),ystar-0.05,ystar+0.05)
def trace_det(dP,kk):
    J=np.array(Jl(regeq(dP),0.0,Pnose+dP,kk),float);return np.trace(J),np.linalg.det(J)
def saddle(dP,kk):
    P=Pnose+dP
    return fsolve(lambda z:[float(gl(z[0],z[1],P,kk)),float(f1l(z[0],z[1],P,kk))],[ystar,0.0],xtol=1e-12)
def delta(dP,kk):return 0.5*(saddle(dP,kk)[0]-regeq(dP))
def kappa_hopf(dP,span=0.6):
    return brentq(lambda kk:trace_det(dP,kk)[0],k0-span,k0+span,xtol=1e-14)
def rhs_fun(dP,kk,sg=1):
    P=Pnose+dP
    return lambda t,s:[sg*float(a) for a in fl(s[0],s[1],P,kk).ravel()]
def _hit(dP,kk,which):
    P=Pnose+dP;Ve=regeq(dP);sv=saddle(dP,kk)
    ew,ev_=np.linalg.eig(np.array(Jl(sv[0],sv[1],P,kk),float));ew=ew.real;ev_=ev_.real
    i=np.argmax(ew) if which=='u' else np.argmin(ew);vec=ev_[:,i]
    if vec[0]*(Ve-sv[0])<0:vec=-vec
    s0=[sv[0]+1e-7*vec[0],sv[1]+1e-7*vec[1]];sg=1 if which=='u' else -1
    ev=lambda t,s:float(f1l(s[0],s[1],P,kk))
    sol=solve_ivp(rhs_fun(dP,kk,sg),[0,400],s0,events=ev,rtol=1e-12,atol=1e-14)
    return sol.y_events[0][0][0] if len(sol.t_events[0]) else np.nan
def kappa_hom(dP,kH,lo=0.2,hi=1.0,n=30):
    gap=lambda kk:_hit(dP,kk,'u')-_hit(dP,kk,'s')
    ks=k0+np.linspace(lo,hi,n)*(kH-k0);gs=[gap(x) for x in ks]
    for i in range(len(ks)-1):
        if np.isfinite(gs[i]) and np.isfinite(gs[i+1]) and gs[i]*gs[i+1]<0:
            return brentq(gap,ks[i],ks[i+1],xtol=1e-13)
    return np.nan
def coeffs():
    sub={y:ystar,w:0,Pm:Pnose,k:k0}
    d=lambda e:float(e.subs(sub))
    gx=d(sp.diff(g,y));gy=d(sp.diff(g,w));f1y=d(sp.diff(f1,w));f2x=d(sp.diff(f2,y));f2y=d(sp.diff(f2,w));f1xx=d(sp.diff(f1,y,2))
    return dict(A=f1y*gx*f2x,B=f1xx+gx*f2y+gy*f2x,gx=gx,gy=gy,f1y=f1y,f2x=f2x,f2y=f2y,f1xx=f1xx,f1x=d(f1x_expr))
if __name__=='__main__':
    print('ystar',ystar,'Pnose',Pnose,'k0',k0);cf=coeffs();print(cf)
    for dP in [-0.004,-0.002]:
        kH=kappa_hopf(dP);kh=kappa_hom(dP,kH);
        Th=trace_det(dP,kh)[0] if np.isfinite(kh) else np.nan
        dl=delta(dP,kh) if np.isfinite(kh) else np.nan
        print(dP,'delta',delta(dP,kH),'kH-k0',kH-k0,'kh-k0',kh-k0,'T_hom/delta',Th/dl,'-(2/7)B',-2/7*cf['B'])
