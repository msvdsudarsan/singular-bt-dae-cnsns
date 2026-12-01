"""Single generator with a frequency-sensitive reactive load (stylised voltage-angle model).
 delta' = omega ;  M omega' = Pm - D omega - (E V / X) sin(delta) ;
 0 = (E V cos(delta) - V^2)/X - Q0 - b V^2 - k omega.
Chart (V, omega):  cos(delta) = c(V,omega) = [X (Q0 + b V^2 + k omega) + V^2]/(E V),  delta = Delta(V,omega).
 g V_t = f1,  omega_t = f2   with  g = Delta_V,  f1 = omega - Delta_omega F,  f2 = F,
 F = (Pm - D omega - (E V/X) sin Delta)/M.     Desingularised field:  V' = f1,  omega' = g f2."""
import numpy as np, sympy as sp
from scipy.optimize import brentq,fsolve
from scipy.integrate import solve_ivp
V,w,Pm,k=sp.symbols('V w Pm k',real=True)
E,X,b,M,D,Q=1.0,0.4,0.2,0.0191,0.05,0.5
c=(X*(Q+b*V**2+k*w)+V**2)/(E*V)
Dl=sp.acos(c);F=(Pm-D*w-(E*V/X)*sp.sin(Dl))/M
g=sp.diff(Dl,V);f1=w-sp.diff(Dl,w)*F;f2=F
fld=sp.Matrix([f1,g*f2]);Jm=fld.jacobian([V,w])
fl=sp.lambdify((V,w,Pm,k),fld,'numpy');Jl=sp.lambdify((V,w,Pm,k),Jm,'numpy')
gl=sp.lambdify((V,w,Pm,k),g,'numpy');f1l=sp.lambdify((V,w,Pm,k),f1,'numpy')
cc=lambda v:(X*(Q+b*v**2)+v**2)/(E*v)
Vstar=np.sqrt(X*Q/(1+b*X))
Phi=lambda v:(E*v/X)*np.sqrt(max(1-cc(v)**2,0.0))
Pnose=Phi(Vstar)
def regeq(dP):return brentq(lambda v:Phi(v)-(Pnose+dP),Vstar-0.08,Vstar+0.08)
def trace_det(dP,kk):
    J=np.array(Jl(regeq(dP),0.0,Pnose+dP,kk),float);return np.trace(J),np.linalg.det(J)
def k_hopf(dP):return brentq(lambda kk:trace_det(dP,kk)[0],-0.05,0.0,xtol=1e-14)
def saddle(dP,kk):
    P=Pnose+dP
    return fsolve(lambda z:[float(gl(z[0],z[1],P,kk)),float(f1l(z[0],z[1],P,kk))],[Vstar,0.0],xtol=1e-14)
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
    sol=solve_ivp(rhs_fun(dP,kk,sg),[0,60],s0,events=ev,rtol=1e-12,atol=1e-14)
    return sol.y_events[0][0][0] if len(sol.t_events[0]) else np.nan
def k_hom(dP,kH):
    gap=lambda kk:_hit(dP,kk,'u')-_hit(dP,kk,'s')
    ks=np.linspace(0.3*kH,1.0*kH,25);gs=[gap(x) for x in ks]
    for i in range(len(ks)-1):
        if np.isfinite(gs[i]) and np.isfinite(gs[i+1]) and gs[i]*gs[i+1]<0:
            return brentq(gap,ks[i],ks[i+1],xtol=1e-13)
    return np.nan
