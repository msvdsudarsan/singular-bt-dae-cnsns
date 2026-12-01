import sympy as sp, numpy as np
from scipy.optimize import brentq
y,w,Pm,k,Dl_,Q,X,E,M,Dg=sp.symbols('y w Pm k Dl Q X E M Dg',positive=True)
def build():
    c=(y**2+X*Q*(1+k*w))/(E*y); Dl=sp.acos(c)
    Pe=(E*y/X)*sp.sin(Dl)
    F1=w+(Pm-Pe)/Dl_; F2=(Pm-Pe-Dg*w)/M
    g=sp.diff(Dl,y); f1=F1-sp.diff(Dl,w)*F2; f2=F2
    return g,f1,f2
g,f1,f2=build()
pub={X:0.5,E:1,M:1,Dg:1,Dl_:1,Q:0.1,k:1}
ys=float(np.sqrt(0.5*0.1)); 
Pn=sp.simplify((E*y/X)*sp.sin(sp.acos((y**2+X*Q)/(E*y)))).subs(pub).subs(y,ys); print('y*',ys,'Pnose',float(Pn))
def val(e,pars,Pmv):
    return float(e.subs(pars).subs({y:ys,w:0,Pm:Pmv}))
Pmv=float(Pn)
for nm,e in [('g',g),('f1',f1),('f2',f2),('f1x',sp.diff(f1,y)),('f1y',sp.diff(f1,w)),('gx',sp.diff(g,y)),('f2x',sp.diff(f2,y))]:
    print(nm,val(e,pub,Pmv))
# scan f1x vs Dl and k
f1x=sp.diff(f1,y)
for Dlv in [0.5,1,2,5,10]:
    p=dict(pub);p[Dl_]=Dlv;print('Dl',Dlv,'f1x',val(f1x,p,Pmv))
for kv in [0,0.5,1,2]:
    p=dict(pub);p[k]=kv;print('k',kv,'f1x',val(f1x,p,Pmv))
print('--- root search for f1x=0 along single parameters (others published)')
def nose(p):
    ysv=float(np.sqrt(float(p[X])*float(p[Q])));
    Pn=(float(p[E])*ysv/float(p[X]))*np.sqrt(1-((ysv**2+float(p[X])*float(p[Q]))/(float(p[E])*ysv))**2);return ysv,Pn
def f1x_at(p):
    ysv,Pn=nose(p)
    return float(f1x.subs(p).subs({y:ysv,w:0,Pm:Pn}))
for par,rng in [(k,np.linspace(-8,3,45)),(Dg,np.linspace(0.05,5,60)),(M,np.linspace(0.05,5,60)),(Q,np.linspace(0.01,0.6,60)),(X,np.linspace(0.3,1.5,60)),(Dl_,np.linspace(0.05,50,200))]:
    vals=[]
    for v in rng:
        p=dict(pub);p[par]=v
        # keep E,X,Q such that nose exists: need c<=1 -> 2 sqrt(XQ)/E<=1
        if 2*np.sqrt(float(p[X])*float(p[Q]))/float(p[E])>0.999: vals.append(np.nan);continue
        vals.append(f1x_at(p))
    vals=np.array(vals);s=np.where(np.isfinite(vals[:-1])&np.isfinite(vals[1:])&(vals[:-1]*vals[1:]<0))[0]
    print(par,'min/max',np.nanmin(vals),np.nanmax(vals),'roots near',[float(rng[i]) for i in s])
