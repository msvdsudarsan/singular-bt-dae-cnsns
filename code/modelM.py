"""Model M:  x' = y + b x^2,  y' = (x-p)(x + d y - q)   (desingularised form of
(x-p) x_t = y + b x^2,  y_t = (x-p)(x + d y - q) - time reparametrised by dt = (x-p) dtau ... see manuscript).
In the DAE chart: g = x-p, f1 = y + b x^2, f2 = x + d y - q  (f1x = 2 b x vanishes at the origin)."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

class ModelM:
    def __init__(self,b=0.5,d=1.0,p=0.1):
        self.b,self.d,self.p=b,d,p
        self.B=d+2*b;self.eps=1e-7;self.rtol=1e-12
    def rhs(self,s,q):
        x,y=s;b,d,p=self.b,self.d,self.p
        return np.array([y+b*x*x,(x-p)*(x+d*y-q)])
    def jac(self,s,q):
        x,y=s;b,d,p=self.b,self.d,self.p
        return np.array([[2*b*x,1.0],[(x+d*y-q)+(x-p),d*(x-p)]])
    def regeq(self,q):
        b,d=self.b,self.d
        r=np.roots([-d*b,1,-q]);x=r[np.argmin(abs(r-q))].real
        return np.array([x,-b*x*x])
    def coords(self,q):
        """Coordinates of Theorem 1: r = x-coordinate of the regular equilibrium (smaller root of r - d b r^2 = q),
        delta=(p-r)/2, sigma=(p+r)/2, mu = a(sigma,0)+K(sigma,0)*eta_w*delta with a=2bx, K=1-d b(x+eta), eta_w=-d/(1-2 d b eta)."""
        b,d,p=self.b,self.d,self.p
        r=self.regeq(q)[0];sigma=(p+r)/2;delta=(p-r)/2
        K=1-d*b*(sigma+r);eta_w=-d/(1-2*d*b*r)
        return delta,2*b*sigma+K*eta_w*delta
    def mu(self,q):return self.coords(q)[1]
    def delta(self,q):return self.coords(q)[0]
    def trace(self,q):return np.trace(self.jac(self.regeq(q),q))
    def hopf_q(self):
        p=self.p;return brentq(self.trace,0.02*p,0.98*p,xtol=1e-15)
    def _hit(self,q,which):
        p,b=self.p,self.b
        s_=np.array([p,-b*p*p]);J=self.jac(s_,q);w,v=np.linalg.eig(J);w=w.real;v=v.real
        k=np.argmax(w) if which=='u' else np.argmin(w);vec=v[:,k]
        if vec[0]>0:vec=-vec
        e=self.eps*p;s0=s_+e*vec;sg=1 if which=='u' else -1
        ev=lambda t,s:s[1]+b*s[0]**2
        sol=solve_ivp(lambda t,s:sg*self.rhs(s,q),[0,400/np.sqrt(p)],s0,events=ev,rtol=self.rtol,atol=1e-15)
        return sol.y_events[0][0][0] if len(sol.t_events[0]) else np.nan
    def hom_q(self):
        p=self.p;gap=lambda q:self._hit(q,'u')-self._hit(q,'s')
        qs=np.linspace(0.02*p,0.98*p,60);gs=np.array([gap(q) for q in qs])
        ok=np.where(np.isfinite(gs[:-1])&np.isfinite(gs[1:])&(np.sign(gs[:-1])!=np.sign(gs[1:])))[0]
        return brentq(gap,qs[ok[0]],qs[ok[0]+1],xtol=1e-13)
    def ratio(self,q):return self.mu(q)/(self.B*self.delta(q))
    def cycle_periods(self,q,tend=60000.0,backward=True):
        """tau-period and DAE-time period int|g|dtau of the (unstable) cycle, reached by backward integration."""
        b,d,p=self.b,self.d,self.p;sg=-1.0 if backward else 1.0
        f=lambda t,s:[sg*(s[1]+b*s[0]**2),sg*((s[0]-p)*(s[0]+d*s[1]-q)),abs(s[0]-p)]
        x0=q-0.0005*p/0.05;s0=[x0,-b*x0*x0,0.0]
        ev=lambda t,s:s[1]+b*s[0]**2;ev.direction=1
        sol=solve_ivp(f,[0,tend],s0,events=ev,rtol=1e-12,atol=1e-14)
        te=sol.t_events[0];ye=sol.y_events[0]
        if len(te)<4 or sol.t[-1]<tend:return None
        T=te[-1]-te[-2];Td=ye[-1][2]-ye[-2][2]
        conv=abs((te[-1]-te[-2])-(te[-2]-te[-3]))/T
        return T,Td,ye[-1][0],conv
