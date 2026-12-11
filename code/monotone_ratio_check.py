"""Melnikov ratio P(h)=oint X Y dX / oint Y dX on Y^2=2(h+X^3/3-X), h in (-2/3,2/3).
Checks: P(-2/3)=-1, P(2/3)=-5/7, P strictly increasing, and P'(h)>0 via exact
Picard-Fuchs relation. Writes results/monotone_ratio.txt"""
import mpmath as mp
mp.mp.dps=30
def roots(h):
    r=mp.polyroots([mp.mpf(1)/3,0,-1,h],maxsteps=500,extraprec=200)
    r=sorted([x.real for x in r if abs(x.imag)<1e-15]); return r  # X1<X2<X3
def I(h,k):
    r=roots(h); a,b=r[0],r[1]  # oval between two smaller roots
    f=lambda X: X**k*mp.sqrt(max(2*(h+X**3/3-X),0))
    return mp.quad(f,[a,(a+b)/2,b])
def P(h): return I(h,1)/I(h,0)
hs=[-mp.mpf(2)/3+ (mp.mpf(4)/3)*t for t in [mp.mpf(i)/200 for i in range(1,200)]]
v=[P(h) for h in hs]
inc=all(v[i+1]>v[i] for i in range(len(v)-1))
out=[f"P near centre (h=-2/3+1e-6): {P(-mp.mpf(2)/3+mp.mpf('1e-6'))!s} (target -1)",
     f"P near loop (h=2/3-1e-6): {P(mp.mpf(2)/3-mp.mpf('1e-6'))!s} (target {-5/7})",
     f"strictly increasing on 199 grid points: {inc}",
     f"min finite difference: {min((v[i+1]-v[i]) for i in range(len(v)-1))!s}"]
print("\n".join(out)); open("../results/monotone_ratio.txt","w").write("\n".join(out)+"\n")
# Riccati check: P' = N/(8-18h^2), N = 14P^2-6hP-10 (derived from Picard-Fuchs relations)
h0=mp.mpf('0.1'); d=mp.mpf('1e-8')
lhs=(P(h0+d)-P(h0-d))/(2*d); Pv=P(h0); rhs=(14*Pv**2-6*h0*Pv-10)/(8-18*h0**2)
Nmin=min(14*p*p-6*h*p-10 for h,p in zip(hs,v))
ex=[f"Riccati residual at h=0.1: {abs(lhs-rhs)!s}", f"min N on grid (must be >0): {Nmin!s}"]
print("\n".join(ex)); open("../results/monotone_ratio.txt","a").write("\n".join(ex)+"\n")

import sys
tgt=mp.mpf(5)/7*(1.05 if "--control" in sys.argv else 1)
tt=mp.mpf('1e-4'); slope=(P(-mp.mpf(2)/3+tt)+1)/tt
print(f'centre slope (P+1)/t at t=1e-4: {slope!s} (expected 1/8)')
ok=inc and abs(slope-mp.mpf(1)/8)<1e-3 and abs(P(-mp.mpf(2)/3+mp.mpf('1e-6'))+1)<1e-5 and abs(P(mp.mpf(2)/3-mp.mpf('1e-6'))+tgt)<1e-5 and Nmin>0 and abs(lhs-rhs)<1e-12
print('PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
