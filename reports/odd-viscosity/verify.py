"""Numerical checks for the stability analysis, including auxiliary identities."""
import os,sys
for k in ('OMP','OPENBLAS','MKL'): os.environ[k+'_NUM_THREADS']='1'
sys.dont_write_bytecode=True
from tc import *
ok=True
def chk(name,c,info=''):
    global ok; ok&=bool(c); print('PASS' if c else 'FAIL',name,info,flush=True)
P2=np.pi**2; rng=np.random.default_rng(7); p=TC(None,18)
# 0 apparatus: classical values
from scipy.optimize import brentq
T=brentq(lambda T:p.eig(3.117,0,T**.5,-T**.5)[0].real,1600,1800); chk('plane limit T_c',abs(T-1707.76)<.05,T)
q=TC(.5,20); O,A=q.om(0.,.5); R=brentq(lambda R:q.eig(3.162,0,2*R*O,2*R*A)[0].real,60,75); chk('eta=.5, mu=0 Re_c',abs(R-68.19)<.05,R)
# 1 theorem: r1<=mu_1 -> every eigenvalue right of -(mu_1+mu*)/2 is real, mu*=max(r2,0)
worst=0;grow=0;n=0
for _ in range(1200):
    a=10**rng.uniform(-1,1); m1=P2+a*a; b=rng.choice([-1,1])*10**rng.uniform(-1,2.5)
    r1=m1-10**rng.uniform(-3,1.5); r2=r1+10**rng.uniform(0,3)
    r=[r1,r2] if rng.random()<.5 else [r2,r1]
    e=p.eig(a,b,-b*r[0],-b*r[1]); s=e[e.real>-(m1+max(r2,0))/2*(1-1e-6)+1e-6]
    n+=1; grow+=e[0].real>1e-6; worst=max(worst,(abs(s.imag)/(1+abs(s))).max() if len(s) else 0)
chk('constant coefficients: no complex eigenvalue in the proved half-plane',worst<1e-5,'%d cases, %d unstable, max rel. imag %.1e'%(n,grow,worst))
# 2 oscillatory growing mode outside the proved range
al,r1,r2,b=.3,1.31*P2,9.5*P2,96.; a=np.sqrt(al*P2)
def cx(N):
    e=TC(None,N).eig(a,-b,b*r1,b*r2); c=e[e.imag>1e-3]; return e[0],c[0]
l1,c1=cx(28); l2,c2=cx(40)
def f(s):  # independent route: sine-series dispersion relation, n odd
    k=np.arange(1,40001,2.); m=k*k*P2+a*a; w=m+s
    return (k*k*w/(m*w*w+a*a*b*b*(m-r1)*(m-r2))).sum()+1/(2*P2*P2*40001)
s=c2
for _ in range(20): s-=f(s)*1e-4/(f(s+1e-4)-f(s))
chk('oscillatory growing mode outside range',c2.real>0 and abs(c1-c2)<.1 and abs(s-c2)<.1 and l2.imag==0 and l2.real>c2.real,
    'beta=-%.3g a=%.4f mode %s, series %s, faster real mode %.1f'%(b,a,np.round(c2,4),np.round(s,4),l2.real))
# 3 stability window: along G=lam, F=al*lam, beta=nub*lam unstable for some lam iff  max(-1/nub,-al/nub)>pi^2 and al!=1
def unstable(nub,al,As=(.02,.05,.1,.2,.4,.7,1.2,2,3,5,8)):
    # a stationary neutral state at some positive lam (exact in lam for given a), then growth just beyond it
    for a in As:
        A0=p.mats(a,0,0,0); A1=p.mats(a,nub,1.,al)-A0; m=np.linalg.eigvals(-np.linalg.solve(A0,A1))
        r=m.real[(abs(m.imag)<1e-8*abs(m).max())&(m.real>1e-7)]
        if len(r):
            l=1/r.max()
            if p.eig(a,nub*l*1.01,l*1.01,al*l*1.01)[0].real>0: return True
    return False
bad=0;n=0
for al in (-3.,-1.,-.3,-.05,0.,.2,.6,.9,1.3,3.):
    lo=-max(1,al)/P2; hi=max(-al,0)/P2
    for x in (lo*1.2,lo*1.03,lo*.9,lo*.5): bad+=unstable(x,al)!=(lo<x<hi); n+=1
    if al<0:
        for x in (hi*.5,hi*.9,hi*1.03,hi*1.2): bad+=unstable(x,al)!=(lo<x<hi); n+=1
bad+=unstable(-.05,1.)!=False; n+=1
chk('stability window',bad==0,'%d cases, %d mismatches'%(n,bad))
# 4 wide gap: a few onsets, stationary
import scan_eta as se
S=se.setup(.5,26,np.array([1.5,2.3,3.2,4.2,5.5,7.5])); q_,A0,Ab,Af,G0,G1=S; r=[]
for nub,mu in ((.01,-.4),(-.01,-.4),(.002,.2),(-.01,.3),(-.01,0),(.03,-.8)):
    A1=nub*Ab+(mu-.25)/.75*Af+(1-mu)*G0+mu*G1; l=se.stat(A0,A1).min()
    m=[np.linalg.eigvals(A0+x*l*A1).real.max() for x in (.3,.6,.9,.99,1.01)]; r.append(np.isfinite(l) and max(m[:4])<0<m[4]); print('   nubar',nub,'mu',mu,'2 Omega1 d^2/nu at onset %.2f'%l,np.round(m,3))
chk('wide gap sample: stationary onset',all(r))
# 5 ratio bound, any gap: no axisymmetric growth for |beta|<=R; growth just above it; m>0 solver against collocation
from tc3d import T3,ratio,top; from colloc import spec
rng=np.random.default_rng(5); w=-9e9; we=-9e9; lm=np.geomspace(30,1e5,8)
for _ in range(120):
    eta=rng.uniform(.1,.97); mu=eta**2+(1-eta**2)*rng.uniform(.005,.98) if rng.random()<.8 else rng.uniform(1.02,4); k=10**rng.uniform(-1,2)
    A0,Ab,Al=T3(eta,24).mats(0,k,mu); R=ratio(eta,mu); cl=2*np.sqrt((mu-eta**2)*(1-eta**2))/abs(1-mu); we=max(we,abs(R/cl-1))
    w=max(w,top(A0+rng.choice([-1,1,rng.uniform(-1,1)])*R*Ab+lm[:,None,None]*Al).max())
chk('ratio bound: no axisymmetric growth at |beta|<=R',w<0 and we<1e-10,'960 cases, largest growth rate %.2f'%w)
r=[]
for eta,f,k,l in ((.5,1.05,305,3.6e5),(.9,1.02,177,1.06e5),(.9,1.5,6.1,190.),(.5,2.,6.1,375.)):
    A0,Ab,Al=T3(eta,60).mats(0,k,eta**1.5); r.append(top(A0-f*ratio(eta,eta**1.5)*Ab+l*Al))
chk('growth just above the bound, negative odd viscosity',min(r)>0,np.round(r,2))
d=0
for eta,mu,m,k,b,l in ((.5,.3536,1,3,-3,400),(.7,.5857,3,1.5,-2,500),(.9,.8538,4,4,-4,300)):
    A0,Ab,Al=T3(eta,28).mats(m,k,mu); a=np.linalg.eigvals(A0+b*Ab+l*Al); d=max(d,abs(spec(eta,mu,m,k,b,l)-a[a.real.argmax()]).min())
chk('m>0 solver against collocation',d<1e-6,'max diff %.1e'%d)
w=-9e9
for _ in range(60):
    eta=rng.uniform(.3,.95); mu=eta**2+(1-eta**2)*rng.uniform(.01,.98); m=int(rng.integers(1,7)); A0,Ab,Al=T3(eta,30).mats(m,10**rng.uniform(-1,1.5),mu)
    w=max(w,top(A0+rng.uniform(-1,1)*ratio(eta,mu)*Ab+np.geomspace(50,3000,5)[:,None,None]*Al).max())
chk('m=1-6 sample below the bound: no growth',w<0,'300 cases, largest growth rate %.2f'%w)
print('ALL PASS' if ok else 'FAILED'); sys.exit(0 if ok else 1)
