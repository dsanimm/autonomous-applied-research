"""Rechecks the claim with a Cartesian integral that shares nothing with the polar formula used in the proof. ~30 s."""
import sys, time
import numpy as np
from scipy.special import ndtr, ive
from scipy.stats import norm
from scipy.optimize import brentq
t0=time.time(); ok=True
def chk(name,c,info=''):
    global ok; ok&=bool(c); print('PASS' if c else 'FAIL',name,info,flush=True)
gx,gw=np.polynomial.legendre.leggauss(600)
def V(l,T,a,b,th):
    """1 - integral over the disc, slicing along the minor coordinate y=l sin t."""
    th=np.atleast_1d(th)[:,None]; t=gx*np.pi/2; y=l*np.sin(t); h=l*np.cos(t); w=gw*np.pi/2*h
    c,d=T*np.cos(th),T*np.sin(th)
    return 1-(w*np.exp(-((y-d)/b)**2/2)/(b*np.sqrt(2*np.pi))*(ndtr((h-c)/a)-ndtr((-h-c)/a))).sum(1)
def polar(l,T,a,b,t0_,n=4096):
    ph=(np.arange(n)+.5)*2*np.pi/n; k=np.cos(ph)**2/a**2+np.sin(ph)**2/b**2; s=l*l-T*T
    R=np.sqrt(s)*np.exp(-np.arcsinh(T*np.cos(ph-t0_)/np.sqrt(s))); return (np.exp(-k*R*R/2)/k).mean()/(a*b)
rng=np.random.default_rng(7); th=np.linspace(0,np.pi/2,19)
e=max(abs(V(l,T,1,b,t)[0]-polar(l,T,1,b,t)) for l,T,b,t in [(1.2,1,.2,.3),(3,2,.6,1.),(2.5,.1,.9,1.5),(1,.4,.1,0)])
chk('polar formula = Cartesian integral',e<1e-9,e)
bad=0;n=0
for i in range(4000):
    b=rng.uniform(.08,.999);T=10**rng.uniform(-1.5,1.);l=np.sqrt(T*T+4+(rng.exponential(2) if i%2 else 0))
    v=V(l,T,1,b,th); n+=1; bad+=(np.diff(v)>1e-11).any()
chk('Theorem 1: risk falls from major to minor axis when l^2>=T^2+4a^2',bad==0,f'{n} random cases')
v=V(1.2,1,1,.2,[0,np.pi/2]); chk('counterexample l=1.2 T=1 b=0.2 (a=1): minor worse',v[1]>v[0]+.13,v)
bad=0
for i in range(2000):
    b=rng.uniform(.1,.98);l=10**rng.uniform(-.7,.7);T=l*rng.uniform(1,2.5); bad+=(np.diff(V(l,T,1,b,th))<-1e-11).any()
chk('Theorem 5: reversed when T>=l',bad==0,'2000 random cases')
bad=0;n=0
for i in range(20000):
    b=rng.uniform(.08,.999);T=10**rng.uniform(-1.5,1);l=T+rng.uniform(.5,4.5); v=V(l,T,1,b,[0,.4,.8,1.2,np.pi/2]) if i<8000 else None
    if v is None: break
    if v[0]<=2*norm.sf(2): n+=1; bad+=(l*l<T*T+4) or v.max()>v[0]+1e-11
chk('Theorem 3: major-axis risk <= 2Q(2) implies condition and worst direction',bad==0 and n>500,f'{n} cases')
e=0
for b in (.2,.5,.8,.95):
    r=(1-b*b)/(1+b*b); f=lambda L:ive(1,L*L*(1/b**2-1)/4)/ive(0,L*L*(1/b**2-1)/4)-r; L0=brentq(f,.3,3)
    g=lambda L:np.subtract(*V(L,.02,1,b,[0,np.pi/2]))
    e=max(e,abs(brentq(g,L0-.1,L0+.1)-L0)); chk(f'  L0({b})<=2a',L0<=2,round(L0,4))
chk('Theorem 4 threshold vs direct switch point at T=0.02a',e<2e-3,e)
for b in (.3,.6):
    s0=1+b+b*b;T=60.; d=[np.subtract(*[polar(np.sqrt(s+T*T),T,1,b,t,400000) for t in (0,np.pi/2)]) for s in (s0-.05,s0+.05)]
    chk(f'Theorem 6 sign change at a^2+ab+b^2, b={b}, T=60',d[0]<0<d[1],d)
D,K=np.meshgrid(np.linspace(1e-3,6,600),np.linspace(2,60,600))
chk('kernel inequality 8d<=kappa(e^2d-e^-2d), kappa>=2',(8*D<=2*K*np.sinh(2*D)).all())
print('ALL OK' if ok else 'FAILED',f'{time.time()-t0:.0f}s'); sys.exit(0 if ok else 1)
