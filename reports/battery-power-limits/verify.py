"""Re-checks claim (about a minute): python -B verify.py. Exits 1 on failure."""
import sys,os,numpy as np
from fractions import Fraction as F
from probe import lp
from table2_probe import mip
ok=True
def chk(n,c,info=''):
    global ok; ok&=bool(c); print(('PASS ' if c else 'FAIL ')+n,info,flush=True)
# 1 pointwise lemma in exact rationals: l(q/rho) <= lam*L(q), l,L computed by brute minimisation over vertices
bad=0;cnt=0
for ei in range(1,21):
  for ri in list(range(1,20))+[20,25,40,100,400]:
    e=F(ei,20);r=F(ri,20);k=1/e-1;rho=1+min(e/r,r/e);lam=(F(1) if r<=e else r)/(1+r);H=r/(1+r)
    for j in range(0,41):
        q=-1+(1+r)*F(j,40)
        L=max(-q-k*r,-q/e-k)                       # separate limits (Pc=1,Pd=r)
        Q=q/rho; b=H*(1+Q) if Q<=0 else H*(1-Q/r)    # largest shared burn
        l=(-Q if Q<=0 else -Q/e)-k*b
        cnt+=1; bad+= not (l<=lam*L and 0<lam<1)
chk('lemma exact',bad==0,cnt)
# 2 theorem 1 on random instances, all start/end conditions; and smallest n
rng=np.random.default_rng(11);w=0
for _ in range(1500):
    n=int(rng.integers(1,20));e=rng.uniform(.03,1);Pd=10**rng.uniform(-1.3,1.3);S=10**rng.uniform(-2,1.5);x0=float(rng.choice([0,S,S*rng.random()]));cyc=rng.random()<.4
    p=rng.normal(rng.uniform(-1.5,.5),1,n);a=lp(p,1.,1.,Pd,e,S,x0,'sep',cyc)[0];b=lp(p,1.,1.,Pd,e,S,x0,'shared',cyc)[0]
    w=max(w,a-(1+min(e/Pd,Pd/e))*b)
chk('theorem 1 random',w<1e-6,'max violation %.1e'%w)
# 3 tightness, cyclic, any horizon; finite-horizon formula, empty start free end
m=0
for n in (1,3,24):
    for e,Pd in ((.85,1.),(.6,.3),(.9,4.)):
        a=lp(-np.ones(n),1.,1.,Pd,e,2.,0.,'sep',True)[0];b=lp(-np.ones(n),1.,1.,Pd,e,2.,0.,'shared',True)[0];m=max(m,abs(a/b-1-min(e/Pd,Pd/e)))
chk('attained by constant negative price, end=start',m<1e-7,m)
m=0
for S in (1.,2.,4.):
    for n in (4,24,72):
        e=.85;t=n/S;a=lp(-np.ones(n),1.,1.,1.,e,S)[0];b=lp(-np.ones(n),1.,1.,1.,e,S,0.,'shared')[0];f=(1+e)*((1-e)*t+e)/((1-e)*t+2*e);m=max(m,abs(a/b-f))
chk('finite-horizon formula',m<1e-7,m)
# 4 theorem 2: explicit within-step schedule keeps SoC feasible and earns the shared value
bad=0;err=0
for _ in range(200):
    n=int(rng.integers(1,15));e=rng.uniform(.2,.99);Pd=10**rng.uniform(-.7,.7);S=10**rng.uniform(-1,1);x0=S*rng.random();p=rng.normal(-1,1,n)
    v,z=lp(p,1.,1.,Pd,e,S,x0,'shared');c,d=np.maximum(z[:n],0),np.maximum(z[n:],0);N=int(np.ceil(2*max(1,Pd/e)/S));x=x0;g=0
    for i in range(n):
        for _ in range(N):
            up,dn=c[i]/N,d[i]/e/N
            for mv in ((up,-dn) if x<=S/2 else (-dn,up)):
                x+=mv;bad+=x<-1e-6 or x>S+1e-6
            g+=p[i]*(d[i]-c[i])/N
            bad+=c[i]+d[i]/Pd>1+1e-6
    err=max(err,abs(g-v))
chk('theorem 2 constructive',bad==0 and err<1e-6,err)
# 5 theorem 3 against exact one-mode-per-step optimum
w=-9
for _ in range(120):
    n=int(rng.integers(4,20));e=rng.uniform(.4,.98);Pd=10**rng.uniform(-.4,.4);D=1+Pd/e;S=D*rng.uniform(3.1,6);p=-rng.exponential(1,n)
    w=max(w,(1-3*D/S)*lp(p,1.,1.,Pd,e,S,0.,'shared')[0]-mip(p,1.,1.,Pd,e,S,0.,5)*(1+2e-3))
chk('theorem 3 random',w<1e-6,w)
sys.exit(0 if ok else 1)
