"""Tests the sentences added to the corrected claim a; shares no code with verify.py except the number 97/1000 (certificate: verify.py)."""
import os
for v in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
from fractions import Fraction as F
from math import comb,sqrt,pi,asin
import numpy as np
ok=True
def chk(n,c,i=''):
    global ok; ok&=bool(c); print('PASS' if c else 'FAIL',n,i)
K=F(97,1000)
new=lambda k,m:(m-F(2,3)-K*(m//3))/(k//2); old=lambda k,m:F(2*m-1,k+1)      # bounds on p^2; old = (5) of the 2017 paper, count 2l+1=2m-1
chk('strict extreme: new bound is 1/(3 floor(k/2))',all(new(k,1)==F(1,3*(k//2)) for k in range(2,500)))
g=lambda k:old(k,1)/new(k,1)
chk('equal to (5) at k=2,5, worse at k=3, better at k=4 and k=6..5000',g(2)==g(5)==1 and g(3)<1 and g(4)>1 and all(g(k)>1 for k in range(6,5001)))
chk('gain over (5) tends to sqrt(3/2)=1.2247, over sqrt(2 eps) to sqrt 3',abs(sqrt(g(10**7))-sqrt(1.5))<1e-6 and abs(sqrt(2*g(10**7))-sqrt(3))<1e-6,(sqrt(g(100)),sqrt(g(101))))
b=lambda k,m:min([F(1),old(k,m)]+([new(k,m)] if k>1 else []))
r=max((b(k,m)*(k+1)/m,k,m) for k in range(1,301) for m in range(1,k+2)); chk('all eps: constant <=1.401, k<=300',r[0]<=F(1401,1000)**2,(sqrt(r[0]),)+r[1:])
r=max((b(k,m)*(k+1)/m,k,m) for k in range(1,301) for m in range(1,k+2) if 100*m<=31*(k+1)); chk('eps<=0.31: constant <=1.392, k<=300',r[0]<=F(1392,1000)**2,(sqrt(r[0]),)+r[1:])
# the walk with symmetric continuous steps: P(at most m-1 later values below the start)=sum_{r<m} u_r u_{k-r}, u_r=C(2r,r)/4^r
k=6000; u=np.ones(k+1)
for i in range(1,k+1): u[i]=u[i-1]*(2*i-1)/(2*i)
c=np.cumsum(u*u[::-1])
for e in(.01,.05,.1,.31): 
    m=int(e*(k+1)); chk('walk eps=%.2f'%e,abs(c[m-1]-2/pi*asin(sqrt(e)))<.003 and 2/pi*asin(sqrt(e))>=2/pi*sqrt(e),(c[m-1]/sqrt(e),2/pi))
rng=np.random.default_rng(1);x=np.cumsum(rng.uniform(-1,1,(100000,40)),1);p=((x<0).sum(1)<=3).mean();q=sum(comb(2*r,r)*comb(2*(40-r),40-r) for r in range(4))/4**40
chk('walk formula by simulation (k=40,m=4)',abs(p-q)<.006,(p,q))
raise SystemExit(not ok)
