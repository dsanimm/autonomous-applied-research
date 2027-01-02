"""Re-checks proof.md. (1) exact-arithmetic certificate for the coupling lemma; (2) finite part of the uniform constant;
(3) exact evaluation of outlier probabilities on many reversible chains against the theorem; (4) the two exact examples;
(5) transform inequality. Exits nonzero on failure."""
import os
for v in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import numpy as np
from fractions import Fraction as Fr
from math import comb, floor
from lp import solve
ok=True
def chk(name,c,info=''):
    global ok; ok&=bool(c); print('PASS' if c else 'FAIL',name,info,flush=True)
# 1. certificate: alpha piecewise linear on n+1 nodes, alpha(u)+alpha(v)<=Phi(u,v) at all grid vertices (enough: Phi separately concave)
lam=Fr(9,25); n=40
if os.path.exists('alpha.txt'): a=[Fr(s) for s in open('alpha.txt').read().split()]
else:
    a=[Fr(floor(x*10**6)-1,10**6) for x in solve(9/25,n)[1]]; open('alpha.txt','w').write('\n'.join(map(str,a)))
def Phi(u,v): return (1-lam)*(1-max(u,v))-max(u*v-lam*(u+v)/2,Fr(0))
g=[Fr(i,n) for i in range(n+1)]
chk('dual feasible (exact)',all(a[i]+a[j]<=Phi(g[i],g[j]) for i in range(n+1) for j in range(i,n+1)))
ka=2*sum((a[i]+a[i+1])/2 for i in range(n))/n
chk('kappa >= 97/1000',ka>=Fr(97,1000),float(ka))
ka=Fr(97,1000); th=1-ka/3
# 2. uniform constant 1.401 : finite range by exact arithmetic, tail by the inequality of proof.md section 4
def bound2(k,m):
    l=k//2; c=[Fr(1),Fr(2*m-1,k+1)]
    if l: c.append((m-Fr(2,3)-ka*(m//3))/l)
    return min(c)
worst=max((float(bound2(k,m)*(k+1)/m),k,m) for k in range(1,101) for m in range(1,k+2))
chk('p <= 1.401 sqrt(eps) for k<=100',all(bound2(k,m)*(k+1)<=Fr(1401,1000)**2*m for k in range(1,101) for m in range(1,k+2)),worst)
c=(2-2*ka)/3
chk('tail k>100',2*th+(4*th-2*c*2*th)/100<=Fr(1401,1000)**2,float(2*th+(4*th-4*c*th)/100))
# 3. exact probabilities on chains
from line import M
from search import J
rng=np.random.default_rng(0); wr=0; wt=0; bad=0; cnt=0
def test(p,k,m):
    global wr,wt,bad,cnt
    b=float(bound2(k,m)); cnt+=1; bad+=p*p>b+1e-12; wr=max(wr,p*p/b); wt=max(wt,p/(m/(k+1))**.5 if m<=k else 0)
for t in range(1500):
    N=int(rng.integers(2,7)); k=int(rng.integers(1,13)); m=int(rng.integers(1,k+1))
    W=np.exp(rng.normal(size=(N,N))*rng.choice([.5,2,6])); W=W+W.T
    if rng.random()<.3: W*=rng.random((N,N))<.5; W=W+W.T+1e-9
    x,w=np.polynomial.legendre.leggauss(k//2+1)
    test(J(W,k,m,(x+1)/2,w/2,False),k,m)
for k,m in [(2,1),(3,1),(3,2),(4,2),(4,3),(6,1),(6,3),(6,4),(8,3),(8,5)]:
    mm=M(3,2,k,m); p,_=mm.opt(rng.normal(size=mm.np)*2,200); test(p,k,m)
chk('no chain violates the bound (%d cases)'%cnt,bad==0,'largest p^2/bound %.4f, largest p/sqrt(eps), m<=k: %.4f'%(wr,wt))
# 4. examples
walk=lambda k,m: Fr(sum(comb(2*r,r)*comb(2*(k-r),k-r) for r in range(m)),4**k)
x,w=np.polynomial.legendre.leggauss(3); p=J(np.array([[0,1.],[1,0]]),4,3,(x+1)/2,w/2,False)
chk('two-block chain k=4,m=3 gives 2/3 > walk',abs(p-2/3)<1e-12 and Fr(2,3)>walk(4,3),(p,float(walk(4,3))))
mm=M(3,2,3,1); best=max(mm.opt(np.random.default_rng(s).normal(size=mm.np)*2,300)[0] for s in range(6))
chk('k=3,m=1: some chain beats walk 5/16',best>float(walk(3,1))+1e-3,best)
# 5. transform for random length: E u^R <= sqrt((1-z)/(1-zu))
bt=0
for t in range(30):
    N=int(rng.integers(2,5)); W=np.exp(rng.normal(size=(N,N))*3); W=W+W.T; z=rng.uniform(.1,.6); u=rng.uniform(0,1)
    tot=0; K=18
    for k in range(0,K+1):
        if k==0: e=1.
        else:
            x,w=np.polynomial.legendre.leggauss(k//2+1); cdf=[J(W,k,m,(x+1)/2,w/2,False) for m in range(1,k+2)]
            e=sum((cdf[r]-(cdf[r-1] if r else 0))*u**r for r in range(k+1))
        tot+=(1-z)*z**k*e
    bt=max(bt,tot/((1-z)/(1-z*u))**.5)
chk('transform inequality (truncated at 18, lower sum)',bt<=1+1e-9,bt)
walkT=sum(.5*.5**k*sum(float(walk(k,r+1)-walk(k,r))*.3**r for r in range(k+1)) for k in range(60))
chk('walk attains transform',abs(walkT-(.5/.85)**.5)<1e-12,walkT)
# 6. random length tail: two-block chain exceeds the walk (so the arcsine law is not extremal for tails)
def bip(n,m):
    e=n//2; o=n-e; return .5*min(1,m/(e+1))+.5*min(1,max(0,m-o)/(e+1))
d=sum(.5*.5**n*(bip(n,2)-float(walk(n,min(2,n+1)))) for n in range(60))
chk('random length z=1/2, P(R<=1): two-block minus walk > 0.01',d>.01,d)
# 7. the counting step itself, by simulation of a-c-S-c'-b : l p^2 <= E N <= bound
def sim(W,l,m,T,rng):
    N=len(W); s=W.sum(1); C=np.cumsum(W/s[:,None],1); L=3*l+2
    X=np.zeros((T,L),int); X[:,0]=rng.choice(N,T,p=s/s.sum())
    for t in range(1,L): X[:,t]=np.minimum((C[X[:,t-1]]<rng.random(T)[:,None]).sum(1),N-1)
    Y=X+rng.random((T,L)); n=0
    for i in range(l):
        v=l+1+i; lo=Y<Y[:,[v]]
        n=n+((lo[:,:l].sum(1)+lo[:,l+1:v].sum(1)<=m-1)&(lo[:,v+1:2*l+1].sum(1)+lo[:,2*l+2:].sum(1)<=m-1))
    k=2*l; p=((Y[:,1:k+1]<Y[:,[0]]).sum(1)<=m-1).mean()
    return p,n.mean(),n.std()/T**.5
for t in range(40):
    N=int(rng.integers(2,9)); W=np.exp(rng.normal(size=(N,N))*rng.choice([.5,2,5])); W=W+W.T
    if t%3==0: i=np.arange(N); W=np.exp(-3.*abs(i[:,None]-i))
    if t%5==0: W=np.array([[1e-6,1.],[1,1e-6]])
    l=int(rng.integers(1,13)); m=int(rng.integers(1,2*l+1)); p,n,se=sim(W,l,m,20000,rng)
    if not(l*p*p<=n+5*se+.02*l and n<=m-2/3-.097*(m//3)+5*se+1e-9): chk('counting step',False,(l,m,p,n,se)); break
else: chk('counting step l p^2 <= E N <= m-2/3-kappa floor(m/3) on 40 chains',True)
raise SystemExit(0 if ok else 1)
