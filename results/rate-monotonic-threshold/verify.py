"""Independent checks of the claim (about a minute). Exits nonzero on failure."""
import os
for v in('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[v]='1'
import numpy as np, sys
from fractions import Fraction as Fr
from math import ceil
rng=np.random.default_rng(7); fails=[]
def check(name,ok,info=''):
    print(('PASS ' if ok else 'FAIL ')+name,info,flush=True)
    if not ok: fails.append(name)
# exact rational f(v)=max_i min_{t in range} sum_{j<=i} v_j T_j ceil(t/T_j)/t ; integer T
def f_exact(T,v,half):
    best=Fr(0)
    for i in range(len(T)):
        c={k*Tj for Tj in T[:i+1] for k in range(1,T[i]//Tj+1)}|{T[i]}
        if half: c={t for t in c if 2*t>T[i]}
        best=max(best,min(sum(v[j]*T[j]*(-(-t//T[j])) for j in range(i+1))/Fr(t) for t in c))
    return best
def rta(T,C):
    for i in range(len(T)):
        R=sum(C[:i+1])
        while True:
            if R>T[i]: return False
            N=C[i]+sum(ceil(R/T[j])*C[j] for j in range(i))
            if N==R: break
            R=N
    return True
# 1. half-range lemma and formula against exact response-time analysis, rational arithmetic, n=1..7
ok1=ok2=True;m=0
for r in range(400):
    n=1+r%7; T=sorted(int(x) for x in rng.integers(1,40,n)); w=[int(x) for x in rng.integers(1,50,n)]; v=[Fr(x,sum(w)) for x in w]
    F=f_exact(T,v,True); ok1&=F==f_exact(T,v,False); ok1&=1<=F<2
    for s,exp in((Fr(1),True),(Fr(1001,1000),False)):
        ok2&=rta(T,[s/F*v[j]*T[j] for j in range(n)])==exp; m+=1
check('min over (0,T_i] equals min over (T_i/2,T_i]; 1<=f<2',ok1)
check('schedulable at u=1/f, not at 1.001/f (exact response-time analysis)',ok2,f'{m} cases')
# 2. variance bound Var f<=1/n, and pathwise chain |g(E)-g(1)| <= max|P|+H*V4
from sim import f_vals
def V4(P):  # sup over disjoint intervals of (sum |dP|^4)^(1/4), O(n^2) dynamic program
    b=np.zeros(len(P))
    for k in range(1,len(P)): b[k]=max(b[k-1],(b[:k]+(P[k]-P[:k])**4).max())
    return b[-1]**.25
H=(1+3.6009377504588624)**.75
vmax=0;ch=0;bmax=0
fams={'geo':lambda n:2.0**(np.arange(n)/n),'logu':lambda n:np.sort(30**rng.random(n)),'unif':lambda n:np.sort(1+50*rng.random(n)),
 'two':lambda n:np.r_[np.ones(n//2),1.5*np.ones(n-n//2)],'last':lambda n:np.r_[np.ones(n-1),1.5],'clus':lambda n:np.sort(1.7**rng.integers(0,6,n))}
for nm,fam in fams.items():
    for n in (1,2,3,8,40,150):
        T=fam(n); E=rng.exponential(size=(n,1500)); S=E.sum(0); f=f_vals(T,E/S); f0=f_vals(T,np.full((n,1),1/n))[0]
        vmax=max(vmax,n*f.var()); bmax=max(bmax,n**.5*abs(f-f0).mean())
        for r in range(12):
            P=np.r_[0,np.cumsum(E[:,r]-1)]; ch=max(ch,abs(f[r]*S[r]-n*f0)/(abs(P).max()+H*V4(P)))
check('n*Var(f) <= 1',vmax<=1,f'largest {vmax:.3f}')
check('|g(E)-g(1)| <= max|P|+H*V4(P) pathwise',ch<=1,f'largest ratio {ch:.3f}')
check('sqrt(n)*E|f-1/u*| <= 96',bmax<=96,f'largest {bmax:.3f}')
# 3. fourth moment and dyadic constant
from math import log2
k=[3*m*m+6*m for m in(1,2,5)]; S=[rng.gamma(m,size=4_000_000)-m for m in(1,2,5)]
check('E S_m^4 = 3m^2+6m',all(abs((s**4).mean()/a-1)<.03 for s,a in zip(S,k)))
worst=0
for n in range(1,20001):
    L=ceil(log2(n)) if n>1 else 0; N=2**L
    worst=max(worst,(4*n**.5+H*2**.75*N**.25*sum((3*2**l+6)**.25 for l in range(L+1)))/n**.5)
check('explicit constant <= 96 for n<=20000 (all n: see proof)',worst<=96,f'{worst:.2f}')
# 4. order 1/sqrt(n) is attained: periods 1 and 3/2
n=400; A=rng.beta(n/2,n/2,size=20000); lam=1/np.minimum(1+(1-A)/2,1+A/3)
E=rng.exponential(size=(n,300));V=E/E.sum(0);a=V[:n//2].sum(0)
check('two-period closed form',np.allclose(f_vals(fams['two'](n),V),np.minimum(1+(1-a)/2,1+a/3)))
check('two-period sqrt(n)*sd -> 6/49',abs(lam.std()*n**.5-6/49)<.006,f'{lam.std()*n**.5:.4f} vs {6/49:.4f}')
sys.exit(1 if fails else 0)
