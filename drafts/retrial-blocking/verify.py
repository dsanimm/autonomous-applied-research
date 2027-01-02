"""Re-checks the classification. mpmath + numpy. Exit 1 on any failure.
mu = nondecreasing service rates mu_1..mu_C; x = tails P(occupancy>=k)."""
import sys, math, random
import numpy as np
from mpmath import mp, mpf, log, exp
mp.dps=50
fail=[]
def chk(ok,msg):
    if not ok: fail.append(msg); print('FAIL',msg)
def erl(mu,a):
    C=len(mu); w=[mpf(1)]
    for k in range(C): w.append(w[-1]*a/mu[k])
    s=sum(w); y=[mpf(0)]*(C+2)
    for k in range(C,-1,-1): y[k]=y[k+1]+w[k]/s
    return y
def back(mu,d,xC,lam):
    C=len(mu); X=[mpf(0)]*(C+2); X[C]=xC
    for k in range(C,0,-1): X[k-1]=(X[k]**d+mu[k-1]*(X[k]-X[k+1])/lam)**(1/mpf(d))
    return X
def logB_ll(mu,d,lam):
    lo=mpf(-1)
    while back(mu,d,exp(lo),lam)[0]>1: lo*=2
    hi=mpf(0)
    for _ in range(150):
        mid=(lo+hi)/2
        if back(mu,d,exp(mid),lam)[0]>1: hi=mid
        else: lo=mid
    return d*lo
def logB_re(mu,D,lam):
    lo,hi=mpf(0),lam*D
    for _ in range(150):
        a=(lo+hi)/2; p=erl(mu,a)[len(mu)]
        if a*(1-p)>lam*(1-p**D): hi=a
        else: lo=a
    return D*log(erl(mu,lo)[len(mu)])
def rates(C):
    return {'loss':[mpf(k) for k in range(1,C+1)],'single':[mpf(1)]*C,
            'two':[mpf(min(k,2)) for k in range(1,C+1)]}
# 1e-12 is needed: for (C,d,D)=(4,3,29) the reversal starts only near load 3.5e-7 (load/C 1e-7)
loads=[mpf(10)**j for j in (-12,-6,-4,-2,-1,mpf(-1)/2,mpf(-1)/4,0,mpf(1)/4,mpf(1)/2,1,2,3)]
n=0; mingap=mpf(10)
for C in (2,3,4):
  for d in (2,3):
    e=sum(d**j for j in range(1,C+1)); Dstar=-(-e//C)
    for name,mu in rates(C).items():
      if C==2 and name=='two': continue
      LL=[logB_ll(mu,d,l*mu[-1]) for l in loads]
      for D in sorted({d-1,d,d+1,Dstar-1,Dstar,Dstar+1}):
        if D<1: continue
        R=[logB_re(mu,D,l*mu[-1]) for l in loads]; n+=len(loads)
        if D>=Dstar:
            chk(all(r<l for r,l in zip(R,LL)),f'dominance {C,d,D,name}')
            mingap=min(mingap,min(l/r for r,l in zip(R,LL) ) and min(r/l-1 for r,l in zip(R,LL)))
        elif D<=d: chk(all(r>l for r,l in zip(R,LL)),f'reverse dominance {C,d,D,name}')
        else: chk(R[0]>LL[0] and R[-1]<LL[-1],f'crossing {C,d,D,name}')
print('classification comparisons',n,'smallest relative log gap under dominance',mp.nstr(mingap,3))
# every inequality used in the induction, random rates and real d
random.seed(1); worst=mpf(1)
for _ in range(400):
    C=random.randint(2,9); d=mpf(random.uniform(1.05,6)); mu=[]; s=mpf(0)
    for k in range(C):
        s+=mpf(random.choice([0,1,random.random()*3])) if k else mpf(1); mu.append(s)
    a=mu[-1]*mpf(10)**random.uniform(-3,3); y=erl(mu,a); p=y[C]
    al=[None]+[sum(d**j for j in range(k))/k for k in range(1,C+1)]; A=d*al[C]
    m=a*(1-p); lam=m/(1-p**A); X=back(mu,d,p**al[C],lam)
    for k in range(C,0,-1):
        chk(X[k]<=y[k]**al[k]*(1+mpf(10)**-40),f'tail bound {k}')
        if k>1:
            chk(y[k]**(k-1)<=y[k-1]**k*(1+mpf(10)**-40),'tail geometric mean')
    worst=min(worst,(1-X[0])); chk(X[0]<1,'x0<1')
print('induction: 400 random cases, smallest 1-x0',mp.nstr(worst,3))
# finite N, exact stationary law (GTH elimination, no subtractions), loss rates mu_k=k, distinct servers sampled
def finite(C,N,lam,policy,n):
    comb=math.comb
    states=[]
    def rec(pre,left,lev):
        if lev==C: states.append(tuple(pre+[left])); return
        for i in range(left+1): rec(pre+[i],left-i,lev+1)
    rec([],N,0); ix={s:i for i,s in enumerate(states)}; M=len(states); Q=np.zeros((M,M)); B=np.zeros(M)
    for s in states:
        i=ix[s]; B[i]=comb(s[C],n)/comb(N,n)
        for k in range(C+1):
            if s[k]==0: continue
            if k<C:
                if policy=='LL': # least loaded of n has level k
                    up=sum(s[k:]); pr=(comb(up,n)-comb(up-s[k],n))/comb(N,n)
                else: pr=(1-B[i])*s[k]/(N-s[C])
                if pr>0:
                    t=list(s); t[k]-=1; t[k+1]+=1; Q[i,ix[tuple(t)]]+=N*lam*pr
            if k>0:
                t=list(s); t[k]-=1; t[k-1]+=1; Q[i,ix[tuple(t)]]+=k*s[k]
    for j in range(M-1,0,-1):
        r=Q[j,:j].sum(); Q[:j,j]/=r; Q[:j,:j]+=np.outer(Q[:j,j],Q[j,:j])
    pi=np.zeros(M); pi[0]=1
    for j in range(1,M): pi[j]=pi[:j]@Q[:j,j]
    return float(pi@B/pi.sum())
print('finite N, C=2 d=3 D=4 (mean field: LL better below load/C=0.3708)')
for rho in (0.01,0.05,0.2,0.3,0.5):
    row=[finite(2,N,2*rho,'RE',4)/finite(2,N,2*rho,'LL',3) for N in (4,10,20,35)]
    mf=exp(logB_re([1,2],4,mpf(2*rho))-logB_ll([1,2],3,mpf(2*rho)))
    print('load/C',rho,'retrial/LL blocking N=4,10,20,35:',['%.3g'%r for r in row],'mean field',mp.nstr(mf,3))
a=[finite(2,5,l,'RE',4) for l in (1e-3,1e-4)]; b=[finite(2,5,l,'LL',3) for l in (1e-3,1e-4)]
print('finite-N light-load exponents (N=5): retrial',math.log10(a[0]/a[1]),'LL',math.log10(b[0]/b[1]))
chk(abs(math.log10(a[0]/a[1])-8)<.05 and abs(math.log10(b[0]/b[1])-6)<.05,'finite N exponents')
print('finite N, C=2 d=2 D=3, ratio retrial/LL, N=3,10,30:')
for rho in (0.01,0.1,0.5,1,2):
    row=[finite(2,N,2*rho,'RE',3)/finite(2,N,2*rho,'LL',2) for N in (3,10,30)]
    print(rho,['%.4g'%r for r in row]); chk(max(row)<1,'finite N (2,2,3)')
print('FAILED' if fail else 'ALL PASS'); sys.exit(bool(fail))
