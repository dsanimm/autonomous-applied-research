"""Exact numerical checks of claim.md / proof.md (no simulation, fixed seeds). Exit 1 on failure."""
import os
for v in ("OMP","OPENBLAS","MKL","NUMEXPR"): os.environ[v+"_NUM_THREADS"]="2"
import sys, math, numpy as np
from fractions import Fraction as F
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import poisson
ok=True
def chk(name,c,info=""):
    global ok; ok&=bool(c); print("PASS" if c else "FAIL",name,info)

# ---- 1. random online policies on a finite chain, solved exactly.
# n jobs ordered by age. Rate mu[n][p] removes position p. At an arrival, position p of the
# n+1 jobs (newcomer = last) is ejected w.p. q[n][p]; q[n][n+1] = nobody.
def policy(rng,Nm,fcfs=False):
    mu=[None]*(Nm+1); q=[None]*(Nm+1)
    for n in range(Nm+1):
        if n:
            m=rng.exponential(size=n)*(rng.random(n)<.5); m[rng.integers(n)]+=.05
            if fcfs: m=np.r_[m.sum(),np.zeros(n-1)]
            mu[n]=m
        w=rng.exponential(size=n+2)*(rng.random(n+2)<.4)
        if fcfs: w[1:n+1]=0
        w[n+1]+=1.0
        if n==Nm:
            w[n+1]=0
            if w.sum()==0 or fcfs: w[:]=0; w[0]=1
        q[n]=w/w.sum()
    return mu,q
def solve(lam,mu,q,Nm):
    Q=np.zeros((Nm+1,Nm+1))
    for n in range(Nm+1):
        if n: Q[n,n-1]+=mu[n].sum()
        if n<Nm: Q[n,n+1]+=lam[n]*q[n][n+1]
        Q[n,n]-=Q[n].sum()
    pi=np.linalg.lstsq(np.vstack([Q.T,np.ones(Nm+1)]),np.r_[np.zeros(Nm+1),1],rcond=None)[0]
    st=[(o,y) for o in range(Nm) for y in range(Nm-o)]; ix={s:i for i,s in enumerate(st)}; S=len(st)
    G0=np.zeros((S,S)); G1=np.zeros((S,S)); e0=np.zeros(S); e1=np.zeros(S)
    for (o,y),i in ix.items():
        n=o+y+1; G0[i,i]-=mu[n].sum()+lam[n]
        for p in range(n):
            r=mu[n][p]
            if r==0: continue
            if p==o: e0[i]+=r
            else: G0[i,ix[(o-1,y) if p<o else (o,y-1)]]+=r
        for p in range(n+2):
            r=lam[n]*q[n][p]
            if r==0: continue
            if p==o: e1[i]+=r
            else: G1[i,ix[(o-1,y+1) if p<o else ((o,y) if p<=n else (o,y+1))]]+=r
    lbar=float(pi@lam); start=np.zeros(S); gone=0.
    for n in range(Nm+1):
        w=pi[n]*lam[n]/lbar
        for p in range(n+2):
            if q[n][p]==0: continue
            if p==n: gone+=w*q[n][p]
            else: start[ix[(n-1 if p<n else n,0)]]+=w*q[n][p]
    # law of A at exit, layer by layer (does not use the martingale identity)
    inv=np.linalg.inv(-G0); pa=[gone]; v=start
    while True:
        occ=v@inv; k=len(pa)-1
        pa[k]+=occ@e0; pa.append(occ@e1); v=occ@G1
        if v.sum()<1e-15: break
    R=np.linalg.inv(-(G0+G1)); m1=start@R@np.ones(S); m2=2*start@R@R@np.ones(S)
    return pi,lbar,np.array(pa),m1,m2
def sl(p,k): j=np.arange(len(p)); return float(np.maximum(j-k,0)@p)
rng=np.random.default_rng(55); worst=0; mean_err=0; sdgap=9; fc=0; strict=0; naive=0; T=400
for t in range(T):
    Nm=int(rng.integers(1,8)); fcfs=t%8==0
    mu,q=policy(rng,Nm,fcfs); l=rng.uniform(.2,4); lam=np.full(Nm+1,l)
    pi,lb,pa,m1,m2=solve(lam,mu,q,Nm); L=float(np.arange(Nm+1)@pi)
    d=[sl(pi,k)-sl(pa,k) for k in range(Nm+2)]
    mean_err=max(mean_err,abs(d[0]),abs(L-l*m1)); worst=max(worst,max(d))
    if fcfs: fc=max(fc,max(map(abs,d)))
    else: strict+=min(d)<-1e-6
    sdN=math.sqrt(max(0,pi@np.arange(Nm+1)**2-L*L)); sdW=math.sqrt(max(0,m2-m1*m1))
    sdgap=min(sdgap,l*sdW+math.sqrt(L)-sdN)
    naive+=(pi@(np.arange(Nm+1)*(np.arange(Nm+1)-1.)))>l*l*m2*(1+1e-9)
chk("mean equality + Little",mean_err<1e-9,mean_err)
chk("stop-loss order E(N-k)+ <= E(A-k)+, all k",worst<1e-9,f"worst excess {worst:.1e}; {T} policies, strict in {strict}")
chk("equality for age-ordered departures",fc<1e-9,fc)
chk("sd(N) <= lam sd(W)+sqrt(L)",sdgap>-1e-9,f"min slack {sdgap:.4f}")
print("     policies among these with E N(N-1) > lam^2 E W^2:",naive)

# ---- 2. feedback arrivals, intensity in [c,C]*mean
bad=0; bad2=0
for t in range(300):
    Nm=int(rng.integers(1,8)); mu,q=policy(rng,Nm); lam=rng.uniform(.5,2,Nm+1)*rng.uniform(.3,3)
    pi,lb,pa,m1,m2=solve(lam,mu,q,Nm); c=lam.min()/lb; C=lam.max()/lb; L=float(np.arange(Nm+1)@pi)
    bad=max(bad,max(sl(pi,k)-sl(pa,k)/c for k in range(Nm+2)))
    bad2=max(bad2,math.sqrt(pi@np.arange(Nm+1)**2.)-(C*lb*math.sqrt(m2)+math.sqrt(C*L))/math.sqrt(c))
chk("modulated-arrival versions",bad<1e-9 and bad2<1e-9,(bad,bad2))

# ---- 3. M/M/1 preemptive LCFS in rational arithmetic: N geometric, A = arrivals in a busy period
for rho in (F(1,10),F(1,2),F(9,10)):
    p=[]; cat=1
    for k in range(60): p.append(F(cat)*rho**k/(1+rho)**(2*k+1)); cat=cat*2*(2*k+1)//(k+2)
    m=rho/(1-rho); good=True
    for n in range(60):
        A=m-n+sum((n-k)*p[k] for k in range(n)); N=rho**(n+1)/(1-rho)
        good&= (A==N) if n<=1 and A==N else A>=N
    chk(f"LCFS-PR rho={rho} stop-loss order for k<60 (rational)",good)

# ---- 4. decay rate
def a_of(g): return brentq(lambda a:a*math.log(a)-a+1-g,1,10+10*g)
for g in (.01,.1,1.,10.):
    a=a_of(g); r=minimize_scalar(lambda u:-math.log1p(math.exp(u)*g)/(1+math.exp(u)),bounds=(-15,15),method="bounded",options={"xatol":1e-10})
    chk(f"decay g={g}",abs(-r.fun-g/a)<1e-8 and g/a<math.log1p(g),f"universal {g/a:.5f}  age-ordered {math.log1p(g):.5f}")

# ---- 5. shuttle: first job at 0; leave at theta if A(theta)<=m, else at 2 theta (lam=1, theta=m)
first=None
for m in (1,2,5,10,20,50,100,1000,10000):
    n=np.arange(0,int(m+40*math.sqrt(m)+60)); P=poisson.pmf(n,m); hi=n>m
    pc=P[hi].sum(); Cyc=1+m+m*pc
    nn=n[hi]; pp=P[hi]
    # integrals over (0,theta] and (theta,2theta], computed directly from the two definitions
    I1=m**3/3+m**2                                          # int E[A^2+A]
    I2=float((pp*(m*(nn**2+nn)+2*nn*m**2/2+m**3/3+m**2)).sum())
    lhs=(I1+I2)/Cyc
    s1=float((P[~hi]*(m**2+n[~hi]*m**2/3)).sum())            # sum (tau-t_i)^2, tau=theta
    s2=float((pp*(4*m**2+nn*7*m**2/3+m*m**2/3)).sum())       # tau=2 theta
    rhs=(s1+s2)/Cyc                                          # lam^2 E W^2 (jobs per cycle = lam*Cyc)
    L=(m+m**2/2+float((pp*(m+nn*m+m**2/2)).sum()))/Cyc
    print(f"     shuttle m={m}: L={L:.4g}  E N(N-1)-lam^2 E W^2={lhs-rhs:.5g}  /L^1.5={(lhs-rhs)/L**1.5:.4f}")
    if m>=1000: chk("shuttle excess ~ L^1.5",(lhs-rhs)/L**1.5>.1)
sys.exit(0 if ok else 1)
