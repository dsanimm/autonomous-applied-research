# Independent check; all but the last two blocks (Var/n family, limit) were written before reading verify.py. Run: python -B referee_check.py
import os
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]="1"
import numpy as np, itertools, math
from math import comb, cos, pi
from fractions import Fraction as Fr
from scipy.optimize import brentq
from scipy.special import erfc
rng=np.random.default_rng(20270102)
def pmf_exact(x,A):
    """exact law of K over all circular orders; x Fractions, total integer"""
    N=len(x); n=int(sum(x)); out={}; c=0
    for p in itertools.permutations(range(1,N)):
        c+=1; s=Fr(0); st=[]
        for i in (0,)+p: st.append((i,s)); s+=x[i]
        br=sorted({Fr(0),Fr(1)}|{a%1 for _,a in st})
        for l,r in zip(br,br[1:]):
            m=(l+r)/2; k=0
            for i,a in st:
                if i in A and any(a<=m+q<a+x[i] for q in range(n)): k+=1
            out[k]=out.get(k,0)+(r-l)
    return {k:v/c for k,v in out.items()}
def var_formula(x,A,H=4000,deg=None):
    x=np.array([float(t) for t in x]); N=len(x); inA=np.zeros(N,bool); inA[list(A)]=1
    w,g=np.polynomial.legendre.leggauss(N//2+2 if deg is None else deg); w=(w+1)/2; g=g/2
    tot=0
    for h in range(1,H+1):
        z=np.exp(2j*pi*h*x)-1; f=1+np.outer(w,z)
        def d(m):
            F=f[:,m]; s=np.zeros(len(w),complex)
            for i in range(F.shape[1]): s+=z[m][i]*np.prod(np.delete(F,i,1),1)
            return s
        tot+=(g@(d(inA)*d(~inA))).real/(2*pi*pi*h*h)
    return tot
def sim(x,mA,T,cell=False):
    """first mA items misstated; returns array of K (distinct items)"""
    N=len(x); n=int(round(x.sum())); K=np.empty(T,int)
    for t in range(T):
        p=rng.permutation(N); e=np.cumsum(x[p])
        u=(rng.random(n) if cell else rng.random())+np.arange(n)
        K[t]=np.sum(np.unique(p[np.minimum(np.searchsorted(e,u,side='right'),N-1)])<mA)
    return K
def kuiper(n,T):
    u=np.sort(rng.random((T,n)),1); i=np.arange(1,n+1)/n
    return (i-u).max(1)+(u-i+1/n).max(1)
if __name__=="__main__":
    F=lambda *a:[Fr(t).limit_denominator(1000) for t in a]
    P=pmf_exact(F(.9,.9,.1,.1),{2,3}); print("two small missed",P[0],float(P[0]))
    x=F(.1,.1,.2,.2,.5,.9); P=pmf_exact(x,{4,5}); print("Correa pi_ij",float(P[2]),"product",.45)
    # Prop 3
    f=lambda L,n: sum((4*cos(pi*j/(L+2))**2)**n for j in range(1,L+2) if 2*j<L+2)/((L+1)*comb(2*n-1,n))
    for L,n in((1,3),(2,3),(3,3),(9,3),(3,4),(5,4)):
        x=[Fr(L,L+1)]*n+[Fr(1,L+1)]*n; print("Prop3",L,n,float(pmf_exact(x,set(range(n,2*n)))[0]),f(L,n))
    print("Prop3 L=9 n=31",f(9,31),math.exp(-3.1))
    # variance formula
    for x,A in((F(.9,.9,.1,.1),{2,3}),(F(.3,.7,.45,.55,.25,.75),{0,2,5}),(F(1,.5,.25,.25,.6,.4),{0,1,4}),(F(.9,.8,.7,.35,.25),{0,3})):
        P=pmf_exact(x,A); m=sum(k*v for k,v in P.items()); v=sum(k*k*v for k,v in P.items())-m*m
        print("Var",float(v),var_formula(x,A),"mean ok",m==sum(x[i] for i in A))
    print("ED const",math.sqrt(math.log(2)/2)+math.sqrt(pi/8)*erfc(math.sqrt(math.log(2))), .95/1.478, math.sqrt(19*42), 89/4+58/3)
    # Kuiper constants
    for al in(.05,.1):
        for n,T in((10,2000000),(30,600000),(60,300000),(100,200000)):
            tot=[kuiper(n,50000) for _ in range(T//50000)]; V=np.concatenate(tot)
            c=brentq(lambda c:np.maximum(1-c*V,0).mean()-al,.5,60)
            se=np.maximum(1-c*V,0).std()/math.sqrt(T)/V[V*c<1].mean()/np.mean(V*c<1)
            print("c_n",al,n,round(c,3),"se",round(se,4), "miss at 3.0:",np.maximum(1-3*V,0).mean())
    t=np.linspace(1e-4,6,200001); j=np.arange(1,400)
    Q=np.zeros_like(t)
    for jj in range(1,200): Q+=2*(4*jj*jj*t*t-1)*np.exp(-2*jj*jj*t*t)
    cdf=np.where(t<.25,0,1-Q)
    for al in(.05,.1):  # E(1-cV)+ = c * int_0^{1/c} cdf
        C=np.concatenate([[0],np.cumsum((cdf[1:]+cdf[:-1])/2*np.diff(t))])
        print("limit c",al,brentq(lambda c:c*np.interp(1/c,t,C)-al,.3,3))
    # random lemma stress: |I_h| <= 89S+58N_h and Var/n
    worst=0; wv=0
    for _ in range(3000):
        N=rng.integers(3,40); x=rng.random(N)**rng.choice([.2,1,4]); x=x/x.max()
        n=max(1,int(x.sum())); x=x*n/x.sum(); h=int(rng.integers(1,30)); A=rng.random(N)<rng.random()
        if A.all() or not A.any(): continue
        z=np.exp(2j*pi*h*x)-1; w,g=np.polynomial.legendre.leggauss(N//2+2); w=(w+1)/2; g=g/2; fz=1+np.outer(w,z)
        d=lambda m:sum(z[m][i]*np.prod(np.delete(fz[:,m],i,1),1) for i in range(m.sum()))
        I=abs(g@(d(A)*d(~A))); S=(np.sin(pi*h*x)**2).sum(); Nh=(x>1/(4*h)).sum(); worst=max(worst,I/(89*S+58*Nh))
    print("lemma worst ratio",worst)
    # Var/n in two-size families, sum over A = small items, by simulation
    for n in(20,60):
        for q in(1,2,3):
            for lam in(.1,.3,.5,.7):
                M=q*n; m=max(q*n*3,int(lam*n*q)+1); x=np.r_[np.full(m,lam*n/m),np.full(M,n*(1-lam)/M)]
                v=sim(x,m,4000).var()/n; wv=max(wv,v); print("Var/n",n,q,lam,round(v,3))
    print("max Var/n",wv)
    # table
    w=np.full(312,.01)
    def grants(M,cv):
        y=np.ones(M) if cv==0 else np.clip(1+cv*rng.standard_normal(M),.05,None)
        return np.r_[w,y*56.88/y.sum()]
    for M,cv in((60,0),(120,0),(120,.05),(120,.1),(120,.2)):
        v=[]
        for _ in range(1 if cv==0 else 5):
            x=grants(M,cv); v.append((sim(x,312,20000)==0).mean())
        print("table",M,cv,np.round(v,4),"cell",(sim(x,312,20000,True)==0).mean())
    # Var K/n in the lower-bound family, from the variance formula with n equal correct and m equal wrong items
    def fm(n,lam,m,H=800):
        w,g=np.polynomial.legendre.leggauss(1500); w=(w+1)/2; g=g/2; s=0
        for h in range(1,H+1):
            zs=np.exp(2j*pi*h*(n-lam)/n)-1; zr=np.exp(2j*pi*h*lam/m)-1
            s+=(g@(m*zr*n*zs*np.exp((m-1)*np.log(1+w*zr)+(n-1)*np.log(1+w*zs)))).real/(2*pi**2*h*h)
        return s/n
    for n,m in((100,4000),(400,16000),(400,160000),(1600,640000)): print("Var/n family",n,m,fm(n,.66*n**.5,m))
    # heuristic limit, lambda=c sqrt n: c*E(sum over wraps of bridge self-intersection local time) - c^2
    from scipy.integrate import quad
    from scipy.optimize import minimize_scalar
    def lim(c):
        f=lambda th:4*np.cos(th)**2*sum(np.exp(-k*k/(2*(c*np.sin(th)*np.cos(th))**2)) for k in range(-6,7))/math.sqrt(2*pi)
        return c*quad(f,1e-6,pi/2-1e-6,limit=300)[0]-c*c
    o=minimize_scalar(lambda c:-lim(c),bounds=(.2,2),method="bounded"); print("limit max at c=",o.x,-o.fun)
