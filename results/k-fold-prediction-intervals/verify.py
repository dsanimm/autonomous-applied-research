"""Exact integer check of the finite certificates for K=3 and K=5 (conditions (a),(b) of proof.md, Section 5),
and exact rational test of the closed-form certificate of Section 4 (which is proved by hand there).  Exits nonzero on failure."""
import json,sys,os,random
from fractions import Fraction as Q
import numpy as np
fn=sys.argv[1] if len(sys.argv)>1 else os.path.join(os.path.dirname(os.path.abspath(__file__)),'cv_certificates.json')
C=json.load(open(fn));ok=True
for Ks,c in C.items():
    K=int(Ks);d,N,M=c['cells_per_unit'],c['N'],c['M'];f=np.array(c['f'],dtype=np.int64);w=np.array(c['w'],dtype=np.int64);n=len(f);J=K*d
    a_ok=bool((M*f*f<=N*N*w).all())                       # (a) w_j >= F_j^2
    # (b): K*M*(sigma^2 - sum f^2) + c0*N^2*K*M <= c0*N^2*sum w  for all K-tuples with index sum <= J
    c0=K*(K-1);F=np.r_[f,0];W=np.r_[w,0]                   # last symbol: p >= n/d, F=w=0
    s=-(K*M)*F*F-c0*N*N*W; lo,hi=int(F.min()),int(F.max());NEG=-(1<<60)
    best=np.full((J+1,1),0,dtype=np.int64);off=0          # best[s,sig-off]: max of sum s_j with index sum <= s
    for t in range(K):
        nb=np.full((J+1,best.shape[1]+hi-lo),NEG,dtype=np.int64)
        for j in range(min(n,J)+1):
            a=int(F[j])-lo;cand=np.where(best[:J+1-j]>NEG//2,best[:J+1-j]+s[j],NEG)
            v=nb[j:,a:a+best.shape[1]];np.maximum(v,cand,out=v)
        best=nb;off+=lo
    sig=np.arange(best.shape[1],dtype=np.int64)+off
    m=best[J];g=m>NEG//2;slack=int((m[g]+K*M*sig[g]**2+c0*N*N*K*M).max())
    val=Q(int(w.sum()),M*d)
    print('K=%d (a) %s  (b) max excess %.2e (must be <=0)  integral of w = %s = %.6f'%(K,a_ok,slack/(c0*N*N*K*M),val,val));ok&=a_ok and slack<=0
    if K==3:                                              # second, independent check of (b): direct enumeration, no DP
        Fo=F.tolist();worst=-(1<<62);js=np.arange(n+1)
        for i in range(n+1):
            for j in range(i,min(n,J-i)+1):
                k=js[:min(n,J-i-j)+1]
                e=2*K*M*(Fo[i]*Fo[j]+(Fo[i]+Fo[j])*F[k])+c0*N*N*K*M-c0*N*N*(W[i]+W[j]+W[k])
                worst=max(worst,int(e.max()))
        print('K=3 (b) by enumeration: max excess %.2e, equals DP value: %s'%(worst/(c0*N*N*K*M),worst==slack));ok&=worst==slack
def closed(K,ps):                                         # (3.1) for the closed form, exact rationals
    kap=Q(1,3*K);l=Q(1,K-1)
    f=[1-p if p<=2 else -max(1-(p-2)/l,Q(0)) for p in ps];g=[max(2-p,Q(0)) for p in ps]
    w=[a+max(kap*b*b-a,Q(0))-kap/K*b*b for a,b in zip(g,f)]
    return (sum(ps)<=K)+kap/K**2*(sum(f)**2-sum(b*b for b in f))-sum(w)/K, min(w)
rnd=random.Random(5);bad=0;cnt=0
for K in (2,3,4,5,10):
    l=Q(1,K-1);pts=[Q(0),Q(1),Q(2),2+l/2,2+l,Q(3),Q(K),2-Q(1,3*K)]
    for r in range(4000):
        ps=[rnd.choice(pts) if rnd.random()<.5 else Q(rnd.randrange(0,400),100) for _ in range(K)]
        if r%2 and sum(ps)>0: t=Q(K)/sum(ps);ps=[p*t for p in ps]      # exactly on the boundary sum = K
        v,mw=closed(K,ps);cnt+=1;bad+=(v>0 or mw<0)
print('closed form: %d exact rational test points, %d violations'%(cnt,bad));ok&=bad==0
for K in (2,3,5,10,20):                                   # closed form: integral of w <= 2-1/(18K^2), exact upper bound used in the proof
    kap=Q(1,3*K);ell=Q(1,K-1)
    ok&= 2+kap**2/2+kap*ell/3-kap/K*(Q(2,3)+ell/3)==2-Q(1,18*K*K)
print('ALL CHECKS PASS' if ok else 'FAIL');sys.exit(0 if ok else 1)
