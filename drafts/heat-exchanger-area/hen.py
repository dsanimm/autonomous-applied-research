"""Bath area target (exact) and two-sided LP bounds on the true minimum counter-current area.
The LP bounds are ordinary floating-point results with small cut-offs, not rigorous certificates."""
import os
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
# stream = (T_in, T_out, CP, h); hot T_in>T_out, cold T_in<T_out. Units degC, kW/K, kW/m2K
def comp(S):
    K=sorted({x for s in S for x in s[:2]}); H=[0.]
    for lo,hi in zip(K,K[1:]): H.append(H[-1]+(hi-lo)*sum(s[2] for s in S if min(s[:2])<=lo+1e-9 and max(s[:2])>=hi-1e-9))
    return np.array(K),np.array(H)          # cumulative from the cold end
def lmtd(a,b):
    a,b=np.broadcast_arrays(np.asarray(a,float),np.asarray(b,float)); m=(a+b)/2
    with np.errstate(all="ignore"): v=(a-b)/np.log(a/b)
    return np.where(abs(a-b)<1e-6*m,m,v)
def bath(hot,cold):
    """returns Bath area, integral of dH/D, min vertical difference, lower bound C of Theorem 1 on the true area"""
    Kh,Hh=comp(hot);Kc,Hc=comp(cold); assert abs(Hh[-1]-Hc[-1])<1e-6*Hh[-1],(Hh[-1],Hc[-1])
    Hc=Hc*Hh[-1]/Hc[-1]; E=np.unique(np.round(np.r_[Hh,Hc],7)); A=U=cert=0;Dm=9e9
    Tm=Kh[-1];tm=Kc[0]; am=min(1/s[3] for s in hot);bm=min(1/s[3] for s in cold)
    def ends(K,H,l,u):       # temperatures of the composite at both ends of an interval lying in one segment
        k=int(np.searchsorted(H,(l+u)/2))-1; f=lambda x:K[k]+(x-H[k])/(H[k+1]-H[k])*(K[k+1]-K[k])
        return f(l),f(u)
    for l,u in zip(E,E[1:]):
        if u-l<1e-6: continue
        T0,T1=ends(Kh,Hh,l,u);t0,t1=ends(Kc,Hc,l,u)
        L=float(lmtd(T0-t0,T1-t1));Dm=min(Dm,T0-t0,T1-t1);U+=(u-l)/L
        for S,x0,x1 in((hot,T0,T1),(cold,t0,t1)):
            act=[s for s in S if min(s[:2])<=(x0+x1)/2<=max(s[:2])];cp=sum(s[2] for s in act)
            A+=(u-l)/L*sum(s[2]/s[3] for s in act)/cp
    far=0
    for s in hot: far+=(1/s[3]-am)*abs(s[0]-s[1])*s[2]/float(lmtd(s[0]-tm,s[1]-tm))
    for s in cold: far+=(1/s[3]-bm)*abs(s[0]-s[1])*s[2]/float(lmtd(Tm-s[0],Tm-s[1]))
    return A,U,Dm,(am+bm)*U+far
def split(S,Kx,width):
    o=[]
    for s in S:
        lo,hi=min(s[:2]),max(s[:2]);n=max(1,int(np.ceil((hi-lo)/width)))
        g=np.linspace(lo,hi,n+1)
        o+=[(g[i],g[i+1],s[2]*(g[i+1]-g[i]),1/s[3]) for i in range(n)]
    return np.array(o)
def transport(c,q,p):
    m,n=c.shape;ok=np.isfinite(c);i,j=np.nonzero(ok);k=np.arange(len(i))
    A=coo_matrix((np.ones(2*len(i)),(np.r_[i,m+j],np.r_[k,k])),shape=(m+n,len(i))).tocsr()
    p=p*q.sum()/p.sum(); s=q.sum();cs=np.median(c[ok]);r=linprog(c[ok]/cs,A_eq=A,b_eq=np.r_[q,p]/s,method="highs")
    if r.status!=0: return np.nan,np.nan
    y=r.eqlin.marginals;u,v=y[:m],y[m:]; v=np.min(np.where(ok,c/cs-u[:,None],np.inf),axis=0) # repaired to be dual feasible, up to rounding
    return r.fun*s*cs,(u@q+v@p)*cs
def true_area(hot,cold,width=5.):
    """(lower bound from the LP dual, area of an explicit feasible counter-current match set)"""
    h=split(hot,None,width);c=split(cold,None,width);R=h[:,3][:,None]+c[:,3][None]
    far=h[:,1][:,None]-c[:,0][None]; lowc=np.where(far>1e-6,R/np.maximum(far,1e-6),np.inf)
    d1=h[:,1][:,None]-c[:,1][None];d2=h[:,0][:,None]-c[:,0][None];ok=(d1>.05)&(d2>.05)
    up=np.where(ok,R/lmtd(np.where(ok,d1,1.),np.where(ok,d2,1.)),np.inf)
    return transport(lowc,h[:,2],c[:,2])[1],transport(up,h[:,2],c[:,2])[0]
def F3(r,L):return (r*(L+1)+4)/(L+2*r+3)
def F4(r,L):return ((r+1)*L+1)/(2*L+r)
def G(r,L):return (r+1)*L/(2*L+r-1) if L<=r else r*(L+1)/(L+2*r-1)
def show(name,hot,cold,w):
    A,U,D,cert=bath(hot,cold);lo,up=true_area(hot,cold,w);hs=[s[3] for s in hot+cold];r=max(hs)/min(hs);L=(max(s[0] for s in hot)-min(s[0] for s in cold))/D
    print(f"{name}: Bath {A:.1f}; true minimum in [{lo:.1f}, {up:.1f}]; ratio in [{A/up:.3f}, {A/lo:.3f}]; r={r:.3g} minD={D:.2f} lambda={L:.2f} G={G(r,L):.3f}; formula lower bound {cert:.1f} -> ratio <= {A/cert:.3f}",flush=True)
    return A,lo,up,cert,r,L
# three hot, three cold, narrow-range (condensing / boiling) streams, 1000 kW each
def demo(T=400.,t=20.,D=10.,r=10.,e=.25,s=.25,Q=1000.):
    U=(T-t+D)/2; TA=t+U;tC=TA-D; CP=Q/s;h=1.;l=h/r
    hot=[(T,T-s,CP,h),(TA+e+s,TA+e,CP,l),(TA-e,TA-e-s,CP,h)]
    cold=[(tC+e,tC+e+s,CP,h),(tC-e-s,tC-e,CP,l),(t,t+s,CP,h)]
    return hot,cold
ahmad_hot=[(159,77,22.85,.1),(267,80,2.04,.04),(343,90,5.38,.5)];ahmad_cold=[(26,127,9.33,.01),(118,265,19.61,.5)]
def with_utils(hot,cold,dT,ST,CW):
    """ST=(Tin,Tout,h), CW likewise; problem table gives utilities"""
    ev=sorted({x-dT/2 for s in hot for x in s[:2]}|{x+dT/2 for s in cold for x in s[:2]},reverse=True);H=0;m=0
    for a,b in zip(ev,ev[1:]):
        x=(a+b)/2;H+=(a-b)*(sum(s[2] for s in hot if s[1]<x+dT/2<s[0])-sum(s[2] for s in cold if s[0]<x-dT/2<s[1]));m=min(m,H)
    Qh=-m;Qc=H-m;h=list(hot);c=list(cold)
    if Qh>1e-6:h.append((ST[0],ST[1],Qh/(ST[0]-ST[1]),ST[2]))
    if Qc>1e-6:c.append((CW[0],CW[1],Qc/(CW[1]-CW[0]),CW[2]))
    return h,c,Qh,Qc
if __name__=="__main__":
    show("demo r=10",*demo(),1)
    show("demo r=3",*demo(r=3.),1)
    show("demo r=2",*demo(r=2.),1)
    for dT in(10,30):
        h,c,Qh,Qc=with_utils(ahmad_hot,ahmad_cold,dT,(300,299,.05),(20,60,.2));print("utilities",Qh,Qc)
        show(f"Ahmad five-stream dTmin={dT}",h,c,3.)
