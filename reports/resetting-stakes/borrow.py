"""no short sales, borrowing <= eps (a,b>=0, a+b<=1+eps): maximise relative reversal g3/g2-1. """
import numpy as np,time,sys
from signed import law,opt
def line(P,X,w0,d,T):
    """max over t in[0,T] of E log(1+(w0+t d)X)"""
    B=1+X@w0;D=X@d
    neg=D<0;hi=T
    if neg.any(): hi=min(T,(B[neg]/-D[neg]).min()*(1-1e-13))
    lo=0.
    if hi<=0 or B.min()<=0 and (B+1e-9*D).min()<=0: return -np.inf,w0
    g=lambda t:(P*D/(B+t*D)).sum()
    if g(hi)>=0:t=hi
    elif g(1e-15*hi)<=0:t=0.
    else:
        for _ in range(55):
            t=(lo+hi)/2
            if g(t)>0:lo=t
            else:hi=t
    W=B+t*D
    return ((P*np.log(W)).sum() if W.min()>0 else -np.inf),w0+t*d
def copt(A,p,n,eps):
    o=opt(A,p,n)
    if o is not None and o[2] and o[1].min()>=0 and o[1].sum()<=1+eps:return o[0],o[1]
    P,R=law(A,p,n);X=R-1;L=1+eps;e=np.eye(2)
    c=[line(P,X,np.zeros(2),e[0],L),line(P,X,np.zeros(2),e[1],L)]
    # edge a+b=L: start from a feasible midpoint, search both ways
    for s in np.linspace(0,1,9):
        m=L*np.array([s,1-s])
        if (1+X@m).min()>0:
            c+=[line(P,X,m,e[0]-e[1],L*(1-s)),line(P,X,m,e[1]-e[0],L*s)];break
    return max(c,key=lambda z:z[0])
