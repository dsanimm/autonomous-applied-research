"""cash + 2 risky assets, any signed weights with W>0 on every path. Search for g_{n+1}>g_n, n=2,3 (n=1 for sanity)."""
import numpy as np,time,sys,math,itertools
_c={}
def law(A,p,n):
    k=len(p)
    if (k,n) not in _c:
        C=np.array([c for c in itertools.product(range(n+1),repeat=k) if sum(c)==n]);_c[k,n]=(C,np.array([math.factorial(n)/math.prod(math.factorial(i) for i in c) for c in C]))
    C,mu=_c[k,n]; return mu*np.exp(C@np.log(p)),np.exp(C@np.log(A))
def opt(A,p,n):
    """damped Newton for max E log(1+w.(R-1)); returns G,w,converged"""
    P,R=law(A,p,n);X=R-1;sc=np.abs(X).max(0);X=X/sc;w=np.zeros(X.shape[1]);W=np.ones(len(P))
    for it in range(200):
        Y=X/W[:,None];g=P@Y;H=(Y*P[:,None]).T@Y
        try:d=np.linalg.solve(H,g)
        except Exception:return None
        l2=g@d
        if l2<1e-22:return (P*np.log(W)).sum(),w/sc,True
        t=1/(1+np.sqrt((Y@d)@(Y@d)*P.min())) if l2>.05 else 1.
        t=1.;Xd=X@d;f0=(P*np.log(W)).sum()
        while True:
            Wn=W+t*Xd
            if Wn.min()>0 and (P*np.log(Wn)).sum()>=f0+.1*t*l2-1e-15:break
            t*=.5
            if t<1e-12:return (P*np.log(W)).sum(),w/sc,l2<1e-13
        w=w+t*d;W=1+X@w
        if np.abs(w).max()>1e7:return None
    return None
