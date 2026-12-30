"""ordinary periods with small moves plus a rare crash. ordinary: A=alpha,B=u ; crash (prob p): A=M,B=D. cash; no shorts; borrowing<=eps."""
import numpy as np
from math import lgamma
def opt2(u,D,al,M,p,n,eps):
    """concave max over a,b>=0,a+b<=1+eps of E log W; nested golden search on b for each a (vectorised grid refine)"""
    j=np.arange(n+1);P=np.exp([lgamma(n+1)-lgamma(i+1)-lgamma(n-i+1)+i*np.log(p)+(n-i)*np.log1p(-p) for i in j])
    A=np.exp((n-j)*np.log(al)+j*np.log(M))-1;B=np.exp((n-j)*np.log(u)+j*np.log(D))-1
    def val(a,b):
        W=1+np.multiply.outer(a,A)+np.multiply.outer(b,B)
        with np.errstate(all='ignore'):return np.where(W.min(-1)>0,np.log(np.maximum(W,1e-300))@P,-np.inf)
    la=(-28.,np.log(1+eps));lb=(0.,1+eps);best=(-np.inf,0,0)
    for it in range(26):
        x=np.exp(np.linspace(*la,41)) if it or True else 0;y=np.linspace(*lb,41)
        X,Y=np.meshgrid(x,y,indexing='ij');Y=np.minimum(Y,1+eps-X);v=np.where(Y>=0,val(X,np.maximum(Y,0)),-np.inf)
        i=np.unravel_index(np.argmax(v),v.shape)
        if v[i]>best[0]:best=(v[i],X[i],Y[i])
        wa=(la[1]-la[0])*.35;wb=(lb[1]-lb[0])*.35;ca=np.log(best[1]) if best[1]>0 else la[0]
        la=(max(-28,ca-wa),min(np.log(1+eps),ca+wa));lb=(max(0,best[2]-wb),min(1+eps,best[2]+wb))
    return best[0]/n,best[1],best[2]
