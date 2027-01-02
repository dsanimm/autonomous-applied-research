# tree: depot -w/2- p -(1-w)/2- each of k leaf sites (L players each); plus m separate sites with D players, distance h/2
from core import *
from functools import lru_cache
import math
def leafcost(counts,p,Q,w):
    """min cost of serving leaf counts and p (0/1): w per trip, (1-w) per site visit"""
    counts=tuple(sorted(counts,reverse=True))
    @lru_cache(None)
    def f(cs,p):
        if sum(cs)==0: return w if p else 0.
        i=next(j for j,x in enumerate(cs) if x); best=9e9
        # a trip that visits site i; enumerate loads
        def rec(j,left,load,vis):
            nonlocal best
            if j==len(cs):
                nc=tuple(sorted((a-b for a,b in zip(cs,load)),reverse=True))
                for q in ((0,1) if p and left else (0,)):
                    best=min(best,w+vis*(1-w)+f(nc,p-q))
                return
            for l in range(1 if j==i else 0,min(left,cs[j])+1): rec(j+1,left-l,load+[l],vis+(l>0))
        rec(0,Q,[],0); return best
    return f(counts,p)
def family(Q,k,L,w,m,D,h=1.,p_on=True):
    cl={}
    for cs in itertools.combinations_with_replacement(range(L+1),k):
        for p in (0,1):
            key=(sum(cs),p); cl[key]=min(cl.get(key,9e9),leafcost(cs,p,Q,w))
    cd={}
    for ds in itertools.combinations_with_replacement(range(D+1),m):
        cd[sum(ds)]=min(cd.get(sum(ds),9e9),h*sum(math.ceil(d/Q) for d in ds))
    A=[];c=[]
    for (a,p),x in cl.items():
        for d,y in cd.items(): A.append((a,p,d)); c.append(x+y)
    A=np.array(A,float); c=np.array(c); tot=np.array([k*L,1,m*D],float)
    full=(A==tot).all(1); V=c[full][0]; keep=~full&(A.sum(1)>0)
    if m==0: A=A[:,:2]; tot=tot[:2]
    r=linprog(-tot,A_ub=np.r_[A[keep],[tot]],b_ub=np.r_[c[keep],V],bounds=[(None,None)]*len(tot),method="highs"); Vh=-r.fun
    N=mps(A[keep],c[keep],tot,V); H=mps(A[keep],c[keep],tot,Vh) if V-Vh>1e-9 else N
    return N,H,V,Vh
if __name__=="__main__":
    for Q,w in ((2,.5),(2,.2),(3,1/3),(3,.1)):
      for k in (2,3,5) if Q==2 else (2,3,5):
        for m,D in ((0,0),(2,2*Q+1),(4,4*Q+1),(6,4*Q+1)):
            N,H,V,Vh=family(Q,k,Q+1,w,m,max(D,1) if m else 0)
            print(f"Q{Q} w{w:.2f} k{k} m{m} D{D} n={k*(Q+1)+1+m*D} N",N.round(4),"H",H.round(4),"ratio %.4f"%(H[1]/N[1]),flush=True)
