import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import numpy as np, itertools
from scipy.optimize import linprog
def routing_cost(W,Q):
    """W: (n+1)x(n+1) metric, index 0 = depot. returns c over bitmasks of n players, tours of <=Q players."""
    n=len(W)-1; c=np.full(1<<n,np.inf); c[0]=0
    tour={}
    for k in range(1,Q+1):
        for T in itertools.combinations(range(1,n+1),k):
            best=min(W[0][p[0]]+sum(W[p[i]][p[i+1]] for i in range(k-1))+W[p[-1]][0] for p in itertools.permutations(T))
            tour[sum(1<<(t-1) for t in T)]=best
    by=[[] for _ in range(n)]
    for m,v in tour.items(): by[(m&-m).bit_length()-1].append((m,v))
    for S in range(1,1<<n):
        low=(S&-S).bit_length()-1
        c[S]=min(v+c[S^m] for m,v in by[low] if m&S==m)
    return c
def mps(A,c,tot,value,tol=1e-8):
    """lexicographic maximin of c-A y over y with tot.y=value. A rows=coalition count vectors."""
    n=A.shape[1]; Eq=[np.array(tot,float)]; be=[value]
    free=np.ones(len(A),bool)
    def drop():
        B=np.array(Eq); 
        U,s,Vt=np.linalg.svd(B); r=(s>1e-9).sum(); N=Vt[r:]
        return r,N
    r,N=drop()
    while True:
        free&=np.abs(A@N.T).max(axis=1)>1e-9 if len(N) else False
        if len(N)==0: break
        idx=np.where(free)[0]; F=A[idx]
        res=linprog(np.r_[np.zeros(n),-1],A_ub=np.c_[F,np.ones(len(F))],b_ub=c[idx],A_eq=np.c_[np.array(Eq),np.zeros(len(Eq))],b_eq=be,bounds=[(None,None)]*(n+1),method="highs")
        assert res.status==0,res.message
        e=res.x[-1]; lam=-res.ineqlin.marginals
        t=np.where(lam>1e-9)[0]; assert len(t)
        for j in t:
            B=np.array(Eq+[F[j]])
            if np.linalg.matrix_rank(B,tol=1e-9)>len(Eq): Eq.append(F[j]); be.append(c[idx[j]]-e)
        r,N=drop()
    return np.linalg.lstsq(np.array(Eq),np.array(be),rcond=None)[0]
def both(c,n):
    M=np.arange(1,(1<<n)-1); A=((M[:,None]>>np.arange(n))&1).astype(float); cc=c[M]
    one=np.ones(n); V=c[-1]
    r=linprog(-one,A_ub=np.r_[A,[one]],b_ub=np.r_[cc,V],bounds=[(None,None)]*n,method="highs"); Vh=-r.fun
    N=mps(A,cc,one,V)
    return N,(N if V-Vh<1e-9 else mps(A,cc,one,Vh)),V,Vh
def setcover(n,sets):
    c=np.full(1<<n,np.inf); c[0]=0
    for S in range(1,1<<n):
        low=S&-S; c[S]=min(v+c[S&~m] for m,v in sets if m&low)
    return c
def closure(W):
    W=W.copy()
    for k in range(len(W)): W=np.minimum(W,W[:,k:k+1]+W[k:k+1,:])
    return W
