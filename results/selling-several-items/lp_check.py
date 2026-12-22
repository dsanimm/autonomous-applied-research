"""Independent check by linear programming on discretised types (no use of the theorems).
A: 3-item LP: does the optimum equal c3 + (2-item LP optimum)?   B: 2-item LP with a priced IR constraint: estimate of lambda*."""
import numpy as np, scipy.sparse as sp, itertools, time, sys
from scipy.optimize import linprog
def solve(pts,p,lam=None):
    N,m=pts.shape
    # vars: q (N*m), w (N) [free if lam], s (N) = negative part
    I,J=np.where(~np.eye(N,dtype=bool)); K=len(I); r=np.arange(K)
    rows=[r,r];cols=[N*m+I,N*m+J];vals=[np.ones(K),-np.ones(K)]     # w_i + q_i.(x_j-x_i) - w_j <=0
    for a in range(m): rows.append(r);cols.append(I*m+a);vals.append(pts[J,a]-pts[I,a])
    nv=N*m+N+(N if lam is not None else 0)
    A=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(K,nv))
    c=np.zeros(nv); c[:N*m]=-(p[:,None]*pts).ravel(); c[N*m:N*m+N]=p
    b=np.zeros(K); bounds=[(0,1)]*(N*m)
    if lam is None: bounds+=[(0,None)]*N
    else:
        c[N*m+N:]=lam*p; bounds+=[(None,None)]*N+[(0,None)]*N
        A=sp.vstack([A,sp.hstack([sp.csr_matrix((N,N*m)),-sp.eye(N),-sp.eye(N)])]).tocsr(); b=np.zeros(K+N)
    s=linprog(c,A_ub=A,b_ub=b,bounds=bounds,method='highs')
    assert s.status==0,s.message
    return -s.fun,s.x[:N*m].reshape(N,m)
def grid(cs,dens,n):
    t=(np.arange(n)+.5)/n
    pts=np.array(list(itertools.product(*[c+t for c in cs])))
    w=np.array(list(itertools.product(*[d(t)/d(t).sum() for d in dens]))).prod(1)
    return pts,w
U=lambda t:np.ones_like(t); L=lambda t:.5+t; S=lambda t:.4+1.8*t*t
if __name__=='__main__':
    n=5
    for name,cs,d in [('unif c=(0,0)',(0,0),(U,U,U)),('unif c=(.2,.1)',(.2,.1),(U,U,U)),('lin/quad c=(0,0)',(0,0),(L,S,L)),('lin/quad c=(.3,.2)',(.3,.2),(L,S,S)),('unif c=(2.5,0)',(2.5,0),(U,U,U))]:
        P2,w2=grid(cs,d[:2],n); R2,_=solve(P2,w2)
        for c3 in (1,2,3,5,8,15,40,150):
            t0=time.time();P,w=grid(cs+(c3,),d,n); R,q=solve(P,w)
            # lowest grid point of item 3 is c3+.5/n
            print(name,'c3',c3,'gap over reduction %.6f'%(R-R2-c3-.5/n),'min q3 %.3f'%q[:,2].min(),'%.0fs'%(time.time()-t0),flush=True)
    for cs in [(0,0),(.1,.1),(.3,0),(.5,0),(.4,.4),(1,0),(1.5,0),(1,1),(2.2,0)]:
        out=[]
        for n in (8,12):
            P,w=grid(cs,(U,U),n); R,_=solve(P,w)
            lo,hi=1.,2000.
            if solve(P,w,hi)[0]>R+1e-8: out.append('>2000'); continue
            while hi/lo>1.03:
                mid=(lo*hi)**.5
                if solve(P,w,mid)[0]>R+1e-8: lo=mid
                else: hi=mid
            out.append('%.2f'%hi)
        C=sum(cs); print('lambda* est',cs,'n=8,12:',out,'bound',3/(1-C)**3 if C<1 else 'none',flush=True)
