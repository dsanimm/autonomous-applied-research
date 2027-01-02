import os
for v in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import numpy as np, sys, time
from scipy.optimize import minimize
from math import comb
# block model: labels are continuous inside each block, so ties never happen.
def walk(k,m):  # P(at most m-1 of S1..Sk below S0), symmetric continuous walk
    return sum(comb(2*r,r)*comb(2*(k-r),k-r) for r in range(m))/4**k
def J(W,k,m,Q,wq,grad=True):
    n=len(W); s=W.sum(1); tot=s.sum()
    b=np.arange(n)
    # axes: q, b(start), state y, r ; stay prob st[q,b,y], shift 1-st
    st=(b[None,:]>b[:,None]).astype(float)[None].repeat(len(Q),0)
    st[:,b,b]=1-Q[:,None]
    st=st[...,None]
    def D(v):  # v[...,r] = prob of finishing with <=m-1 when count so far r
        nx=np.zeros_like(v); nx[...,:-1]=v[...,1:]
        return st*v+(1-st)*nx
    def Dt(f):
        nx=np.zeros_like(f); nx[...,1:]=f[...,:-1]*1
        t=(1-st)*f; nx=np.zeros_like(f); nx[...,1:]=t[...,:-1]
        return st*f+nx
    V=[np.ones((len(Q),n,n,m))]
    for i in range(k):
        # V_{i+1}(y)= sum_z P(y,z) D V_i(z)
        d=D(V[-1]); V.append(np.einsum('yz,qbzr->qbyr',W/s[:,None],d,optimize=True))
    # J = sum_b pi_b V_k[b at y=b, r=0]
    val=np.einsum('q,qb,b->',wq,V[k][:,b,b,0],s)/tot
    if not grad: return val
    F=np.zeros((len(Q),n,n,m)); F[:,b,b,0]=wq[:,None]*s[None,:]/tot
    G=np.zeros((n,n)); gs=np.zeros(n)
    P=W/s[:,None]; GP=np.zeros((n,n))
    for i in range(k,0,-1):
        d=D(V[i-1]); GP+=np.einsum('qbyr,qbzr->yz',F,d,optimize=True)
        F=Dt(np.einsum('yz,qbyr->qbzr',P,F,optimize=True))
    Ghat=GP/s[:,None]; row=(GP*P).sum(1)/s
    vk=np.einsum('q,qb->b',wq,V[k][:,b,b,0])
    gs=-row+(vk-val)/tot
    return val,Ghat+gs[:,None]
def opt(n,k,m,rng,it=400,init=None):
    x,w=np.polynomial.legendre.leggauss(k//2+1); Q=(x+1)/2; wq=w/2
    iu=np.triu_indices(n)
    def f(th):
        W=np.zeros((n,n)); W[iu]=np.exp(np.clip(th,-40,40)); W=W+np.triu(W,1).T
        v,G=J(W,k,m,Q,wq); g=(G+G.T); g[np.diag_indices(n)]/=2
        return -v,-(g[iu]*W[iu])
    th=rng.normal(size=len(iu[0]))*rng.choice([.5,2,4]) if init is None else init
    r=minimize(f,th,jac=True,method='L-BFGS-B',options=dict(maxiter=it),bounds=[(-25,25)]*len(th))
    W=np.zeros((n,n)); W[iu]=np.exp(r.x); W=W+np.triu(W,1).T
    return -r.fun,W/W.sum()
if __name__=="__main__":
    rng=np.random.default_rng(1)
    t0=time.time()
    for k,m in [(2,1),(3,1),(3,2),(4,1),(4,2),(5,1),(6,2),(7,1)]:
        for n in (4,8):
            best=max(opt(n,k,m,rng)[0] for _ in range(4))
            e=m/(k+1)
            print(k,m,n,'best %.5f walk %.5f ratio/sqrt(eps) %.4f walkratio %.4f'%(best,walk(k,m),best/e**.5,walk(k,m)/e**.5),round(time.time()-t0),flush=True)
