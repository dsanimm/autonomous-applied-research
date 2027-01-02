import os
for v in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import numpy as np, sys, time
from scipy.optimize import minimize
from math import comb
# translation-invariant chain on Z x blocks; label = (position, block, uniform). Infinite-volume limit of finite reversible chains.
def walk(k,m): return sum(comb(2*r,r)*comb(2*(k-r),k-r) for r in range(m))/4**k
class M:
    def __init__(s,B,L,k,m):
        s.B,s.L,s.k,s.m=B,L,k,m
        x,w=np.polynomial.legendre.leggauss(k//2+1); s.Q=(x+1)/2; s.wq=w/2
        N=2*k*L+1; s.N=N; n=N*B; s.n=n
        pos=np.repeat(np.arange(N)-k*L,B); bl=np.tile(np.arange(B),N)
        # parameter classes: (a,b,shift) ~ (b,a,-shift)
        idx=-np.ones((B,B,2*L+1),int); c=0
        for sh in range(-L,L+1):
            for a in range(B):
                for b in range(B):
                    if idx[a,b,sh+L]<0: idx[a,b,sh+L]=idx[b,a,L-sh]=c; c+=1
        s.idx=idx; s.np=c
        d=pos[None,:]-pos[:,None]; s.ok=abs(d)<=L
        s.code=np.where(s.ok,(bl[:,None]*B+bl[None,:])*(2*L+1)+np.clip(d,-L,L)+L,0)
        s.bl=bl
        start=k*L*B+np.arange(B); s.start=start
        st=(np.arange(n)[None,:]>start[:,None]).astype(float)[None].repeat(len(s.Q),0)
        st[:,np.arange(B),start]=1-s.Q[:,None]; s.st=st[...,None]
    def f(s,th):
        w=np.exp(th); W=w[s.idx]; pi=W.sum((1,2)); tot=pi.sum()
        P3=W/pi[:,None,None]; P=np.where(s.ok,P3.ravel()[s.code],0)
        st=s.st; B=s.B; q=len(s.Q); ar=np.arange(B)
        V=[np.ones((q,B,s.n,s.m))]; Ds=[]
        for i in range(s.k):
            v=V[-1]; nx=np.zeros_like(v); nx[...,:-1]=v[...,1:]
            d=st*v+(1-st)*nx; Ds.append(d); V.append(np.matmul(P,d))
        vk=np.einsum('q,qb->b',s.wq,V[-1][:,ar,s.start,0]); val=vk@pi/tot
        F=np.zeros((q,B,s.n,s.m)); F[:,ar,s.start,0]=s.wq[:,None]*pi/tot
        GP=np.zeros((s.n,s.n))
        for i in range(s.k-1,-1,-1):
            GP+=np.tensordot(F,Ds[i],axes=([0,1,3],[0,1,3]))
            F=np.matmul(P.T,F); t=(1-st)*F; nx=np.zeros_like(F); nx[...,1:]=t[...,:-1]; F=st*F+nx
        g3=np.bincount(s.code[s.ok],GP[s.ok],minlength=P3.size).reshape(P3.shape)
        gW=(g3-(g3*P3).sum((1,2))[:,None,None])/pi[:,None,None]+((vk-val)/tot)[:,None,None]
        g=np.bincount(s.idx.ravel(),gW.ravel(),minlength=s.np)
        return -val,-g*w
    def opt(s,th,it=300):
        r=minimize(s.f,th,jac=True,method='L-BFGS-B',options=dict(maxiter=it),bounds=[(-25,25)]*s.np)
        return -r.fun,r.x
if __name__=="__main__":
    rng=np.random.default_rng(2); t0=time.time()
    M0=M(2,2,3,2); th=rng.normal(size=M0.np); v,g=M0.f(th); e=np.zeros_like(th); e[3]=1e-6
    print('gradcheck',g[3],(M0.f(th+e)[0]-M0.f(th-e)[0])/2e-6)
    for k,m in [(2,1),(3,1),(3,2),(4,1),(4,2),(4,3),(5,2),(5,1),(6,2),(6,3),(7,1)]:
        for B,L in ((1,2),(3,2),(5,2)):
            mm=M(B,L,k,m); best=max(mm.opt(rng.normal(size=mm.np)*rng.choice([.3,1,3]))[0] for _ in range(4))
            e=m/(k+1); print(k,m,(B,L),'best %.6f walk %.6f  r %.4f walk r %.4f triv %.4f'%(best,walk(k,m),best/e**.5,walk(k,m)/e**.5,min(1,((2*m-1)/(k+1))**.5)/e**.5),round(time.time()-t0),flush=True)
