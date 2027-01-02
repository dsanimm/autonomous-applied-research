"""Restarted exact-neighbourhood local search on integer grids; variants of the model.
mode: base | forced (minimum release may exceed inflow) | spill | tail (head reduced by beta*u) | start | end | neg"""
import random,sys,collections
import numpy as np
NEG=-1e18
def run(R,lo,hi,s0):
    T=len(R); S=R[0].shape[0]-1; x=np.arange(S+1)
    V=np.where((x>=lo[-1])&(x<=hi[-1]),0.,NEG); arg=[]
    for t in range(T-1,-1,-1):
        M=R[t]+V[None,:]; k=M.argmax(1); arg.append(k); W=M[x,k]
        if t: V=np.where((x>=lo[t-1])&(x<=hi[t-1]),W,NEG)
    if W[s0]<-1e17: return None,None
    s=s0;P=[]
    for k in arg[::-1]: s=int(k[s]);P.append(s)
    return W[s0],P
def val(R,s0,P): return sum(R[t][([s0]+P)[t],P[t]] for t in range(len(P)))
def climb(R,lo,hi,s0,P):
    v=val(R,s0,P)
    while True:
        v2,P2=run(R,[max(l,x-1) for l,x in zip(lo,P)],[min(h,x+1) for h,x in zip(hi,P)],s0)
        if v2<=v+1e-9: return v,P
        v,P=v2,P2
def build(mode,p,a,L,U,h0,S,lam,beta,theta):
    x=np.arange(S+1); s=x[:,None]; z=x[None,:]; R=[]
    for t in range(len(p)):
        out=s+a[t]-z; u=np.minimum(out,U[t]) if mode=='spill' else out
        head=h0+(1-theta)*s+theta*z-beta*u
        r=np.where((u>=L[t])&(u<=U[t]),p[t]*u*head,NEG).astype(float)
        if t==len(p)-1: r=r+lam*z
        R.append(r)
    return R
if __name__=='__main__':
    mode=sys.argv[1]; random.seed(int(sys.argv[2])); N=int(sys.argv[3]); n=sp=0; worst=(0,)
    for it in range(N):
        T=random.randint(2,7); S=random.choice([8,14]); pm=random.choice([2,10,40]); p=[random.randint(-pm if mode=='neg' else 0,pm) for _ in range(T)]
        A=random.choice([0,4,14]); a=[random.choice([0,random.randint(0,A)]) for _ in range(T)]; U=[random.randint(0,12) for _ in range(T)]
        L=[random.choice([0,random.randint(0,min(u,S if mode=='forced' else x))]) for u,x in zip(U,a)]
        h0=random.choice([1,1,5,20]); s0=random.randint(0,S); lo=[0]*T;hi=[random.choice([S,random.randint(3,S)]) for _ in range(T)]; lam=0
        if random.random()<.5: lo[-1]=hi[-1]=random.randint(0,hi[-1])
        else: lam=random.randint(0,pm*(h0+S))
        beta=random.choice([.1,.5,2]) if mode=='tail' else 0; theta={'start':0,'end':1}.get(mode,.5)
        R=build(mode,p,a,L,U,h0,S,lam,beta,theta); v,P=run(R,lo,hi,s0)
        if v is None: continue
        n+=1
        for r in range(8):
            rng=np.random.default_rng(it*10+r); w=rng.normal(size=T)*30
            Q=[np.where(m>-1e17,w[t]*np.arange(S+1)[None,:]+rng.normal(size=m.shape)*60,NEG) for t,m in enumerate(R)]
            _,q=run(Q,lo,hi,s0); g,q=climb(R,lo,hi,s0,q)
            if g<v-1e-6:
                sp+=1; l=(v-g)/abs(v) if v else 0
                if l>worst[0]: worst=(l,p,a,L,U,h0,s0,hi,lo[-1],lam,beta,q,P,g,v)
                break
    print(mode,'instances',n,'with a spurious local max',sp,worst)
