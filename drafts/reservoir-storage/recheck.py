"""Independent check of the corrected claim b (README.md): searches the active sets of small instances for KKT points in storage/release space.
Floating point with tolerances; where a whole segment is stationary it may find one point of it or none.
No code of verify.py is used. Model N: no spill. Model S: free spill."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import sys,itertools
import numpy as np
from scipy.optimize import linprog
def cone_gap(C,g):
    """least max-norm distance from g to the cone spanned by the columns of C"""
    n,m=C.shape;o=np.ones((n,1))
    q=linprog(np.r_[np.zeros(m),1.],A_ub=np.block([[C,-o],[-C,-o]]),b_ub=np.r_[g,-g],bounds=[(0,None)]*(m+1),method='highs')
    return q.fun if q.status==0 else np.inf
bad=[]
def check(ok,m):
    print('ok  ' if ok else 'FAIL',m)
    if not ok: bad.append(m)
def problem(p,a,L,U,lo,hi,s0,h0,lam,spill):
    """variables x=(s_1..s_T) for N, (s,v) for S; returns H,g,c0,G,b for max x'Hx/2+g'x+c0, Gx<=b"""
    T=len(p); n=2*T if spill else T; H=np.zeros((n,n));g=np.zeros(n);c0=0.;G=[];b=[]
    for t in range(T):
        # affine forms: release u = ua+uu.x ; mean head m = ma+mm.x
        uu=np.zeros(n);mm=np.zeros(n);ua=float(a[t]);ma=float(h0)
        if t: uu[t-1]+=1;mm[t-1]+=.5
        else: ua+=s0;ma+=.5*s0
        uu[t]-=1;mm[t]+=.5
        if spill: uu[T+t]-=1
        H+=p[t]*(np.outer(uu,mm)+np.outer(mm,uu));g+=p[t]*(ua*mm+ma*uu);c0+=p[t]*ua*ma
        e=np.zeros(n);e[t]=1;G+=[e,-e,uu,-uu];b+=[hi[t],-lo[t],U[t]-ua,ua-L[t]]
        if spill: z=np.zeros(n);z[T+t]=-1;G.append(z);b.append(0.)
    g[T-1]+=lam
    return H,g,c0,np.array(G),np.array(b,float)
def kkt(H,g,c0,G,b):
    n=len(g);out={}
    for k in range(n+1):
        for A in itertools.combinations(range(len(G)),k):
            M=G[list(A)].reshape(k,n)
            if k and np.linalg.matrix_rank(M)<k: continue
            K=np.block([[H,-M.T],[M,np.zeros((k,k))]]);r=np.r_[-g,b[list(A)]]
            z=np.linalg.lstsq(K,r,rcond=1e-11)[0]
            if np.abs(K@z-r).max()>1e-7: continue
            x=z[:n]
            if (G@x>b+1e-7).any(): continue
            key=tuple(np.round(x,5)+0.)
            if key in out: continue
            act=G@x>b-1e-6;gr=H@x+g
            sc=1+np.abs(gr).max();res=cone_gap(G[act].T,gr/sc) if act.any() else np.abs(gr).max()/sc
            if res<=1e-6: out[key]=x@H@x/2+g@x+c0
    return out
rng=np.random.default_rng(66);ri=lambda x,y:int(rng.integers(x,y+1))
def batch(kind,T,spill,N):
    n=f=pts=0
    for _ in range(N):
        S=ri(3,12);h0=float(rng.choice([.5,1,5]));s0=ri(0,S);p=[ri(0,9) for _ in range(T)];U=[ri(0,8) for _ in range(T)]
        if kind=='ok': a=[ri(0,8)*ri(0,1) for _ in range(T)];L=[-ri(0,3) if rng.random()<.2 else ri(0,min(x,y)) for x,y in zip(U,a)]
        if kind=='loss': a=[ri(-5,4) for _ in range(T)];L=[0]*T          # net loss, no pumping, no compulsory release
        lo=[ri(0,2)*ri(0,1) for _ in range(T)];hi=[ri(3,S) for _ in range(T)];lam=0
        if rng.random()<.5: lo[-1]=hi[-1]=ri(0,hi[-1])
        else: lam=ri(0,60)
        k=kkt(*problem(p,a,L,U,lo,hi,s0,h0,lam,spill))
        if not k: continue
        n+=1;pts+=len(k);v=list(k.values());f+=max(v)-min(v)>1e-5*(1+abs(max(v)))
    return n,pts,f
tot=0
for spill,T,N in((0,2,400),(0,3,250),(0,4,60),(1,2,250)):
    n,k,f=batch('ok',T,spill,N);tot+=n;check(f==0,f"assumptions met, {'spill' if spill else 'no spill'}, T={T}: {n} instances, {k} KKT points, {f} instances with a non-global one")
print('total',tot)
n,k,f=batch('loss',3,0,700);print(f'inflow may be negative, no pumping, no compulsory release, T=3: {f} of {n} instances have a non-global KKT point')
# explicit examples; strict local maximum = vertex with strictly negative derivative along every feasible edge direction (active gradients positively span)
def strict(x,prob):
    H,g,c0,G,b=prob;act=G@x>b-1e-9
    if (G@x>b+1e-9).any(): return None
    gr=H@x+g
    # linear programme: max gr.d over the cone of feasible directions in a box must be attained only at 0
    n=len(x);w=-9
    for i in range(n):
        for sg in(1,-1):
            A=np.zeros((1,n));A[0,i]=sg;q=linprog(-gr,A_ub=G[act],b_ub=np.zeros(act.sum()),A_eq=A,b_eq=[1.],bounds=[(-1,1)]*n,method='highs')
            if q.status==0: w=max(w,-q.fun)
    return w<-1e-9,x@H@x/2+g@x+c0
def ex(nm,a,L,U,X,want,p=(5,1,20),s0=10,spill=0):
    T=len(a);pr=problem(p,a,L,U,[0]*T,[50]*(T-1)+[0],s0,1.,0,spill);r=[strict(np.r_[np.array(x,float),np.zeros(T if spill else 0)],pr) for x in X]
    k=kkt(*pr)
    check(all(q[0] for q in r) and np.allclose([q[1] for q in r],want) and abs(max(k.values())-max(want))<1e-6,f'{nm}: strict local maxima worth {[round(float(q[1]),3) for q in r]}, the larger is the global optimum')
ex('compulsory release 6, no inflow',(0,0,0),(0,6,0),(4,6,4),[(10,4,0),(6,0,0)],[288,204])
ex('net loss of 6 in period 2, no compulsory release, no pumping',(0,-6,0),(0,0,0),(4,4,4),[(10,4,0),(6,0,0)],[240,180])
ex('the same with free spill allowed',(0,-6,0),(0,0,0),(4,4,4),[(10,4,0),(6,0,0)],[240,180],spill=1)
ex("referee's example, net loss with pumping",(-1,-2),(-3,-2),(5,3),[(0,0),(5,0)],[4,1.5],p=(2,3),s0=3)
# start-of-period head: subset-sum reduction by brute force
def best(U,B):
    n=len(U);m=-1e18
    for u in itertools.product(*[range(x+1) for x in U]):
        if sum(u)!=B: continue
        s=B;v=0.
        for t in range(n): v+=u[t]*(1+s);s+=((U[t]-U[t+1])/2 if t+1<n else 0)-u[t]
        m=max(m,v)
    return m
mis=0
for _ in range(80):
    U=sorted((ri(1,6) for _ in range(4)),reverse=True);B=ri(1,sum(U));tgt=B*(1+B+U[0]/2)-B*B/2
    mis+=(abs(best(U,B)-tgt)<1e-9)!=any(sum(c)==B for r in range(5) for c in itertools.combinations(U,r))
check(mis==0,'start-of-period reduction agrees with subset sum in 80 cases')
sys.exit(1 if bad else 0)
