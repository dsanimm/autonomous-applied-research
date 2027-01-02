"""Re-checks proof.md. About a minute, one thread. Exits nonzero on failure."""
import sys,time,math,itertools
from fractions import Fraction as Fr
from core import *
import types_ as F
t0=time.time(); ok=True
def chk(name,b):
    global ok; ok&=bool(b); print(("ok   " if b else "FAIL ")+name,f"[{time.time()-t0:.0f}s]",flush=True)
# 0. solver anchor: Theorem 6 of arXiv:2511.11371 (7/15, 3/5, 1/2)
b=lambda *a: sum(1<<(i-1) for i in a)
S=[(b(i),1.) for i in range(1,10)]
for t in (1,4,7): S+=[(b(t,t+1),1.),(b(t,t+2),1.),(b(t+1,t+2),1.)]
S+=[(b(1,2,3,4,5,6),3.),(b(4,5,6,7,8,9),3.)]
N,H,V,Vh=both(setcover(9,S),9)
chk("solver reproduces published Theorem 6",np.allclose(N,[.6]*3+[7/15]*3+[.6]*3) and np.allclose(H,.5))
W=np.array([[0,4,4,4,3],[4,0,0,0,6],[4,0,0,0,6],[4,0,0,0,6],[3,6,6,6,0]],float)
N,H,V,Vh=both(routing_cost(W,2),4)
chk("solver reproduces Fig. 2 of arXiv:2401.04040 (5,5,5,6 and 4,4,4,6)",np.allclose(N,[5,5,5,6]) and np.allclose(H,[4,4,4,6]))
# 1. Theorem A on random metrics, capacity 2, full 2^n LPs
rng=np.random.default_rng(7); lo=9; hi=0; emp=tot=0
for n,R in ((1,3),(2,40),(3,150),(4,250),(5,300),(6,250),(7,120)):
    for _ in range(R):
        ty=rng.integers(3)
        if ty==0: X=rng.random((n+1,2)); W=np.hypot(*(X[:,None]-X[None]).transpose(2,0,1))
        elif ty==1: Z=np.triu(rng.integers(0,7,(n+1,n+1)),1).astype(float); Z[0]=np.maximum(Z[0],1); W=closure(Z+Z.T)
        else: X=rng.integers(0,4,(n+1,1)); W=np.abs(X[:,None]-X[None]).sum(-1).astype(float)
        if W[0,1:].min()<=0: continue
        c=routing_cost(W,2)
        if n==1: N=H=c[1:]; V=Vh=0
        else: N,H,V,Vh=both(c,n)
        tot+=1; emp+=V-Vh>1e-7; s=2*W[0,1:]; q=np.r_[N/s,H/s]; lo=min(lo,q.min()); hi=max(hi,q.max())
chk(f"Theorem A: {tot} random games ({emp} empty core), share/c(p) in [{lo:.6f},{hi:.6f}]",lo>=.5-1e-6 and hi<=1+1e-6 and emp>100)
# 2. type-reduced routing costs agree with brute force routing on the tree metric
def tree(Q,k,L,w):
    site=[0]*1+[-1]+[i+1 for i in range(k) for _ in range(L)]; n=len(site)
    W=np.zeros((n,n)); pos=lambda s: 0 if s==0 else w/2 if s==-1 else .5
    for i in range(n):
        for j in range(n):
            a,c=site[i],site[j]
            W[i,j]=0 if a==c else abs(pos(a)-pos(c)) if min(a,c)<=0 else 1-w
    return W,site[1:]
good=True
for Q,k,L,w in ((2,2,3,.5),(2,3,3,.5),(3,2,5,1/3)):
    W,site=tree(Q,k,L,w); c=routing_cost(W,Q); n=len(site)
    for M in range(1<<n):
        cs=[0]*(k+1)
        for i in range(n):
            if M>>i&1: cs[max(site[i],0)]+=1
        if M%(1 if n<9 else 5)==0: good&=abs(F.leafcost(tuple(cs[1:]),cs[0],Q,w)-c[M])<1e-9
chk("site-count cost formula = brute-force routing cost",good)
# 3. the explicit instances (units as in proof.md)
N,H,V,Vh=F.family(2,3,3,.5,3,5)
chk(f"Prop B1, 25 players, capacity 2: N={np.round(4*N,6)}, N_h={np.round(4*H,6)}",np.allclose(4*N,[3,1,2],atol=1e-6) and np.allclose(4*H,2))
W=np.full((14,14),0.); st=[0]+[1]*3+[2]*5+[3]*5
for i in range(14):
    for j in range(14): W[i,j]=0 if st[i]==st[j] else 2 if 0 in (st[i],st[j]) else 4
N,H,V,Vh=both(routing_cost(W,2),13)
chk("Prop B2, 13 players, all 2^13 coalitions: N=(4x3,2x10), N_h=2",np.allclose(N,[4]*3+[2]*10,atol=1e-6) and np.allclose(H,2,atol=1e-6))
for Q in (3,4,5):
    N,H,V,Vh=F.family(Q,3,2*Q-1,1/Q,3,Q+1)
    chk(f"Theorem C, capacity {Q}, {9*Q+1} players: N={np.round(Q*N,6)+0}, N_h={np.round(Q*H,6)}",
        np.allclose(Q*N,[Q/(Q-1),0,Q*(2*Q-3)/(Q*Q-1)],atol=1e-6) and np.allclose(Q*H,1,atol=1e-6))
good=True
for Q in range(3,200):   # exact dual certificate
    mu=Fr(Q,Q+1); b0=Fr(1,Q+1); b1=mu*Fr(3,2*(Q-1)); b3=mu*Fr(2*Q-5,2*(Q-1)); u=Fr(Q,Q-1); g=Fr(Q*(2*Q-3),Q*Q-1)
    good&=min(b0,b1,b3)>0 and b0+b1+b3==1 and b1+b3==mu and 3*Q+(Q-1)*(b1+3*b3)==3*mu*(2*Q-1)
    good&=3*(2*Q-1)*u+3*(Q+1)*g==12*Q and 1<=g<=Q
chk("Theorem C: exact certificate identities, Q=3..199",good)
# Prop D: the cost formula against brute-force routing from the edge lengths (leaf sites of 3, 2, 1 players, p, one side site of 2)
st=[0,1,1,1,2,2,3,4,5,5]; W=np.zeros((10,10))   # 0 depot, 1-3 leaf sites, 4 = p, 5 side site
for i,a in enumerate(st):
    for j,d in enumerate(st):
        a1,d1=min(a,d),max(a,d)
        W[i,j]=0 if a==d else (.5 if d1==4 else 1) if a1==0 else .5 if d1==4 else 2
c=routing_cost(W,2); good=True
for M in range(1<<9):
    k=[0]*6
    for i in range(9):
        if M>>i&1: k[st[i+1]]+=1
    good&=abs(c[M]-(2*sum(math.ceil(k[s]/2) for s in (1,2,3,5))+(k[4] and all(k[s]%2==0 for s in (1,2,3)))))<1e-9
chk("Prop D: cost formula = brute-force routing cost, 9 players",good)
# distinct locations: a private edge of length eps per player adds 2 eps |S| to c(S) and 2 eps to every share
good=True; eps=.01; size=np.array([bin(M).count("1") for M in range(32)])
for r in range(40):
    X=rng.integers(0,4,(6,2)).astype(float); X[0]=(-1,-1); W=np.abs(X[:,None]-X[None]).sum(-1); Q=2+r%2
    E=W+2*eps*(1-np.eye(6)); E[0,1:]-=eps; E[1:,0]-=eps
    c=routing_cost(W,Q); d=routing_cost(E,Q); N,H,_,_=both(c,5); N1,H1,_,_=both(d,5)
    good&=np.allclose(d,c+2*eps*size) and np.allclose(N1,N+2*eps,atol=1e-6) and np.allclose(H1,H+2*eps,atol=1e-6)
chk("distinct locations: both nucleoli shift by 2 eps, 40 random games",good)
orig=F.leafcost
F.leafcost=lambda cs,p,Q,w: sum(math.ceil(c/Q) for c in cs)+(w if p and all(c%Q==0 for c in cs) else 0)
N,H,V,Vh=F.family(2,3,3,.5,6,5); F.leafcost=orig
chk(f"Prop D, no triangle inequality, 40 players: N={np.round(2*N,6)+0}, N_h={np.round(2*H,6)}",np.allclose(2*N,[2,0,1],atol=1e-6) and np.allclose(2*H,1))
print("ALL OK" if ok else "FAILED"); sys.exit(0 if ok else 1)
