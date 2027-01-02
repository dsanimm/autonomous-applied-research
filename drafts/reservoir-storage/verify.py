"""Re-checks the claims (about a minute). Needs dp.py, t4.py, reduce.py in the same folder."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import random, itertools
from collections import Counter
import numpy as np, sympy as sp
import dp, t4, reduce
def need(c,m):
    if not c: raise SystemExit('FAIL '+m)
# 1 algebra of (8) in proof.md
hx,hy,al,k,eta,nu,d,p=sp.symbols('hx hy al k eta nu d p')
rho=p+(nu-eta-k)/hy; rhop=p+(k-eta)/hx
Psi=(rho-p)*(hy*d+al*d**2/2)+k*d+(p-rhop)*(hx*d+al*d**2/2)+k*d
need(sp.simplify(Psi-nu*d*(1+al*d/(2*hy))-al*d**2/2*((p-(k+eta)/hy)-rhop))==0,'identity (8)')
# 2 identity (2) of proof.md
s,z,a,h0=sp.symbols('s z a h0'); Ph=lambda x:h0*x+al*x**2/2
need(sp.expand((s-z+a)*(h0+al*(s+z)/2)-(Ph(s)-Ph(z)+al*a/2*(s+z)+a*h0))==0,'identity (2)')
# 3 random physical instances: floating-point piecewise DP, pieces/hills and concavity of V in Phi
random.seed(3); mp=Counter(); n=0
for _ in range(1500):
    T=random.randint(2,12); pr=[random.randint(0,9) for _ in range(T)]; aa=[random.choice([0,random.randint(0,12)]) for _ in range(T)]
    U=[random.randint(0,12) for _ in range(T)]; L=[random.choice([0,random.randint(0,min(x,y))]) for x,y in zip(U,aa)]
    H=random.choice([1,4,15]); S=random.choice([10,25]); hi=[S]*T; q=pr+[0]; b=aa+[0]
    c=[(q[t+1]-q[t])/2 for t in range(T)]; e=[(q[t+1]-q[t])*H+(q[t]*b[t]+q[t+1]*b[t+1])/2 for t in range(T)]
    e[-1]+=random.randint(0,9*(H+S)); st=[]
    v=dp.solve([float(x) for x in c],[float(x) for x in e],[0.]*T,[float(S)]*T,[l-x for l,x in zip(L,aa)],[u-x for u,x in zip(U,aa)],random.randint(0,S),st)
    if v is None: continue
    n+=1
    for t,m,h,su in st: need(h<=1,'more than one hill of f_t in the average-head model'); mp[T-t]=max(mp[T-t],m)
print('average-head instances',n,'f_t single-peaked in all; max pieces by stage',[mp[i] for i in range(12)])
# 4 the same DP with arbitrary signs against a refined grid (within tolerance), and at most one convex stationary minimum inside a piece per label
def grid(c,d,lo,hi,L,U,s0,S):
    x=np.arange(S+1); V=np.where((x>=lo[-1])&(x<=hi[-1]),c[-1]*x*x+d[-1]*x,-1e18)
    for t in range(len(c)-1,-1,-1):
        W=np.full(S+1,-1e18)
        for w in range(L[t],U[t]+1):
            y=x-w; ok=(y>=0)&(y<=S); W[ok]=np.maximum(W[ok],V[y[ok]])
        if t==0: return W[s0]
        V=np.where((x>=lo[t-1])&(x<=hi[t-1]),W+c[t-1]*x*x+d[t-1]*x,-1e18)
mp=Counter(); mh=0; n=0
for _ in range(1500):
    T=random.randint(1,12); S=40; K=4
    c=[float(random.randint(-3,3)) for _ in range(T)]; d=[float(random.randint(-150,150)) for _ in range(T)]
    lo=[random.choice([0,random.randint(0,15)]) for _ in range(T)]; hi=[random.randint(20,S) for _ in range(T)]
    L=[random.choice([0,-random.randint(0,15)]) for _ in range(T)]; U=[random.randint(0,15) for _ in range(T)]; s0=random.randint(0,S); st=[]
    v=dp.solve(c,d,lo,hi,L,U,s0,st); g=grid([x/K/K for x in c],[x/K for x in d],[x*K for x in lo],[x*K for x in hi],[x*K for x in L],[x*K for x in U],s0*K,S*K)
    if v is None: need(g<-1e17,'feasibility'); continue
    n+=1; need(-1e-6<=v-g<=1.5*sum(map(abs,c))/K/K+1e-6,'DP against grid')
    for t,m,h,su in st: need(max(Counter(su).values(),default=0)<=1,'one valley per label'); mp[T-t]=max(mp[T-t],m); mh=max(mh,h)
print('arbitrary-sign instances',n,'DP agrees with grid; max hills',mh,'max pieces by stage',[mp[i] for i in range(12)])
# 5 local search on integer grids, models N and S
for mode in ('base','spill'):
    random.seed(21); cnt=0
    for it in range(1200):
        T=random.randint(2,6); S=9; pr=[random.randint(0,10) for _ in range(T)]; aa=[random.choice([0,random.randint(0,9)]) for _ in range(T)]
        U=[random.randint(0,9) for _ in range(T)]; L=[random.choice([0,random.randint(0,min(x,y))]) for x,y in zip(U,aa)]
        hi=[random.randint(3,S) for _ in range(T)]; s0=random.randint(0,S); R=t4.build(mode,pr,aa,L,U,1,S,random.randint(0,90),0,.5)
        v,P=t4.run(R,[0]*T,hi,s0)
        if v is None: continue
        cnt+=1
        for r in range(5):
            rg=np.random.default_rng(99*it+r); Q=[np.where(m>-1e17,rg.normal(size=m.shape)*60+rg.normal()*30*np.arange(S+1),-1e18) for m in R]
            _,q=t4.run(Q,[0]*T,hi,s0); g,q=t4.climb(R,[0]*T,hi,s0,q); need(abs(g-v)<1e-6,'spurious local maximum '+mode)
    print(mode,cnt,'instances, no spurious local maximum')
# 6 counterexamples
def rev(pr,aa,rel,s,theta=.5):
    J=0
    for x,y,u in zip(pr,aa,rel): e=s+y-u; J+=x*u*(1+(1-theta)*s+theta*e); s=e
    return J
f=lambda u:rev([5,1,20],[0]*3,[u,6,4-u],10)
need(abs(f(0)-288)+abs(f(4)-204)<1e-9 and f(.01)<f(0) and f(3.99)<f(4),'forced-release example')
g=lambda u:rev([-1],[10],[u],0); need(g(0)==0 and g(10)==-10 and g(.01)<0 and g(9.99)<-10,'negative price example')
q=lambda u:rev([1,1],[0,0],[u,6-u],6,0.); need(abs(q(6)-q(1)-5)<1e-9 and q(5.99)<q(6) and q(1.01)<q(1),'start-of-period example')
R=t4.build('base',[5,1,20,0,5,1,20],[0,0,0,10,0,0,0],[0,6,0,0,0,6,0],[4,6,4,0,4,6,4],1,10,0,0,.5); hi=[10,10,0,10,10,10,0]; lm=set()
for u,w in itertools.product((0,4),(0,4)):
    P=[10-u,4-u,0,10,10-w,4-w,0]; val,Q=t4.climb(R,[0]*7,hi,10,P); need(Q==P,'product example'); lm.add(tuple(P))
need(len(lm)==4,'4 local maxima with two copies')
# 7 reduction
print('reduction agrees with subset sum, yes-instances',reduce.check()); print('ALL OK')
