"""Re-checks claim.md. Standard library + NumPy. python -B verify.py  (exit 1 on failure)"""
import sys, math
from fractions import Fraction as F
from itertools import combinations, permutations
import numpy as np
ok=True
def chk(name,c,info=''):
    global ok; ok&=bool(c); print('PASS' if c else 'FAIL',name,info,flush=True)
# --- A: Algorithm 5 of Chauvet & Gerber, literally, by complete tree, exact ---------------
def alg5(pi,n):
    N=len(pi); out={}
    def rec(p,left,drawn,t,pr):
        if t>n: out[frozenset(drawn)]=out.get(frozenset(drawn),0)+pr; return
        m=n-t+1; w={k:p[k]*(m-p[k])/(1-p[k]) for k in left} if m>1 else {k:p[k] for k in left}
        T=sum(w.values())
        for j in left:
            q=dict((k,(m-1)*p[k]/(m-p[j])) for k in left if k!=j)
            rec(q,[k for k in left if k!=j],drawn+[j],t+1,pr*w[j]/T)
    rec(dict(enumerate(pi)),list(range(N)),[],1,F(1)); return out
# --- B: product-form recursion on subsets (separate code) ---------------------------------
sys.path.insert(0,'.')
from brewer import design, upsets
pi=[F(99,100)]*2+[F(34,100)]*3
D=alg5(pi,3); E=design(pi,3)
chk('two implementations agree', all(D[frozenset(k for k in range(5) if s>>k&1)]==p for s,p in E.items()) and len(D)==len(E))
chk('inclusion probabilities reproduced exactly',all(sum(p for s,p in D.items() if k in s)==pi[k] for k in range(5)) and sum(pi)==3)
pij=sum(p for s,p in D.items() if {0,1}<=s); cov=pij-pi[0]*pi[1]
hand=2*F(99,100)-1+D[frozenset({2,3,4})]
chk('counterexample: covariance > 0',cov>0 and hand==pij,f'cov={cov} ={float(cov):.6e}; P(neither)={float(D[frozenset({2,3,4})]):.6e}')
# --- C: theorem 1, every (n,N) with 3<=n<=N-2, N<=8: explicit violation, exact ------------
def lump(n,L,K,a,num=F):
    """exact chain on (#large drawn,#small drawn)"""
    c=(n-L*a)/K; st={(0,0):num(1)}
    for r in range(n):
        m=n-r;nx={}
        for (i,j),p in st.items():
            S=n-i*a-j*c
            wa=(L-i)*a*(S-a)/(S-m*a) if i<L else num(0); wc=(K-j)*c*(S-c)/(S-m*c) if j<K else num(0); T=wa+wc
            if i<L: nx[i+1,j]=nx.get((i+1,j),0)+p*wa/T
            if j<K: nx[i,j+1]=nx.get((i,j+1),0)+p*wc/T
        st=nx
    assert abs(sum(p*i for (i,j),p in st.items())-L*a)<1e-9
    return st
def c2(n,K,a,num=F): return lump(n,2,K,a,num).get((2,n-2),0)-a*a
bad=[]
for N in range(5,9):
    for n in range(3,N-1):
        if not c2(n,N-2,1-F(1,10**4))>0: bad.append((n,N))
chk('positive pair covariance for all 3<=n<=N-2, N<=8 (eps=1e-4)',not bad,bad)
v=[c2(3,40,F(92,100)),c2(12,400,F(8,10))]
chk('milder examples: n=3,N=42,pi=.92; n=12,N=402,pi=.80',min(v)>0,[float(x) for x in v])
# --- D: n=2 and N=n+1: no violation; Lorentzian signature for n=2 -------------------------
rng=np.random.default_rng(11)
def rp(N,n):
    while 1:
        x=rng.dirichlet(np.ones(N)*rng.choice([.3,1,3]))*n
        if x.max()<.9999 and x.min()>1e-5:return x
mx=-9;sig=-9
for N,n in ((4,2),(5,2),(4,3),(5,4)):
    S=[sum(1<<i for i in c) for c in combinations(range(N),n)];sp=[]
    for a in range(1,N//2+1):
        for A in combinations(range(N),a):
            B=[i for i in range(N) if i not in A]
            mat=lambda X:np.array([[(s&sum(1<<i for i in X)) in u for s in S] for u in upsets(X)],float)
            sp.append((mat(A),mat(B)))
    for _ in range(300):
        p=rp(N,n);d=design([float(x) for x in p],n);q=np.array([d.get(s,0) for s in S])
        for MA,MB in sp: mx=max(mx,((MA*q)@MB.T-np.outer(MA@q,MB@q)).max())
        if n==2:
            Q=np.zeros((N,N))
            for s,x in zip(S,q):
                i,j=[k for k in range(N) if s>>k&1];Q[i,j]=Q[j,i]=x
            sig=max(sig,np.linalg.eigvalsh(Q)[-2])
chk('n=2 and N=n+1: all increasing event pairs, 1200 random designs',mx<1e-13,mx)
chk('n=2: exactly one positive eigenvalue',sig<1e-13,sig)
# --- E: theorem 2 --------------------------------------------------------------------------
def P0(n,a,b):
    m=np.arange(1,n+1);t=lambda a:a*a*(m-1)/(n*(n-m*a)); return np.prod((1-(a+b)/n)/(1+t(a)+t(b)))
e=[abs(c2(n,10**6,a,float)-(P0(n,a,a)-(1-a)**2)) for n,a in ((3,.92),(5,.6),(12,.8))]
chk('many-small-units formula vs chain with K=1e6',max(e)<1e-6,max(e))
x=(np.arange(20000)+.5)/20000; J=lambda a,b:(a*b*x*x/((1-a*x)*(1-b*x))).mean()-1
r=[]
for a,b in ((.6,.6),(.70,.70),(.73,.73),(.9,.9),(.5,.95),(.3,.99)):
    n=20000;r.append((n*math.log(P0(n,a,b)/((1-a)*(1-b))),a*b*J(a,b)))
chk('1/n expansion',all(abs(u-w)<.02*max(1,abs(w)) and u*w>0 for u,w in r),[(round(u,4),round(w,4)) for u,w in r])
f=lambda a:a/(1-a)+2*math.log(1-a);lo,hi=.5,.9
for _ in range(60): m=(lo+hi)/2; lo,hi=(m,hi) if f(m)<0 else (lo,m)
chk('threshold a*=0.71533',abs(lo-.71533)<1e-5 and abs(J(lo,lo))<1e-4,lo)
print('ALL PASS' if ok else 'FAILED'); sys.exit(not ok)
