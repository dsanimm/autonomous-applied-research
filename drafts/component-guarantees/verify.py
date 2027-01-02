"""Independent re-check of both claims. NumPy + stdlib, one thread. Exits nonzero on failure."""
import itertools, random, sys
from fractions import Fraction as F
import numpy as np
rng=np.random.default_rng(64); random.seed(64)

def partitions(m,n):
    for a in itertools.product(range(n),repeat=m):
        B=[0]*n
        for o,i in enumerate(a): B[i]|=1<<o
        yield B

# ---------- 1. explicit three-object example, exact arithmetic ----------
def example(n,H,k):
    """g(x)=h/n+max(max_a x_a, x1+x2+x3-h), h=min H, types on a (k+1)^3 grid of the box."""
    h=min(H); grid=list(itertools.product(*[[F(j*Ha,k) for j in range(k+1)] for Ha in H]))
    g={x:F(h,n)+max(max(x),sum(x)-h) for x in grid}; hit=set()
    for prof in itertools.combinations_with_replacement(grid,n):
        s=sum(g[x] for x in prof)-sum(map(max,zip(*prof)))
        assert s>=0
        if s==0: hit.update(prof)
    assert len(hit)==len(grid),'not tight on grid'
    o=(F(0),)*3; a=(F(H[0]),F(0),F(0)); b=(F(0),F(H[1]),F(0)); ab=(F(H[0]),F(H[1]),F(0))
    assert g[ab]-g[a]-g[b]+g[o]!=0
for n,H,k in [(2,(1,1,1),4),(2,(1,2,5),4),(3,(1,1,1),2),(3,(1,2,3),2),(4,(1,1,1),1),(5,(2,3,3),1)]: example(n,H,k)
print('1 explicit example: valid, tight at every grid type, not separable (exact) ok')

# ---------- 2. random tight guarantees are exactly the price formula ----------
def welfare(V,n):
    """V: types x 2^m valuations -> n-dim array of max over partitions"""
    N,M=V.shape; m=int(np.log2(M)+.5); W=np.full((N,)*n,-1e9)
    for B in partitions(m,n):
        t=0
        for i,b in enumerate(B): t=t+V[:,b].reshape([-1 if j==i else 1 for j in range(n)])
        W=np.maximum(W,t)
    return W
def need(W,g,n):
    """slack maximum of W - sum g, and per-type maximum"""
    s=W.copy()
    for i in range(n): s-=g.reshape([-1 if j==i else 1 for j in range(n)])
    return s
def greedy(W,g,n):
    N=len(g)
    for u in rng.permutation(N):
        # lower g(u) as far as all profiles containing u (with multiplicity k) allow
        o=np.arange(N)!=u; best=-1e9
        for k in range(1,n+1):
            T=W[(u,)*k]
            if k<n:
                T=T[np.ix_(*[o]*(n-k))].copy()
                for i in range(n-k): T-=g[o].reshape([-1 if j==i else 1 for j in range(n-k)])
            best=max(best,np.max(T)/k)
        g[u]=best
    return g
def additive_types(m,H):
    return np.array([[sum(x[a] for a in range(m) if b>>a&1) for b in range(1<<m)] for x in itertools.product(*[(0,.37*h,.6*h,h)[:4] for h in H])])
def random_valuation(m,H):
    v=np.zeros(1<<m)
    for b in range(1,1<<m):
        lo=max(v[b^(1<<a)] for a in range(m) if b>>a&1); hi=min(v[b^(1<<a)]+H[a] for a in range(m) if b>>a&1)
        v[b]=lo+rng.random()*(hi-lo)     # lo<=hi is checked below
        assert lo<=hi+1e-12
    return v
def rand_val_safe(m,H):
    while True:
        try: return random_valuation(m,H)
        except AssertionError: pass
def check(m,n,H,V,R):
    M=1<<m; full=M-1; HB=np.array([sum(H[a] for a in range(m) if b>>a&1) for b in range(M)])
    corner=[int(np.where(np.abs(V-np.array([HB[b&c] for c in range(M)])).max(1)<1e-12)[0][0]) for b in range(M)]
    W=welfare(V,n); ps=np.array(list(partitions(m,n))); non=0
    for _ in range(R):
        g=rng.random(len(V))*HB[full]*rng.choice([.1,.4,1]); g=greedy(W,g+need(W,g,n).max()/n,n)
        s=need(W,g,n); assert s.max()<1e-9 and np.abs(s.reshape(len(V),-1).max(1)).max()<1e-9
        t=HB-g[corner]
        assert np.abs(g-(V-t).max(1)).max()<1e-8,'price formula fails'
        for a in range(m):
            for b in range(M):
                if not b>>a&1: assert -1e-9<=t[b|1<<a]-t[b]<=H[a]+1e-9
        S=t[ps].sum(1); assert S.max()<1e-9
        for b in range(M): assert S[(ps==b).any(1)].max()>-1e-8
        u=t-t[0]; non+=np.abs(u-np.array([sum(u[1<<a] for a in range(m) if b>>a&1) for b in range(M)])).max()>1e-7
    return non
for m,n,H,R in [(1,2,(1,),50),(1,3,(1,),50),(2,2,(1,1.7),300),(2,3,(1,1.7),300),(2,4,(1,1),25),(3,2,(1,1,1),300),(3,3,(1,1.5,2),600)]:
    V=additive_types(m,H)
    if (m,n)==(2,4): V=V[[i for i in range(16) if i in (0,3,12,15,5,6,9)]]
    if (m,n)==(3,3):
        keep=[i for i,x in enumerate(itertools.product(range(4),repeat=3)) if set(x)<={0,3} or i%7==0]; V=V[keep]
    non=check(m,n,H,V,R); print(f'2 additive m={m} n={n}: {R} random tight guarantees all price-type, {non} non-splitting'); assert (non==0)==(m<=2)
for m,n,R in [(2,2,100),(2,3,60),(3,2,60),(3,3,600)]:
    H=(1,)*m; C=np.array([[bin(b&c).count('1') for c in range(1<<m)] for b in range(1<<m)],float)
    V=np.vstack([C]+[rand_val_safe(m,H) for _ in range(12)])
    non=check(m,n,H,V,R); print(f'2 general valuations m={m} n={n}: {R} ok, {non} with non-additive price'); assert (non==0)==(m<=2)

# ---------- 3. dimension 2^(m-1) ----------
for m,n in [(1,2),(2,2),(2,3),(3,2),(3,3),(4,2),(4,3),(4,4),(5,2),(5,3)]:
    d=F(1,10)
    psi=lambda k:F(0) if k==0 else F(k) if k==m or 2*k==m else F(k)-d if 2*k<m else F(k)+d
    t=[(psi(bin(b).count('1'))-psi(m)/n)/2 for b in range(1<<m)]
    rows=[]; cov=set()
    for a in range(m):
        for b in range(1<<m):
            if not b>>a&1: assert 0<t[b|1<<a]-t[b]<1
    for B in set(tuple(sorted(B)) for B in partitions(m,n)):
        s=sum(t[b] for b in B); assert s<=0
        if s==0:
            cov.update(B); r=[0]*(1<<m)
            for b in B: r[b]+=1
            rows.append(r)
    assert len(cov)==1<<m; assert (1<<m)-np.linalg.matrix_rank(np.array(rows,float))==1<<(m-1),(m,n)
print('3 family has local dimension 2^(m-1) at the test point ok')

# ---------- 4. two agents, general submodular components: six-point witness, exact ----------
for _ in range(3000):
    r=lambda lo:F(random.randint(lo,30),random.randint(1,12))
    al,be,ga,de=r(0),r(0),r(1),r(1); e=min(ga,de)/2
    Da=[[0,al,al+be+2*ga],[al,0,be],[al+be+2*ga,be,0]]; sg=(1,-1)
    f={}
    for s in (0,1):
        f[0,s]=al+ga+de/2+sg[s]*e; f[2,s]=be+ga+de/2+sg[s]*e; f[1,s]=de/2-sg[s]*e
    eq=set()
    for p in f:
        for q in f:
            d=Da[p[0]][q[0]]+(de if p[1]!=q[1] else 0); assert f[p]+f[q]>=d
            if f[p]+f[q]==d: eq|={p,q}
    assert len(eq)==6 and f[0,0]-f[0,1]-f[1,0]+f[1,1]==4*e!=0
print('4 six-point witness valid and tight for 3000 random rational parameter sets ok')
# random search on two max-type components must never find a non-splitting one; quadratic ones must
import explore as E
for name,Ds,want in [('max,max',[E.line(1,1.3,0),E.line(.7,1,0)],False),('quad,max',[E.line(1,1,1),E.two(1)],True),('quad,quad',[E.line(1,1,1)]*2,True)]:
    idx,D=E.prod(Ds); pos={x:i for i,x in enumerate(idx)}; bad=0
    for _ in range(600):
        f=rng.random(len(D))*D.max(); f=E.tight(D,f+max(0,(D-f[:,None]-f[None]).max())/2)
        bad+=max(abs(f[i]-f[pos[x[0],0]]-f[pos[0,x[1]]]+f[0]) for i,x in enumerate(idx))>1e-7
    print('4 random',name,bad,'of 600 non-splitting'); assert (bad>0)==want
print('ALL CHECKS PASSED')
