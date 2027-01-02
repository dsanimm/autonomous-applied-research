"""Own check of the corrected claim of run c: padding to even n, T = n(nQ+2), spans, outerplanar doubled cycle, feasibility,
both width definitions and both gap factors. No import from c/. Integral bases are enumerated in full for n = 4; for n = 6, 8
every circuit's width is computed from the definition and one attaining basis is tested by determinant. For n = 4, 6 the same is
repeated on the simple graph obtained by subdividing one arc of each pair, and every {-1,0,1} cycle vector is checked for n = 4."""
import os,sys,itertools,random
for k in('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import numpy as np
from fractions import Fraction
def instance(q,B):
    Q=sum(q); q=list(q)+[0]
    while len(q)<4 or len(q)%2: q.append(0)
    n=len(q); T=n*(n*Q+2); span=T//2+T//n-1; arcs=[]
    for i in range(n):
        lo=1+n*B if i==0 else 0
        for l in(lo,lo-T//2-n*q[i]): arcs.append((i,(i+1)%n,l%T,l%T+span))
    assert T%2==0 and T%n==0 and all(0<=l<T and T/2<=u-l<=T-2 for *_,l,u in arcs)
    return n,T,arcs
def circuits(n,arcs):
    inc={v:[(k,a[1],1) for k,a in enumerate(arcs) if a[0]==v]+[(k,a[0],-1) for k,a in enumerate(arcs) if a[1]==v] for v in range(n)}; found={}
    def go(s,v,used,seen):
        for k,w,g in inc[v]:
            if k in used: continue
            if w==s:
                key=frozenset(used|{k})
                if key not in found: x=[0]*len(arcs); [x.__setitem__(a,b) for a,b in {**used_sign,k:g}.items()]; found[key]=x
            elif w>s and w not in seen:
                used_sign[k]=g; go(s,w,used|{k},seen|{w}); del used_sign[k]
    for s in range(n): used_sign={}; go_s=go; globals()['used_sign']=used_sign; go_s(s,s,frozenset(),{s})
    return list(found.values())
def widths(x,arcs,T):
    lo=sum(g*(a[2] if g>0 else a[3]) for g,a in zip(x,arcs)); hi=sum(g*(a[3] if g>0 else a[2]) for g,a in zip(x,arcs))
    f=hi//T-(-(-lo//T)); return f+1,f
def feasible(n,T,arcs):
    S=np.zeros(T,bool); S[0]=True; x=np.arange(T)
    for i in range(n):
        ok=np.ones(T,bool)
        for a in arcs:
            if a[0]==i: ok&=(x-a[2])%T<=a[3]-a[2]
        idx=np.where(ok)[0]; N=np.zeros(T,bool)
        for s in np.where(S)[0]:
            N[(idx+s)%T]=True
            if N.all(): break
        S=N
    return bool(S[0])
def simple(n,arcs):
    """subdivide the second arc of each pair; the new second half has bounds [0,0]"""
    out=[]
    for i in range(n): (s,h,l,u),(s2,h2,l2,u2)=arcs[2*i],arcs[2*i+1]; out+=[(s,h,l,u),(s2,n+i,l2,u2),(n+i,h2,0,0)]
    return out
def connected(V,arcs):
    seen={min(V)}; st=[min(V)]
    while st:
        v=st.pop()
        for s,h,*_ in arcs:
            for a,b in((s,h),(h,s)):
                if a==v and b in V and b not in seen: seen.add(b); st.append(b)
    return seen==V
def conventions(n,T,arcs,X):
    A=simple(n,arcs); V=set(range(2*n)); assert len({frozenset(a[:2]) for a in A})==3*n==len(A)
    assert connected(V,A) and all(connected(V-{v},A) for v in V)
    Y=circuits(2*n,A); lift=lambda x:tuple(g for i in range(n) for g in(x[2*i],x[2*i+1],x[2*i+1]))
    neg=lambda x:tuple(-g for g in x); S={min(tuple(y),neg(y)) for y in Y}
    assert S=={min(lift(x),neg(lift(x))) for x in X} and len(S)==len(X)
    assert all(widths(lift(x),A,T)==widths(x,arcs,T) for x in X)
    if n==4:
        for x in itertools.product((-1,0,1),repeat=2*n):
            h={x[2*i]+x[2*i+1] for i in range(n)}
            if any(x) and len(h)==1:
                assert widths(x,arcs,T)[0]>=2 and (h not in({1},{-1}) or sum(map(abs,x))==n)
def run(q,B):
    n,T,arcs=instance(q,B); X=circuits(n,arcs); assert len(X)==n+2**n
    if n<=6: conventions(n,T,arcs,X)
    for x in X:
        bal=[0]*n
        for g,a in zip(x,arcs): bal[a[0]]-=g; bal[a[1]]+=g
        assert not any(bal)
    W=np.array([widths(x,arcs,T) for x in X]); assert W[:,0].min()>=2
    yes=any(sum(s)==B for r in range(len(q)+1) for s in itertools.combinations(q,r)); h=n//2
    want=(2**n*(h if yes else h+1),(h-1) if yes else h)
    cot=[k for k in range(2*n) if k not in range(0,2*(n-1),2)]; M=np.array(X)[:,cot].astype(float); lng=[i for i,x in enumerate(X) if sum(map(abs,x))==n and n>2]
    if n==4:
        C=np.array(list(itertools.combinations(range(len(X)),n+1))); C=C[np.rint(np.abs(np.linalg.det(M[C])))==1]
        got=tuple(int(np.prod(W[C,j],axis=1).min()) for j in(0,1))
    else:
        dig=[i for i in range(len(X)) if i not in lng]; i=min(lng,key=lambda i:W[i,0]); S=dig+[i]
        assert round(abs(np.linalg.det(M[S])))==1; got=tuple(int(np.prod(W[S,j])) for j in(0,1))
    assert got==want,(q,B,got,want)
    if T<=400: assert feasible(n,T,arcs)
    return n,yes,got
res={}; rng=random.Random(21); cases=[((1,2),B) for B in range(4)]+[((2,2,2),B) for B in range(7)]+[((3,),1),((3,),3)]
cases+=[(q,rng.randint(0,sum(q))) for q in(tuple(rng.randint(1,9) for _ in range(k)) for k in(1,2,3)*12)]
cases+=[((2,4,6,8),9),((1,2,4,8),11),((2,2,2,2,2),5),((3,5,7,9,1),13),((2,)*7,5),((2,)*7,6)]
for q,B in cases:
    n,y,g=run(q,B); res.setdefault((n,y),set()).add(g)
for n in sorted({k[0] for k in res}):
    a,b=min(res[n,True]),min(res[n,False]); h=n//2
    assert len(res[n,True])==len(res[n,False])==1 and Fraction(b[0],a[0])==Fraction(h+1,h) and Fraction(b[1],a[1])==Fraction(h,h-1)
    print('n',n,'yes',a,'no',b,'ratios',Fraction(b[0],a[0]),Fraction(b[1],a[1]))
print(len(cases),'instances, 0 failures (n = 4, 6 also as simple graphs)')
