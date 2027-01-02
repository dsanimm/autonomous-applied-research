"""Exact part of claim 1 (rational arithmetic; needs SymPy; under a minute). Exits nonzero on failure.
1. every layout of N = 1..4 units, all reached from the feed: slope S <= (N+1)/2 at every cut R = 1/2 with positive slope
2. one circuit each for N = 5, 6, 8, 10 with log-odds slope L > (N+1)/2
Method (proof.md, section 4): with x = P/(1-P), R = A/(A+B), where A and B are polynomials in x with nonnegative integer coefficients.
At R = 1/2, S = (1+x)^2 (A'-B')/(4A) and L = x (A'-B')/A. Each positive root of A-B is isolated in a rational interval [l,u].
A, B, A', B' increase in x, so their values at l and u bound S and L at the root."""
from itertools import product
from fractions import Fraction as F
import sympy as sp
from families import parse,gated
X=sp.Symbol('x')
def layouts(n,pre=(),seen=1):
    """destination list (conc, tail, conc, tail, ...), units numbered in order of first appearance from the feed 0; -1 = C, -2 = T"""
    if len(pre)==2*n:
        if seen==n: yield pre
        return
    if len(pre)>=2*seen: return
    for d in range(-2,min(n,seen+1)): yield from layouts(n,pre+(d,),max(seen,d+1))
def forests(d,f=0):
    """a[k], b[k]: choices of one outlet per unit without a cycle, k concentrate outlets, that take the feed to C, T"""
    n=len(d)//2; a=[0]*(n+1); b=[0]*(n+1)
    for ch in product((0,1),repeat=n):          # 1 = concentrate outlet
        nx=[d[2*i+1-ch[i]] for i in range(n)]; end=list(range(n))
        for _ in range(n): end=[nx[e] if e>=0 else e for e in end]
        if max(end)<0: (a if end[f]==-1 else b)[sum(ch)]+=1
    return tuple(a),tuple(b)
val=lambda c,x:sum(v*x**i for i,v in enumerate(c))
der=lambda c,x:sum(i*v*x**(i-1) for i,v in enumerate(c) if i)
def roots(a,b,eps):
    for (l,u),_ in sp.Poly([v-w for v,w in zip(a,b)][::-1],X).intervals(eps=eps):
        l,u=F(int(l.p),int(l.q)),F(int(u.p),int(u.q))
        if u>0:
            assert l>0; yield l,u
if __name__=="__main__":
    for n in range(1,5):
        keys={forests(d) for d in layouts(n)}; top=F(0)
        for a,b in keys:
            if not any(a) or not any(b) or a==b: continue      # R undefined, R = 0 or 1, or R = 1/2 for every P (slope 0)
            for l,u in roots(a,b,sp.Rational(1,10**12)):
                top=max(top,(1+u)**2*(der(a,u)-der(b,l))/(4*val(a,l)))
        assert top<=F(n+1,2),n
        print("N=%d: %d forest polynomials, S <= %.9f <= %.1f at every root"%(n,len(keys),top,(n+1)/2),flush=True)
    num={'C':-1,'T':-2}
    for name,rt,f in (("5",parse("1,2 3,0 0,4 C,0 2,T"),0),("6",parse("1,2 3,0 0,4 5,1 0,T C,1"),0),
                      ("8",parse("2,4 4,3 6,0 4,T 0,1 C,6 7,2 5,2"),0),("10",gated(4,3)[0],1)):
        n=len(rt); a,b=forests([num.get(y,y) for t in rt for y in t],f); best=None
        for l,u in roots(a,b,sp.Rational(1,10**9)):
            L=l*(der(a,l)-der(b,u))/val(a,u)
            if best is None or L>best[0]: best=(L,l,u)
        L,l,u=best; assert (val(a,l)-val(b,l))*(val(a,u)-val(b,u))<=0 and L>F(n+1,2)
        print("N=%s: a=%s b=%s root in [%s, %s], L >= %.6f > %.1f"%(name,a,b,l,u,L,(n+1)/2))
    print("ALL PASSED")
