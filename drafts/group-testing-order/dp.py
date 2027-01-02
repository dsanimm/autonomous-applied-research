"""Full nested-procedure dynamic programme (free order) and pair-only programme.
q: list of Fractions/floats (probability good). Sets are bitmasks."""
from fractions import Fraction as Fr
def submasks(m):
    s=m
    while s: yield s; s=(s-1)&m
def full(q):
    """E[S]: optimum over every nested procedure; first[S]: list of optimal first groups.
    G[(D,B)] = P(D contaminated) * optimal remaining tests given D contaminated, B binomial."""
    n=len(q); one=q[0]/q[0]; Q=[one]*(1<<n)
    for m in range(1,1<<n):
        i=(m&-m).bit_length()-1; Q[m]=Q[m&(m-1)]*q[i]
    E=[0*one]*(1<<n); first=[None]*(1<<n); G={}
    masks=sorted(range(1,1<<n),key=lambda m:bin(m).count('1'))
    # G(D,B) uses E on fewer units and G(D1,B+D-D1) with same union, smaller D1
    for U in masks:
        for D in sorted(submasks(U),key=lambda m:bin(m).count('1')):
            B=U^D
            if D&(D-1)==0: G[D,B]=(one-Q[D])*E[B]; continue
            best=None; D1=(D-1)&D
            while D1:
                R=D^D1
                c=G[D1,B|R]+Q[D1]*G[R,B]
                if best is None or c<best: best=c
                D1=(D1-1)&D
            G[D,B]=best+(one-Q[D])
        c={A:one+Q[A]*E[U^A]+G[A,U^A] for A in submasks(U)}
        E[U]=min(c.values()); first[U]=[A for A in c if c[A]==E[U]]
    return E,first,G
def pairs(q):
    """E over generalized pairwise procedures (all orders); best first pairs."""
    n=len(q); one=q[0]/q[0]; E=[0*one]*(1<<n); first=[None]*(1<<n)
    for U in range(1,1<<n):
        idx=[i for i in range(n) if U>>i&1]
        if len(idx)==1: E[U]=one; first[U]=[tuple(idx)]; continue
        c={}
        for x in range(len(idx)):
            for y in range(x+1,len(idx)):
                a,b=idx[x],idx[y]
                if q[a]<q[b]: a,b=b,a
                c[a,b]=2*one-q[a]*q[b]+q[a]*E[U&~(1<<a)&~(1<<b)]+(one-q[a])*E[U&~(1<<a)]
        E[U]=min(c.values()); first[U]=[k for k in c if c[k]==E[U]]
    return E,first
