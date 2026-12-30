"""Exact / float Brewer design and negative-association checks (bitmask samples)."""
from fractions import Fraction as F
from itertools import combinations
def design(pi, n):
    """dict mask->prob. pi sums to n; entries may equal 1 only through the ordinary limit (then drawn first)."""
    N=len(pi); cur={0:1 if not isinstance(pi[0],float) else 1.0}
    for r in range(n):
        m=n-r; nxt={}
        for M,p in cur.items():
            S=n-sum(pi[l] for l in range(N) if M>>l&1)
            R=[k for k in range(N) if not M>>k&1]
            one=[k for k in R if S-m*pi[k]==0]
            if one: w={one[0]:1}
            else: w={k:pi[k]*(S-pi[k])/(S-m*pi[k]) for k in R}
            T=sum(w.values())
            for k,x in w.items():
                nxt[M|1<<k]=nxt.get(M|1<<k,0)+p*x/T
        cur=nxt
    return cur
def upsets(elems):
    """all up-sets of 2^elems, as sets of masks (excluding trivial)."""
    subs=[0]
    for e in elems: subs+= [s|1<<e for s in subs]
    subs.sort(key=lambda s:-bin(s).count('1'))
    res=[frozenset()]
    for s in subs:
        sup=[s|1<<e for e in elems if not s>>e&1]
        res+=[u|{s} for u in res if all(t in u for t in sup)]
    return [u for u in res if u and len(u)<len(subs)]
def worst(pi,n,D=None):
    """max covariance over all splits and increasing event pairs."""
    N=len(pi); D=D or design(pi,n); best=None
    for a in range(1,N//2+1):
        for A in combinations(range(N),a):
            Am=sum(1<<i for i in A); B=[i for i in range(N) if i not in A]
            yield A,Am,B,D
