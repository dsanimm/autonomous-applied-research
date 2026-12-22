"""Deterministic comparison-based fully mergeable quantile summary (no knowledge of n).
Level h holds items of weight 2^h, capacity k_h = smallest even integer >= (h+1)(h+2)/eps, eps=1/q."""
def cap(h,q):
    k=(h+1)*(h+2)*q; return k+(k&1)
class S:
    __slots__=("lev","n")
    def __init__(s,items=()): s.lev=[list(items)]; s.n=len(s.lev[0])
def settle(s,q):
    h=0
    while h<len(s.lev):
        if len(s.lev[h])>=cap(h,q):
            b=sorted(s.lev[h]); e=len(b)&~1
            if h+1==len(s.lev): s.lev.append([])
            s.lev[h+1]+=b[1:e:2]; s.lev[h]=b[e:]
        h+=1
    return s
def merge(a,b,q):
    r=S(); L=max(len(a.lev),len(b.lev))
    r.lev=[(a.lev[h] if h<len(a.lev) else [])+(b.lev[h] if h<len(b.lev) else []) for h in range(L)]
    r.n=a.n+b.n; return settle(r,q)
def size(s): return sum(map(len,s.lev))
def weighted(s): return sorted((v,1<<h) for h,l in enumerate(s.lev) for v in l)
