"""Explicit request streams with a given miss log AND a given number of hits H, pushed toward either end of the range.
Hits are spent in batches: every B misses the cache is re-ordered so the wanted victims sit at the cold end."""
from core import *
INF=10**12
def stream(log,C,D,low,B,H):
    n=len(log);nxt=[INF]*n;l={}
    for t in range(n-1,-1,-1): nxt[t]=l.get(log[t],INF);l[log[t]]=t
    pre=[-(i+1) for i in range(C+D)]
    out=[];S=OrderedDict((x,INF) for x in pre[-C:]);used=0;since=0
    def reorder(e):
        nonlocal used
        want=(lambda t:t-e<=D) if low else (lambda t:t<INF)
        items=list(S.items());last=-1
        for i,(x,t) in enumerate(items):
            if want(t): last=i
        for x,t in items[:last]:
            if not want(t): out.append(x);S.move_to_end(x);used+=1
    for e in range(n):
        since+=1
        if since>=B: reorder(e);since=0
        nx=log[e+1] if e+1<n else None
        if nx in S:
            if next(iter(S))!=nx: reorder(e);since=0
            while next(iter(S))!=nx:
                y=next(iter(S));out.append(y);S.move_to_end(y);used+=1
        if used>H: return None,None,used
        del S[next(iter(S))];out.append(log[e]);S[log[e]]=nxt[e]
    return pre,out+[log[-1]]*(H-used),used
def verified(log,C,D,H,low,frac=(0.02,0.05,0.1,0.2,0.35,0.5,1,2,1e9)):
    """smallest batch size that respects H; the stream is then replayed through a plain LRU simulator"""
    for f in frac:
        pre,out,used=stream(log,C,D,low,max(1,int(f*C)) if f<1e9 else 10**9,H)
        if out is None: continue
        w=pre+out;p=len(pre);pos,_=lru_misses(w,C);k=sum(1 for q in pos if q<p)
        assert [w[q] for q in pos[k:]]==log and len(out)==len(log)+H
        return remisses(w,pos[k:],C+D),f
    return None,None
