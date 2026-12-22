"""Range of re-misses of an LRU cache with C+D entries, given only the miss log of an LRU cache with C entries."""
from collections import OrderedDict
import heapq
def lru_misses(reqs,K):
    """returns (miss positions, evicted item per miss or None)"""
    q=OrderedDict();pos=[];ev=[]
    for i,x in enumerate(reqs):
        if x in q: q.move_to_end(x)
        else:
            q[x]=1; pos.append(i); ev.append(q.popitem(last=False)[0] if len(q)>K else None)
    return pos,ev
def intervals(log,D):
    """re-misses of log in LRU of size D+1: (time item left that cache, time of re-miss)"""
    K=D+1;q=OrderedDict();leave={};iv=[];re=0
    for t,x in enumerate(log):
        if x in q: q.move_to_end(x);re+=1
        else:
            if x in leave: iv.append((leave.pop(x),t));re+=1
            q[x]=1
            if len(q)>K: leave[q.popitem(last=False)[0]]=t
    return iv,re
def pack(iv,k):
    """maximum subset of half-open intervals [a,t) with overlap <= k (drop latest-ending); returns chosen"""
    if k<=0: return []
    done=[];act=[];ends=[];dropped=set()   # act: max-heap by end; ends: min-heap
    n=0
    for i,(a,t) in enumerate(sorted(iv)):
        while ends and ends[0][0]<=a:
            _,j=heapq.heappop(ends)
            if j not in dropped: n-=1
        heapq.heappush(ends,(t,i));heapq.heappush(act,(-t,i));n+=1
        if n>k:
            _,j=heapq.heappop(act);dropped.add(j);n-=1
    s=sorted(iv);return [s[i] for i in range(len(s)) if i not in dropped]
def bounds(log,C,D):
    iv,re=intervals(log,D); J=pack(iv,C-1)
    return len(iv)-len(J),len(iv),re,J
def curve_from_evictions(log,ev,D):
    """exact re-misses at C+D from fetch/evict pairs"""
    V=OrderedDict();seen=set();c=0
    for x,y in zip(log,ev):
        if x in V: del V[x]
        elif x in seen: c+=1
        seen.add(x)
        if y is not None:
            V[y]=1
            if len(V)>D: V.popitem(last=False)
    return c
def remisses(reqs,logpos,K):
    """re-misses at size K, counted over positions in the size-C log whose item already appeared in the log"""
    big=set(lru_misses(reqs,K)[0]);seen=set();c=0
    for p in logpos:
        x=reqs[p]
        if x in seen: c+= p in big
        seen.add(x)
    return c
def witness(log,C,D,low):
    """explicit request stream whose LRU_C miss log is `log` and whose LRU_{C+D} re-misses hit the low/high end.
    Starts from a warm cache filled by C+D private items (ids <0). Returns stream (prefix included), prefix length."""
    n=len(log); J=set()
    f={};heldt=set()
    if low:
        J={t for _,t in bounds(log,C,D)[3]}
        # f[e]=t : item of re-miss t is evicted at e = 1 + last position of (D+1)-th most recent distinct item
        q=OrderedDict() ; last={}
        # keep the D+1 most recent distinct items in order
        for t,x in enumerate(log):
            if t in J:
                b=next(iter(q)); e=last[b]+1; assert len(q)==D+1 and e not in f; f[e]=t
            if x in q: q.move_to_end(x)
            else:
                q[x]=1
                if len(q)>D+1: q.popitem(last=False)
            last[x]=t
    nxt=[None]*n;l={}
    for t in range(n-1,-1,-1): nxt[t]=l.get(log[t]);l[log[t]]=t
    # short visits: next use while still among D+1 most recent distinct items
    ivt={t for _,t in intervals(log,D)[0]}
    pre=[-(i+1) for i in range(C+D)]
    out=list(pre); S=OrderedDict((x,None) for x in pre[-C:])   # recency order; value = visit index
    free=OrderedDict((x,1) for x in S)                           # items not held for J
    prev=None
    for e in range(n):
        if e in f: v=log[f[e]]
        elif not low: v=log[e-1] if (e and C>=1) else next(iter(S))
        else:
            v=None
            if e:
                s=e-1;t=nxt[s]
                if t is not None and t not in ivt: v=log[s]
            if v is None: v=next(iter(free))
        # hidden hits: touch everything less recent than v
        while next(iter(S))!=v:
            y=next(iter(S));out.append(y);S.move_to_end(y)
        assert log[e] not in S,("infeasible",e)
        del S[v]; free.pop(v,None)
        out.append(log[e]);S[log[e]]=e
        if nxt[e] not in J or nxt[e] is None: free[log[e]]=1
    return out,len(pre)
