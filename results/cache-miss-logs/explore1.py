# exact range of LRU_{C+D} re-misses over all hidden histories consistent with a miss log of LRU_C
import random,sys
from functools import lru_cache
def exact(m,C,D):
    # state: frozenset cache, tuple V (top first). dummies are negative
    states={(frozenset(range(-C,0)),tuple(range(-C-D,-C))):(0,0)}
    seen=set()
    for x in m:
        new={}
        for (S,V),(lo,hi) in states.items():
            if x in S: continue
            if x in V: c=0; W=tuple(v for v in V if v!=x)
            else: c=1; W=V[:-1]
            c = c if x in seen else 0
            assert x in seen or x not in V
            dd=[y for y in S if y<0]
            for y in [z for z in S if z>=0]+dd[:1]:
                k=(S-{y}|{x},(y,)+W)
                a=new.get(k)
                v=(lo+c,hi+c)
                new[k]=v if a is None else (min(a[0],v[0]),max(a[1],v[1]))
        states=new; seen.add(x)
    if not states: return None
    return min(v[0] for v in states.values()),max(v[1] for v in states.values())
def lru(m,K):
    st=[];c=0;seen=set()
    for x in m:
        if x in st: st.remove(x)
        elif x in seen: c+=1
        st.insert(0,x);del st[K:];seen.add(x)
    return c
def opt(m,K):
    n=len(m);S=set();c=0;seen=set()
    nx=lambda y,t: next((j for j in range(t+1,n) if m[j]==y),10**9)
    for t,x in enumerate(m):
        if x not in S:
            c+= x in seen
            if len(S)==K: S.remove(max(S,key=lambda y:nx(y,t)))
            S.add(x)
        seen.add(x)
    return c
def prot(m,C,D):
    # intervals: re-misses at t with log stack distance >= D+1; occupy a free slot from leave time to t
    K=D+1;st=[];leave={};iv=[];seen=set()
    for t,x in enumerate(m):
        if x in st: st.remove(x)
        elif x in seen: iv.append((leave[x],t))
        st.insert(0,x)
        if len(st)>K: leave[st.pop()]=t
        seen.add(x)
    # max # intervals [a,t) -- closed at t-1 -- with overlap<=C-1 : greedy
    act=[];n=len(iv);best=0
    iv.sort()
    import heapq
    k=C-1;cur=[]
    for a,b in iv:
        keep=[e for e in cur if e>a]; best+=len(cur)-len(keep); cur=keep+[b]
        if len(cur)>k: cur.remove(max(cur))
    best+=len(cur)
    return n-best
if __name__=="__main__":
    random.seed(1);bad=0;N=0;from collections import Counter;cn=Counter()
    for _ in range(3000):
        C=random.randint(1,4);D=random.randint(1,3);u=random.randint(3,8);n=random.randint(6,13)
        m=[random.randrange(u)]
        while len(m)<n:
            y=random.randrange(u)
            if y!=m[-1]: m.append(y)
        e=exact(m,C,D)
        o=(opt(m,C+D),prot(m,C,D),lru(m,D+1))
        cn['hi_ok']+= e[1]==o[2]; cn['prot_ok']+= e[0]==o[1]; cn['opt_ok']+= e[0]==o[0]; cn['prot<=']+= o[1]<=e[0];cn['width']+=e[1]-e[0]; N+=1
        if e[0]!=o[1] and bad<8: bad+=1; print(C,D,m,e,o)
    print(N,cn)
