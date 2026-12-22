"""Streams with a given miss log whose hidden hits are no more numerous and no deeper than those of the real stream."""
import sys,json,bisect
from core import lru_misses,remisses,bounds
def depths(r,C):
    """LRU depth of each access (1 = top); 0 for a miss"""
    q=[];S=set();out=[]
    for x in r:
        if x in S:
            p=q.index(x);del q[p];out.append(p+1)
        else:
            out.append(0);S.add(x)
            if len(q)==C: S.discard(q.pop())
        q.insert(0,x)
    return out
def exits(r,K):
    """for each i, first j>i such that r(i,j] holds K distinct items other than r[i] (an untouched item then leaves a size-K LRU cache)"""
    n=len(r);nx=[n]*n;l={}
    for i in range(n-1,-1,-1): nx[i]=l.get(r[i],n);l[r[i]]=i
    # distinct count of window (i,j]: number of k in it whose previous occurrence is <= i
    out=[n]*n;j=0;c=0;pv=[-1]*n
    for i in range(n):
        if nx[i]<n: pv[nx[i]]=i
    # generic item: K distinct of any kind in (i,j]
    for i in range(n):
        # window moves from (i-1,j] to (i,j]: r[i] leaves; it still counts if it recurs by j
        if i and i<=j and nx[i]>j: c-=1
        if j<i: j=i;c=0
        while c<K and j+1<n:
            j+=1
            if pv[j]<=i: c+=1
        out[i]=j if c>=K else n
    return out
def search(r,dep,C,D,high,w,X,Y):
    """Keep the real timetable. Each residency in the real stream is a role with a fixed exit time; at a real hit at depth p another
    resident at depth q (|p-q|<=w) may be hit instead, which shifts the roles of the names in between by one place. A move is allowed only
    if every name still leaves before it must miss again, and only if the depth budget so far allows it. So the log is always reproduced."""
    n=len(r);INF=4*n;nl=[INF]*n;ex=[INF]*n;l={}
    for i in range(n-1,-1,-1):
        if dep[i]==0: nl[i]=l.get(r[i],INF);l[r[i]]=i
    q=[];S={}
    for i in range(n):                                  # exit time of each real residency, by entry index
        x=r[i]
        if dep[i]==0:
            if len(q)==C: y=q.pop();ex[S.pop(y)]=i
            q.insert(0,x);S[x]=i
        else: del q[dep[i]-1];q.insert(0,x)
    Z=[0]*(n+1)                                         # an item evicted at e is still in the larger cache until about Z[e]
    for i in range(n):
        if X[i]<n: Z[X[i]]=max(Z[X[i]],Y[i] if Y[i]<n else INF)
    for e in range(1,n+1): Z[e]=max(Z[e],Z[e-1])
    span=max(1.0,sum(min(Y[i],n)-i for i in range(0,n,97))/len(range(0,n,97)))
    def val(t,e):
        if t==INF: return 0.0
        g=t-(Z[e] if e<=n else INF)
        if high: return 1.0 if g<=0 else (0.5*(1-g/span) if g<span else 0.0)
        return 1.0 if g>0 else (0.5*(1+g/span) if -g<span else 0.0)
    Q=[];T=[];E=[];slack=[0]*(C+2);out=[]
    for i in range(n):
        d=dep[i]
        if d==0:
            if len(Q)==C: Q.pop();T.pop();E.pop()
            Q.insert(0,r[i]);T.insert(0,nl[i]);E.insert(0,ex[i]);out.append(r[i]);continue
        p=d-1;ep=E[p];best=p;bs=1e-9
        acc=0.0                                          # deeper: names p..q-1 take the role one place below
        for k in range(p+1,min(len(Q),p+1+w)):
            if slack[k+1]<=0: break
            t=T[k-1];e=E[k]
            if t<=e: break
            acc+=val(t,e)-val(t,E[k-1])
            t=T[k]
            if t>ep:
                g=acc+val(t,ep)-val(t,e)
                if g>bs: bs=g;best=k
        acc=0.0                                          # shallower: names q+1..p take the role one place above
        for k in range(p-1,max(-1,p-1-w),-1):
            t=T[k+1];e=E[k]
            if t<=e: break
            acc+=val(t,e)-val(t,E[k+1])
            t=T[k]
            if t>ep:
                g=acc+val(t,ep)-val(t,e)
                if g>bs: bs=g;best=k
        if best>p:
            for j in range(p+2,best+2): slack[j]-=1
        elif best<p:
            for j in range(best+2,p+2): slack[j]+=1
        y=Q.pop(best);Q.insert(0,y);t=T.pop(best);T.insert(0,t);del E[p];E.insert(0,ep);out.append(y)
    return out
def check(out,r,dep,C,D,log):
    """independent replay: log reproduced, depth budget respected; returns re-misses at C+D"""
    pos,_=lru_misses(out,C);assert [out[p] for p in pos]==log
    a=[0]*(C+2);b=[0]*(C+2)
    for d in depths(out,C): a[d]+=d>0
    for d in dep: b[d]+=d>0
    sa=sb=0
    for j in range(C,0,-1): sa+=a[j];sb+=b[j];assert sa<=sb
    return remisses(out,pos,C+D)
def ceiling(log,dep,C,D):
    """proved: re-misses at C+D are at least this in the class (log-only replay minus the cheapest deficits the depth budget can pay)"""
    n=len(log);fw=[0]*(n+1);last={};de=[];miss=0
    def up(i,v):
        i+=1
        while i<=n: fw[i]+=v;i+=i&-i
    def s(i):
        c=0
        while i>0: c+=fw[i];i-=i&-i
        return c
    tot=0
    for i,x in enumerate(log):
        if x in last:
            g=tot-s(last[x]+1)
            if g>=C+D: de.append(g-(C+D)+1)
            up(last[x],-1);tot-=1
        up(i,1);tot+=1;last[x]=i
    mass=sum(d-1 for d in dep if d);k=0
    for v in sorted(de):
        if v>mass: break
        mass-=v;k+=1
    return len(de)-k
def config(r,C,D,grid):
    dep=depths(r,C);pos,_=lru_misses(r,C);log=[r[p] for p in pos];lo,hi,re,_=bounds(log,C,D);tr=remisses(r,pos,C+D)
    X=exits(r,C);Y=exits(r,C+D);res={}
    for high in (True,False):
        best=tr
        for w in grid:
            v=check(search(r,dep,C,D,high,w,X,Y),r,dep,C,D,log)
            res[f"{'hi' if high else 'lo'}_{w}"]=round(100*(re-v)/re,1);best=min(best,v) if high else max(best,v)
        res['high' if high else 'low']=best
    c=ceiling(log,dep,C,D)
    f=lambda z:None if z is None else re-z
    return dict(C=C,D=D,remiss=re,strue=re-tr,smin=re-hi,smax=re-lo,real_low=f(res.pop('low')),real_high=f(res.pop('high')),real_ceiling=min(re-lo,re-c),grid=res)
