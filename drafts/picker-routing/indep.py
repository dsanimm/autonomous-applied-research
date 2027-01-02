"""independent check: optimum length = travelling-salesman tour on shortest-path distances (Held-Karp);
no-double optimum = integer program with lazily added connectivity cuts"""
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from solver import *
rng=np.random.default_rng(11)
def graph(L,w,P,d):
    m=len(P);E=[];pts=[];Y=np.r_[0,np.cumsum(L)]
    for i in range(m):
        for r in range(len(L)):
            ch=[('v',i,r)]+[('p',i,r,x) for x in P[i][r]]+[('v',i,r+1)];xs=[0]+list(P[i][r])+[L[r]];pts+=ch[1:-1]
            E+=[(ch[k],ch[k+1],xs[k+1]-xs[k],(i,r)) for k in range(len(ch)-1)]
    for i in range(m-1):
        for r in range(len(L)+1):E.append((('v',i,r),('v',i+1,r),w,None))
    if d:pts.append(('v',)+tuple(d))
    return E,pts
def tsp(E,pts):
    V=sorted({x for e in E for x in e[:2]},key=str);ix={v:k for k,v in enumerate(V)};D=np.full((len(V),)*2,10**9)
    np.fill_diagonal(D,0)
    for a,b,c,_ in E:D[ix[a],ix[b]]=D[ix[b],ix[a]]=c
    for k in range(len(V)):D=np.minimum(D,D[:,k:k+1]+D[k:k+1])
    q=[ix[p] for p in pts];D=D[np.ix_(q,q)];n=len(q);f={(1,0):0}
    for S in range(1,1<<n,2):
        for j in range(n):
            if (S,j) in f:
                for k in range(n):
                    if not S>>k&1:
                        z=f[S,j]+D[j,k];key=(S|1<<k,k)
                        if z<f.get(key,10**9):f[key]=z
    return min(f[(1<<n)-1,j]+D[j,0] for j in range(n) if ((1<<n)-1,j) in f)
def ilp(E,pts,nodbl):
    V=sorted({x for e in E for x in e[:2]},key=str);n=len(E);nv=len(V);ix={v:k for k,v in enumerate(V)}
    c=np.r_[[e[2] for e in E],np.zeros(nv)];rows=[];lo=[];hi=[]
    for v in V:
        a=np.zeros(n+nv);a[[k for k,e in enumerate(E) if v in e[:2]]]=1;a[n+ix[v]]=-2;rows.append(a);lo.append(0);hi.append(0)
    for p in pts:a=np.zeros(n+nv);a[n+ix[p]]=1;rows.append(a);lo.append(1);hi.append(np.inf)
    ub=np.r_[np.full(n,2),np.full(nv,8)].astype(float);B=Bounds(0,ub)
    if nodbl:   # each subaisle: not all segments may have multiplicity 2 (binaries appended)
        segs={}
        for k,e in enumerate(E):
            if e[3] is not None:segs.setdefault(e[3],[]).append(k)
        ng=len(segs);extra=sum(map(len,segs.values()));N=n+nv+extra
        rows=[np.r_[a,np.zeros(extra)] for a in rows];c=np.r_[c,np.zeros(extra)];q=n+nv
        for s in segs.values():
            z=np.zeros(N)
            for k in s:
                a=np.zeros(N);a[k]=1;a[q]=1;rows.append(a);lo.append(0);hi.append(2);z[q]=1;q+=1   # z=1 -> x<=1
            rows.append(z);lo.append(1);hi.append(np.inf)
        B=Bounds(0,np.r_[ub,np.ones(extra)])
    while True:
        res=milp(c,constraints=LinearConstraint(np.array(rows),lo,hi),integrality=np.ones(len(c)),bounds=B);x=np.round(res.x[:n])
        par={v:v for v in V}
        def fd(a):
            while par[a]!=a:a=par[a]
            return a
        for k,e in enumerate(E):
            if x[k]:par[fd(e[0])]=fd(e[1])
        comps={fd(p) for p in pts}
        if len(comps)==1:return round(res.fun)
        for r in comps:
            a=np.zeros(len(c));a[[k for k,e in enumerate(E) if (fd(e[0])==r)!=(fd(e[1])==r)]]=1;rows.append(a);lo.append(2);hi.append(np.inf)
def main(n):
    dp=DP(4);I=[]
    while len(I)<20000:
        L=[int(rng.integers(3,8)),int(rng.integers(1,5)),int(rng.integers(3,8))];w=int(rng.integers(1,9));P=[[[] for _ in range(3)] for _ in range(3)]
        for _ in range(int(rng.integers(5,10))):
            i,r=rng.integers(3),rng.integers(3)
            if L[r]>1:
                x=int(rng.integers(1,L[r]))
                if x not in P[i][r]:P[i][r].append(x);P[i][r].sort()
        if any(P[0]) and any(P[2]):I.append((L,w,P,None if rng.random()<.6 else (int(rng.integers(3)),int(rng.integers(4)))))
    VC,W,dep=build(I);b=dp.solve(VC,W,dep);c=dp.solve(nodouble(VC),W,dep)//BIG;f=np.nonzero(b%BIG>0)[0];u=np.nonzero(b%BIG==0)[0]
    ch=list(f[:n//2])+list(u[:n-min(len(f),n//2)]);bad=0
    for k in ch:
        E,p=graph(*I[k]);bad+=(tsp(E,p)!=b[k]//BIG)+(ilp(E,p,False)!=b[k]//BIG)+(ilp(E,p,True)!=c[k])
    return len(ch),min(len(f),n//2),bad
if __name__=='__main__':print('independent check (instances, of which forced, mismatches):',main(300))
