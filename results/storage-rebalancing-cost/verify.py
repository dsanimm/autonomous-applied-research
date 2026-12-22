"""Re-checks claim.md. Needs numpy, scipy and data/maps. Exits nonzero on failure."""
import itertools as it, os, struct, sys, math
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
os.chdir(os.path.dirname(os.path.abspath(__file__)))
def fair(w,k):                                   # exact water-filling
    w=[F(x) for x in w]; cap=set()
    while True:
        L=(k-len(cap))/sum(x for i,x in enumerate(w) if i not in cap) if len(cap)<len(w) else F(0)
        new={i for i,x in enumerate(w) if i not in cap and L*x>1}
        if not new: return [F(1) if i in cap else L*x for i,x in enumerate(w)]
        cap|=new
def drop(w,x): return [v for i,v in enumerate(w) if i!=x]
def loads(D,n): return [sum(p for S,p in D.items() if i in S) for i in range(n)]
# ---------- 1. explicit placements, exact rationals
def add(D,S,p):
    if p: D[S]=D.get(S,F(0))+p
def finish(E,w,x,k):                             # E: dict (S,S')->prob ; returns extra, checks fairness
    n=len(w); A=[i for i in range(n) if i!=x]; q=dict(zip(A,fair(drop(w,x),k)))
    l={i:F(0) for i in range(n)}; mv=F(0); lost=F(0)
    for (S,T),p in E.items():
        assert len(T)==k and x not in T and p>=0
        for i in T: l[i]+=p
        mv+=p*len(T-S); lost+=p*(x in S)
    assert all(l[i]==q[i] for i in A); return mv-lost,lost
def thm2(k,m):
    H=range(k-1); Lt=range(k-1,k-1+m); w=[m-1]*(k-1)+[1]*m; W=sum(w); D={}
    for l in Lt: add(D,frozenset(H)|{l},(1-F(k-1,W))/m)
    pr=list(it.combinations(Lt,2))
    for h in H:
        for a in pr: add(D,frozenset(H)-{h}|set(a),F(1,W)/len(pr))
    assert loads(D,len(w))==fair(w,k) and sum(D.values())==1
    for x in Lt:
        E={}
        for S,p in D.items():
            miss=set(H)-S
            if not miss:
                if x in S:
                    for l in Lt:
                        if l!=x: add(E,(S,S-{x}|{l}),p/(m-1))
                else: add(E,(S,S),p)
            elif x in S: add(E,(S,S-{x}|miss),p)
            else:
                for l in S-set(H): add(E,(S,S-{l}|miss),p/2)
        e,lost=finish(E,w,x,k); assert e/lost==F((k-1)*(m-2),k*m),(k,m,e/lost)
def thm3(n,k,r):
    w=[F(r)]+[F(1)]*(n-1); p=fair(w,k)[0]; q=fair(w[:-1],k)[0]; D={}
    a=list(it.combinations(range(1,n),k-1)); b=list(it.combinations(range(1,n),k))
    for s in a: add(D,frozenset(s)|{0},p/len(a))
    for s in b: add(D,frozenset(s),(1-p)/len(b))
    assert loads(D,n)==fair(w,k); c=(1-p)*F(k,n-1); e=max(F(0),q-p-c)
    for x in range(n):
        E={}
        for S,pp in D.items():
            free=[y for y in range(1,n) if y!=x and y not in S]
            def refill(P): 
                for y in free: add(E,(S,S-{x}|{y}),P/len(free))
            if x in S and (0 in S): refill(pp)
            elif x in S:
                th=F(0) if c==0 else min(F(1),(q-p)/c); add(E,(S,S-{x}|{0}),pp*th)
                if th<1: refill(pp*(1-th))
            elif 0 in S or x==0 or e==0: add(E,(S,S),pp)
            else:
                g=e/((1-p)-c); add(E,(S,S),pp*(1-g))
                for y in S: add(E,(S,S-{y}|{0}),pp*g/k)
        ex,_=finish(E,w,x,k); assert ex==(e if x else 0),(n,k,r,x,ex,e)
    # threshold in exact arithmetic: r>r* iff quadratic>0
    quad=(k-1)*F(r)**2+(k-1)*(n-2)*F(r)-(n-1)*(n-2)
    assert (e>0)==(quad>0 and F(r)<F(n-1,k-1)); return e
# ---------- 2. independent lower bound: LP over ALL placements and ALL re-placements (floating point)
def lp(w,k,X=None):
    n=len(w); Ss=list(it.combinations(range(n),k)); m=len(Ss); X=range(n) if X is None else X
    R=[];C=[];V=[];cost=[0]*m;b=[float(v) for v in fair(w,k)]
    for j,S in enumerate(Ss):
        for i in S: R.append(i);C.append(j);V.append(1)
    row=n;col=m
    for x in X:
        A=[i for i in range(n) if i!=x];T=list(it.combinations(A,k));r0=row;r1=row+m;row+=m+n-1
        b+=[0]*m+[float(v) for v in fair(drop(w,x),k)]
        for j,S in enumerate(Ss):
            R.append(r0+j);C.append(j);V.append(-1)
            for t in T:
                R.append(r0+j);C.append(col);V.append(1)
                for i in t: R.append(r1+A.index(i));C.append(col);V.append(1)
                cost.append(len(set(t)-set(S))-(x in S)); col+=1
    s=linprog(cost,A_eq=coo_matrix((V,(R,C)),shape=(row,col)).tocsr(),b_eq=b,method='highs'); assert s.status==0; return s.fun
def bound(w,k):                                  # Theorem 1, best T of the heaviest nodes
    w=sorted(w,reverse=True); n=len(w); p=fair(w,k); Q=[fair(drop(w,x),k) for x in range(n)]; o=F(-99)
    for t in range(1,k+1):
        M=sum(1-v for v in p[:t]); o=max(o,sum(sum(Q[x][:t])-sum(p[:t]) for x in range(t,n))-(k-t)*min(F(1),M)-M)
    return o
# ---------- 3. slack: smallest overload factor with no extra movement
def slack(w,k):
    n=len(w);Ss=list(it.combinations(range(n),k));m=len(Ss);p=fair(w,k)
    R=[];C=[];V=[];ub=[];r=0;er=1;ER=[0]*m;EC=list(range(1,m+1));EV=[1]*m;eb=[1];col=m+1
    for i in range(n):
        R.append(r);C.append(0);V.append(-float(p[i]));ub.append(0)
        for j,S in enumerate(Ss):
            if i in S:R.append(r);C.append(1+j);V.append(1)
        r+=1
    for x in range(n):
        A=[i for i in range(n) if i!=x];q=fair(drop(w,x),k);ro={i:r+a for a,i in enumerate(A)};r+=n-1
        for i,v in zip(A,q): R.append(ro[i]);C.append(0);V.append(-float(v));ub.append(0)
        for j,S in enumerate(Ss):
            for i in S:
                if i!=x:R.append(ro[i]);C.append(1+j);V.append(1)
            if x in S:
                ER.append(er);EC.append(1+j);EV.append(-1);eb.append(0)
                for y in A:
                    if y not in S:
                        ER.append(er);EC.append(col);EV.append(1);R.append(ro[y]);C.append(col);V.append(1);col+=1
                er+=1
    c=np.zeros(col);c[0]=1
    s=linprog(c,A_ub=coo_matrix((V,(R,C)),shape=(r,col)).tocsr(),b_ub=ub,A_eq=coo_matrix((EV,(ER,EC)),shape=(er,col)).tocsr(),b_eq=eb,method='highs'); assert s.status==0; return s.fun
if __name__=='__main__':
    for k in (2,3,4,5):
        for m in (3,4,5,7): thm2(k,m)
    print('Thm 2 construction exact: ok')
    cnt=0
    for k in (2,3,4):
        for n in range(k+2,k+5):
            rs=(-(n-2)+math.sqrt((n-2)**2+4*(n-1)*(n-2)/(k-1)))/2; g=F(rs).limit_denominator(10**6)
            for r in [F(1,5),F(1),g-F(1,1000),g+F(1,1000),F(n-2,k-1),(F(n-2,k-1)+F(n-1,k-1))/2,F(n-1,k-1)-F(1,1000),F(n-1,k-1),F(n,1)]:
                thm3(n,k,r); cnt+=1
    print('Thm 3 construction and threshold exact:',cnt,'cases ok')
    for k,m in [(2,3),(2,4),(2,5),(3,3),(3,4),(4,3)]:
        w=[m-1]*(k-1)+[1]*m; W=sum(w); v=lp(w,k,range(k-1,k-1+m)); t=(k-1)*(m-2)/W; assert abs(v-t)<1e-8,(k,m,v,t)
    print('Thm 2 LP optimum = bound: ok')
    for n,k in [(4,2),(5,2),(5,3),(6,3),(6,4)]:
        for r in (F(1,2),F(6,5),F(7,5),F(3,2),F(2),F(5,2),F(7,2)):
            assert abs(lp([r]+[1]*(n-1),k)-(n-1)*float(thm3(n,k,r)))<1e-8,(n,k,r)
    print('Thm 3 LP optimum = formula: ok')
    rng=np.random.default_rng(5); pos=0
    for n,k in [(4,2),(5,2),(5,3)]:
        for _ in range(40):
            w=[int(v) for v in rng.integers(1,10,n)]; b=float(bound(w,k)); v=lp(w,k); pos+=v>1e-8; assert v>=b-1e-8,(w,k,v,b)
    print('Thm 1 never exceeds LP on 120 random fleets; LP positive on',pos)
    v=lp([4,4,3,2,1],3); print('racks 4,4,3,2,1 x3: extra/lost over all removals =',round(v/3,4)); assert abs(v/3-0.04396)<1e-4
    e=thm3(5,3,F(3,2)); assert e/F(6,11)==F(1,12)
    s=[slack(w,k) for w,k in [([2,1,1,1],2),([3,2,2,2,2],3),([4,4,3,2,1],3)]]; print('slack factors',np.round(s,4)); assert abs(s[0]-20/19)<1e-8
    sys.path.insert(0,'scratch'); from maps import decode,under
    hit=0;seen=set()
    for f in ('beesly','e','f','flax','g','gabe','gabe2'):
        B,rules,_=decode('data/maps/'+f)
        for rs,rt,mn,mx,st in rules:
            for a in range(len(st)-1):
                if st[a][0]!=1 or st[a][1]>=0: continue
                j=next((j for j in range(a+1,len(st)) if st[j][0] in(2,3,4,6,7)),None)
                if j is None or st[j][0]==4: continue
                w=tuple(sorted((round(v*65536) for v in under(B,st[a][1],st[j][2]).values()),reverse=True))
                for k in (2,3):
                    if len(w)>=k+2 and (w,k) not in seen: seen.add((w,k)); hit+=bound(w,k)>0
    print('held-out public Ceph maps:',len({w for w,_ in seen}),'distinct pick sets,',len(seen),'(set,k) cases, bound positive in',hit); assert hit==0
    print('ALL OK')
