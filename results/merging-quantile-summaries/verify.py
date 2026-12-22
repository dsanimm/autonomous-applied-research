"""Exact re-check. Part A: lower bound (GK01 run literally on both witness data sets). Part B: compactor
summary under random/left/balanced merge trees. Part C: Spark port. Integers and Fractions only in A and B."""
import random,json,bisect,sys,time
from fractions import Fraction as F
import gk01, compactor as cp, spark_port as sp
t0=time.time(); rnd=random.Random(7)
def need(b,msg):
    if not b: print("FAIL",msg); sys.exit(1)

# ---------- A
def leaf_stream(k,c,X,fill,l,extra):
    s=list(X)+[F(-10**6)+F(i)+F(l,10**4) for i in range(k)]
    for b in range(2,c):
        for j in range(k): s.append(fill[j][b-2])
    if extra: s.append(F(-2*10**6)+F(l,10**4))
    return s
def fillers(k,c,X,l,lo_cut,hi_cut):
    """c-2 values, descending, strictly inside (X[j-1],X[j]) and above lo_cut / below hi_cut when that cuts the gap"""
    out=[]
    for j in range(k):
        a=X[j-1] if j else F(-1); b=X[j]
        if lo_cut is not None and a<lo_cut<b: a=lo_cut
        if hi_cut is not None and a<hi_cut<b: b=hi_cut
        out.append([b-(b-a)*F(i+1,c)-F(l*10**4+j+1,10**9+7) for i in range(c-2)])
    return out
def check(k,M,c,delta=F(0),extra=False,maxblocks=10**9):
    n=M*(k*c+extra); E=(1+delta)*F(n,2*k)
    slack=2*M+1+delta*M*c+((1+delta)*F(M,k) if extra else 0)
    B=-((-slack)//(c-1)); B=int(B)
    X=[]
    order=[rnd.sample(range(M),M) for _ in range(k)]           # arbitrary interleaving inside clusters
    X=[[F(j*M+order[j][l]) for j in range(k)] for l in range(M)]
    allx=sorted(v for x in X for v in x); blocks=0
    for b in range(0,((k-1)*M//B)*B,B):
        if blocks>=maxblocks: break
        blk=set(allx[b:b+B]); u=allx[b-1] if b else F(-1,2); w=allx[b+B]
        st=[];rk=[]
        for lo_cut,hi_cut in ((u,None),(None,w)):
            leaves=[leaf_stream(k,c,X[l],fillers(k,c,X[l],l,lo_cut,hi_cut),l,extra) for l in range(M)]
            S=[gk01.run(s,k) for s in leaves]
            need(all(nn==k*c+extra for _,nn in S),"n"); st.append([s for s,_ in S])
            D=sorted(v for s in leaves for v in s); need(len(set(D))==n,"distinct"); rk.append(D)
        need(st[0]==st[1],"leaf summaries differ")
        for l in range(M):
            need([t for t in st[0][l] if t[0]>=0]==[[x,c-1,0] for x in X[l]],"leaf state")
        stored=[t[0] for s in st[0] for t in s]
        lo=max(bisect.bisect_right(rk[0],v) for v in stored if v<=u) if any(v<=u for v in stored) else 0
        lo=max(lo,0); r=int(lo+E//1+1); need(1<=r<=n,"r")
        for v in stored:
            if v in blk: continue
            bad=[abs(bisect.bisect_right(D,v)-r)>E for D in rk]
            need(any(bad),("another answer survives",k,M,c,v))
        blocks+=1
    return blocks,B,n
tot=0
for k,M,c,kw in [(2,1,4,{}),(2,2,6,{}),(3,2,6,{}),(3,3,8,{}),(5,4,10,{}),(4,6,14,{}),(8,5,12,{}),
                 (3,3,3,{}),(4,7,5,{}),(5,6,4,{}),(3,9,7,{}),(4,5,9,dict(delta=F(1,5))),(5,4,12,dict(delta=F(1,10))),
                 (3,3,11,dict(extra=True)),(5,2,8,dict(extra=True))]:
    b,B,n=check(k,M,c,maxblocks=12,**kw); tot+=b
    print(f"A k={k} M={M} c={c} {kw}: n={n}, block B={B}, {b} blocks forced",flush=True)
print("A ok",tot,"witness pairs",round(time.time()-t0,1),"s")

# ---------- B
def sizebound(n,q):
    H=0
    while H+1<200 and 2**(H)*(H+1)*(H+2)*q<=n: H+=1
    return F((H+1)*(H+2)*(H+3)*q,3),H
def testB(vals,q,plan):
    pool=[]
    i=0
    while i<len(vals):
        m=plan["leaf"](); pool.append((cp.settle(cp.S(vals[i:i+m]),q))); i+=m
    peak=0
    while len(pool)>1:
        a,b=plan["pick"](len(pool)); y=pool.pop(max(a,b)); x=pool.pop(min(a,b)); z=cp.merge(x,y,q)
        need(cp.size(z)<=sizebound(z.n,q)[0],"size bound"); peak=max(peak,cp.size(z)); pool.insert(min(a,b),z)
    s=pool[0]; n=len(vals); need(s.n==n and sum(w for _,w in cp.weighted(s))==n,"mass")
    D=sorted(vals); W=cp.weighted(s); worst=0; est=0; prev=0
    # answer for r in (prev,est] is v; its rank must be within eps*n of both ends
    for v,w in W:
        est+=w; R=bisect.bisect_right(D,v); worst=max(worst,abs(R-(prev+1)),abs(R-est)); prev=est
    need(worst*q<=n,"rank error"); return cp.size(s),peak,F(worst,n)
N=20000
for q in (4,10,25):
    for name,pick in (("random",lambda L:rnd.sample(range(L),2)),("left",lambda L:(0,1)),("small-first",lambda L:(L-1,L-2))):
        for lf,lfn in ((lambda:1,"1"),(lambda:rnd.randint(1,300),"1..300")):
            if lfn=="1" and name=="random": vs=list(range(4000))
            else: vs=list(range(N))
            for ordr in ("shuffled","zigzag"):
                v=vs[:]
                if ordr=="shuffled": rnd.shuffle(v)
                else: v=[v[(i*7919)%len(v)] for i in range(len(v))]
                if len(set(v))!=len(v): continue
                sz,pk,e=testB(v,q,dict(leaf=lf,pick=pick))
        print(f"B eps=1/{q} {name}: final {sz}, bound {float(sizebound(len(v),q)[0]):.0f}, err*1/eps={float(e*q):.3f}",flush=True)
print("B ok",round(time.time()-t0,1),"s")

# ---------- C
P=[[rnd.random() for _ in range(1000)] for _ in range(60)]
L=[sp.build(p,.01) for p in P]; a=L[0]
for b in L[1:]: a=sp.merge(a,b)
H=[sp.build(p,.005) for p in P]; h=sp.QS(.01,H[0].sampled,H[0].count)
for b in H[1:]: h=sp.merge(h,b)
tot=sum(len(x.sampled) for x in L); print("C parts sum",tot,"Spark fold",len(a.sampled),"half-eps parts",len(h.sampled))
need(len(a.sampled)>=.9*tot and len(h.sampled)<300,"C")
need(max(g+d for _,g,d in h.sampled)<=2*.01*h.count,"C invariant")
R=[json.loads(x) for x in open("heldout.jsonl")]
for r in R:
    if r["set"][0]=="H": need(r["spark_fold"]>=.9*r["sum_leaves"] and r["half_eps_fold"]<3/r["eps"] and r["half_eps_maxerr"]<=r["eps"],r["set"])
print("ALL OK",round(time.time()-t0,1),"s")
