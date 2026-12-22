"""Independent re-check of the claim (about a minute, one thread). Exit code 1 on any failure.
 A. interval lemma on every small interval system and on random larger ones
 B. NF <= 2*OPT against exhaustive unrestricted optimum (all covers, overlaps allowed):
    decreasing weights, LSM keys/tombstones/expiry, tombstones dropped at full merges; K-component and Min-Sum
 C. K=2 insert/delete family: OPT = m, newest-first = age-contiguous = 2m-1 (exhaustive)
 D. K=3,4 family: explicit schedule <= m(1+eta), newest-first DP >= 2m-1
 E. Min-Sum counterexample 9 vs 10 and the 4/3 family
"""
import itertools as it, random, sys, time
EPS=1e-9; INF=float('inf')
def need(c,msg):
    if not c: print('FAIL',msg); sys.exit(1)

# ---------- A: lemma ----------
def schedule(d):
    """d[t] > t is the death time (INF = never). Returns s[t]: at t, build batches s[t]..t."""
    n=len(d); s=list(range(n))
    for a in range(n-2,-1,-1):              # add the oldest batch a to a schedule for a+1..n-1
        if d[a]==INF: continue
        low=[t for t in range(a+1,n) if s[t]==a+1]
        early=[t for t in low if t<d[a]]
        r=early[-1] if early else low[0]
        for t in low:
            if t>=r: s[t]=a
    return s
def check_lemma(d):
    n=len(d); s=schedule(d); st=[]; rew=[0]*n
    for t in range(n):
        while st and st[-1]>s[t]: st.pop()
        if st and st[-1]==s[t]: pass
        else:
            need(s[t]==t,'not newest-first'); st.append(t)
        need(len(st)<=sum(d[j]>t for j in range(t+1)),('too many components',d))
        for j in range(s[t],t):
            if d[j]>t: rew[j]+=1
    need(all(rew[j]<=(d[j]!=INF) for j in range(n)),('rewritten twice',d))
def partA():
    c=0
    for n in range(1,8):
        for d in it.product(*[list(range(t+1,n))+[INF] for t in range(n)]): check_lemma(d); c+=1
    for _ in range(20000):
        n=random.randint(8,40); check_lemma([random.choice([INF,random.randint(t+1,n+3)]) for t in range(n)]); c+=1
    print('A ok: interval systems checked',c)

# ---------- B: brute force ----------
def families(t,K):
    full=(1<<t)-1; subs=range(1,full+1); out=[]
    for k in range(1,K+1):
        for f in it.combinations(subs,k):
            u=0
            for x in f: u|=x
            if u==full: out.append(frozenset(f))
    return out
FAM={}
def brute(n,K,cost,q):
    """exact optimum over all covers with at most K components, q = price per component per step"""
    prev={frozenset():0.0}
    for t in range(1,n+1):
        if (t,K) not in FAM: FAM[t,K]=families(t,K)
        cur={}; c=[0]+[cost(t,S) for S in range(1,1<<t)]
        # drop old components to a kept subset first, then pay only for new ones
        kept={}
        for O,v in prev.items():
            o=list(O)
            for r in range(len(o)+1):
                for sub in it.combinations(o,r):
                    f=frozenset(sub)
                    if v<kept.get(f,INF): kept[f]=v
        for F in FAM[t,K]:
            b=INF; f=list(F)
            for r in range(len(f)+1):
                for sub in it.combinations(f,r):
                    v=kept.get(frozenset(sub))
                    if v is not None:
                        v+=sum(c[x] for x in f if x not in sub)
                        if v<b: b=v
            if b<INF: cur[F]=b+q*len(F)
        prev=cur
    return min(prev.values())
def newest(n,K,cost,q):
    """exact newest-first optimum by enumeration of stacks"""
    prev={():0.0}
    for t in range(1,n+1):
        cur={}
        for st,v in prev.items():
            for i in range(len(st)+1):
                a=st[i] if i<len(st) else t       # merge everything from start a
                new=st[:i]+(a,)
                if len(new)>K: continue
                S=((1<<t)-1)^((1<<(a-1))-1)
                w=v+cost(t,S)+q*len(new)
                if w<cur.get(new,INF): cur[new]=w
        prev=cur
    return min(prev.values())
def rand_cost(kind,n):
    W=lambda: random.choice([0,0,1,1,1,2,3,5,random.random()])
    if kind=='dec':
        w=[[0]*(n+1) for _ in range(n+1)]
        for x in range(1,n+1):
            v=W()
            for t in range(x,n+1):
                w[t][x]=v
                if random.random()<.35: v*=random.choice([0,0,.5])
        return lambda t,S: sum(w[t][x] for x in range(1,t+1) if S>>(x-1)&1)
    keys=[random.randint(1,max(2,n-2)) for _ in range(n+1)]; w=[W() for _ in range(n+1)]
    tomb=[random.random()<.35 for _ in range(n+1)]
    exp=[random.choice([99,random.randint(1,n)]) for _ in range(n+1)]; tw=[random.choice([0,min(.1,w[x])]) for x in range(n+1)]
    for x in range(1,n+1):
        if tomb[x]: w[x]=tw[x]
    drop=(kind=='gen')
    def cost(t,S):
        seen=set(); c=0
        for x in range(t,0,-1):
            if S>>(x-1)&1 and keys[x] not in seen:
                seen.add(keys[x]); dead=exp[x]<=t
                if drop and S==(1<<t)-1 and (tomb[x] or dead): continue
                c+=tw[x] if dead else w[x]
        return c
    return cost
def partB():
    worst={}; cnt=0
    for kind in ('dec','lsm','gen'):
        for n,K,q,reps in ((4,2,0,250),(4,3,0,60),(5,2,0,60),(4,3,.4,60),(4,4,.3,12)):
            for _ in range(reps):
                c=rand_cost(kind,n); a=newest(n,K,c,q); b=brute(n,K,c,q); cnt+=1
                need(b<=a+EPS and a<=2*b+EPS,(kind,n,K,q,a,b))
                if b>EPS: worst[kind,'min-sum' if q else 'K-comp']=max(worst.get((kind,'min-sum' if q else 'K-comp'),1),a/b)
    print('B ok: instances',cnt,'largest ratio seen',{k:round(v,3) for k,v in worst.items()})

# ---------- C: K=2, insert/delete ----------
def contiguous(n,K,cost):
    """optimum over schedules whose components are disjoint age-contiguous runs (any runs may be merged or split)"""
    prev={():0.0}
    def parts(t):
        for m in range(1<<(t-1)):
            cuts=[1]+[i+2 for i in range(t-1) if m>>i&1]+[t+1]
            if len(cuts)-1<=K: yield tuple((cuts[i],cuts[i+1]-1) for i in range(len(cuts)-1))
    for t in range(1,n+1):
        cur={}
        for P in parts(t):
            c={r:cost(t,((1<<r[1])-1)^((1<<(r[0]-1))-1)) for r in P}
            cur[P]=min(v+sum(c[r] for r in P if r not in Q) for Q,v in prev.items())
        prev=cur
    return min(prev.values())
def delete_family(m):
    ops=[(1,1),(2,1)]                      # (key,weight); weight 0 = delete of that key
    for i in range(2,m+1):
        ops.append((i-1,0))
        if i<m: ops.append((i+1,1))
    def cost(t,S):
        seen=set(); c=0
        for x in range(t,0,-1):
            if S>>(x-1)&1 and ops[x-1][0] not in seen: seen.add(ops[x-1][0]); c+=ops[x-1][1]
        return c
    return len(ops),cost
def partC():
    for m in range(2,7):
        n,c=delete_family(m)
        need(newest(n,2,c,0)==2*m-1,'nf'); need(contiguous(n,2,c)==2*m-1,'contig')
        if n<=5: need(brute(n,2,c,0)==m,'opt')
        # explicit schedule of cost m: live value alone, everything else in the other component
        sets=[0,0]; tot=0; live=None
        for t in range(1,n+1):
            j=next(i for i in (0,1) if sets[i]==0 or c(t,sets[i]|1<<(t-1))-c(t,1<<(t-1))==0)
            sets[j]|=1<<(t-1); tot+=c(t,sets[j])
        need(tot==m,('explicit',m,tot))
    print('C ok: K=2, m=2..6 heavy inserts, OPT = m, newest-first = contiguous = 2m-1')

# ---------- D: general K ----------
def gadget(r,eta,slot,out):
    """append (weight, slot, death placeholder) items; needs r slots cheaply"""
    if r==1: out.append([0.0,slot,None]); return
    i=len(out); out.append([eta/2,slot+r-1,None]); N=int(-(-2//eta))
    for _ in range(N): gadget(r-1,eta/(2*N),slot,out)
    out[i][2]=len(out)
def family(K,m,eta):
    items=[]; hs=[]
    for i in range(m):
        items.append([1.0,'H',None]); hs.append(len(items)-1)
        if i>=1:
            items[hs[i-1]][2]=len(items)
            win=[]; gadget(K-1,eta,0,win); base=len(items)
            for w,s,d in win: items.append([w,s,None if d is None else d+base])
    return items
def partD():
    for K,m,eta in ((2,8,.5),(3,5,.25),(3,4,.1),(4,2,1.0),(4,3,1.0)):
        items=family(K,m,eta); n=len(items); W=[x[0] for x in items]; D=[x[2] if x[2] else INF for x in items]
        # explicit schedule
        slots=[[] for _ in range(K)]; tot=0; order=[]
        for t in range(n):
            w=lambda s: sum(W[x] for x in slots[s] if D[x]>t)
            if items[t][1]=='H':
                j=next(s for s in range(K) if w(s)==0); cur=j; free=[s for s in range(K) if s!=j]
            else: j=free[items[t][1]]
            slots[j].append(t); tot+=w(j)
        need(tot<=m*(1+eta)+EPS,('explicit',K,m,tot))
        # newest-first optimum: state = stack of component starts, Dijkstra-free forward DP
        live=[0.0]*(n+1); prev={():0.0}
        import bisect
        C=[]
        for t in range(n):
            c=[0.0]*(t+2)
            for a in range(t,-1,-1): c[a]=c[a+1]+(W[a] if D[a]>t else 0.0)
            cur={}
            for st,v in prev.items():
                for i in range(len(st)+1):
                    new=st[:i]+(st[i] if i<len(st) else t,)
                    if len(new)>K: continue
                    x=v+c[new[-1]]
                    if x<cur.get(new,INF) and x<2*m+2: cur[new]=x
            prev=cur
        nf=min(prev.values()); need(nf>=2*m-1-EPS and nf<=2*tot+EPS,('nf',K,m,nf,tot))
        print(f'D ok: K={K} m={m} eta={eta} insertions={n} explicit={tot:.4f} newest-first optimum={nf:.4f} ratio>={nf/tot:.4f}',flush=True)

    for m,want in ((2,3),(3,5)):                 # age-contiguous schedules, K=3
        items=family(3,m,1.0); n=len(items); D=[x[2] if x[2] else INF for x in items]
        a=contiguous(n,3,lambda t,S: sum(items[x][0] for x in range(t) if S>>x&1 and D[x]>t-1))
        need(a>=want-EPS,('contig K=3',m,a)); print(f'D ok: K=3 m={m} insertions={n} age-contiguous optimum={a} >= {want}')

def minsum_newest(n,C):
    """newest-first Min-Sum optimum, unlimited components: V[a][e] = cost of components covering batches a.. during steps a..e-1"""
    V=[[0.0]*(n+1) for _ in range(n+2)]
    for a in range(n-1,-1,-1):
        R=[INF]*n; R[a]=C[a][a]
        for t in range(a+1,n): R[t]=C[t][a]+min(R[s]+(t-s)+V[s+1][t] for s in range(a,t))
        for e in range(a+1,n+1): V[a][e]=min(R[s]+(e-s)+V[s+1][e] for s in range(a,e))
    return V[0][n]
def partE():
    w=lambda t,S: (2 if S&1 and t<3 else 0)+(2 if S&2 else 0)
    a=newest(3,3,w,1); b=brute(3,3,w,1); need((b,a)==(9,10),(a,b)); print('E ok: Min-Sum optimum 9, newest-first 10')
    for _ in range(60):                          # cross-check the polynomial DP against enumeration
        n=random.randint(1,6); c=rand_cost(random.choice(['dec','lsm']),n)
        C=[[c(t+1,((1<<(t+1))-1)^((1<<a)-1)) for a in range(t+1)] for t in range(n)]
        need(abs(minsum_newest(n,C)-newest(n,n,c,1))<1e-7,'minsum dp')
    for m,T in ((3,8),(4,20)):                   # heavy weight T, windows of T zero-weight inserts
        W=[];D=[];last=None
        for i in range(m):
            h=len(W); W.append(T); D.append(INF)
            if i:
                D[last]=len(W); W+= [0]*T; D+=[INF]*T
            last=h
        n=len(W); C=[]
        for t in range(n):
            c=[0]*(t+2)
            for a in range(t,-1,-1): c[a]=c[a+1]+(W[a] if D[a]>t else 0)
            C.append(c)
        a=minsum_newest(n,C); opt=T+1+(m-1)*(3*T+2)
        need(a>=T+1+(m-1)*4*T-EPS,('minsum family',a)); print(f'E ok: Min-Sum m={m} T={T} explicit={opt} newest-first={a} ratio>={a/opt:.4f}')

if __name__=='__main__':
    random.seed(1); t0=time.time()
    for f in (partA,partC,partE,partB,partD): f(); print('   %.1fs'%(time.time()-t0),flush=True)
    print('ALL CHECKS PASSED')
