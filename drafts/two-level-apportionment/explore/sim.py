import random, math, time, sys, statistics as st
from fractions import Fraction as F
cei=lambda a,b:-(-a//b)
def quota_step(a,w,tot,t):
    """Balinski-Young quota method: among upper-quota-eligible at size t (tot seats base), max w/(a+1)"""
    el=[j for j in range(len(w)) if a[j]*tot<t*w[j]]
    return max(el,key=lambda j:(F(w[j],a[j]+1),-j))
def tijdeman(w,D,H):
    """Tijdeman 1980: n states; returns winners for t=1..H (or quota method if n==1)"""
    n=len(w); a=[0]*n; out=[]
    if n==1: return [0]*H
    for t in range(1,H+1):
        # eligible: w t - a >= 1/(2n-2); earliest ((1-1/(2n-2)) - (wt-a))/w
        el=[j for j in range(n) if (2*n-2)*(w[j]*t-a[j]*D)>=D]
        j=min(el,key=lambda j:F((2*n-3)*D-(2*n-2)*(w[j]*t-a[j]*D),w[j])); a[j]+=1; out.append(j)
    return out
def rule_edf(G,H,c2=3):
    """groups by Tijdeman; inside a group earliest deadline among released, windows for deviation < c2/2"""
    D=sum(map(sum,G)); W=[sum(g) for g in G]; cnt=[[0]*len(g) for g in G]; seq=[]
    for t,i in enumerate(tijdeman(W,D,H),1):
        g=G[i]; a=cnt[i]
        rel=[j for j in range(len(g)) if 2*(a[j]+1)*D<2*t*g[j]+c2*D]      # k < t w + c
        j=min(rel,key=lambda j:(cei((2*a[j]+c2)*D,2*g[j]),j)); a[j]+=1; seq.append((i,j))   # deadline ceil((k-1+c)/w)
    return seq
def rule_levels(G,H):
    D=sum(map(sum,G)); W=[sum(g) for g in G]; s=[0]*len(G); cnt=[[0]*len(g) for g in G]; seq=[]
    for t in range(1,H+1):
        i=quota_step(s,W,D,t); s[i]+=1; j=quota_step(cnt[i],G[i],W[i],s[i]); cnt[i][j]+=1; seq.append((i,j))
    return seq
def measure(G,seq):
    D=sum(map(sum,G)); W=[sum(g) for g in G]; s=[0]*len(G); cnt=[[0]*len(g) for g in G]; mg=mm=0; bad=0
    for t,(i,j) in enumerate(seq,1):
        s[i]+=1; cnt[i][j]+=1
        dg=max(abs(s[k]*D-t*W[k]) for k in range(len(G))); dm=max(abs(cnt[k][l]*D-t*G[k][l]) for k in range(len(G)) for l in range(len(G[k])))
        mg=max(mg,dg); mm=max(mm,dm); bad+= dg>=D or dm>=D
    return mg/D,mm/D,bad
def exact(G,H,limit=200000):
    """depth-first search for a sequence inside whole-house quota up to H. True / False / None(limit)"""
    w=[x for g in G for x in g]; gi=[i for i,g in enumerate(G) for _ in g]; W=[sum(g) for g in G]; D=sum(w); n=len(w); a=[0]*n; s=[0]*len(G); dead=set(); steps=0
    stack=[None]
    def opts(t):
        need=[j for j in range(n) if a[j]<t*w[j]//D]; ng=[i for i in range(len(G)) if s[i]<t*W[i]//D]
        if len(need)>1 or len(ng)>1: return []
        c=need or [j for j in range(n) if a[j]*D<t*w[j]]
        c=[j for j in c if s[gi[j]]*D<t*W[gi[j]] and (not ng or gi[j]==ng[0])]
        return sorted(c,key=lambda j:-cei((a[j]+1)*D,w[j]))   # popped from the end: earliest deadline first
    path=[]; todo=[opts(1)]
    while todo:
        steps+=1
        if steps>limit: return None
        if not todo[-1]:
            todo.pop()
            if path: dead.add(tuple(a)); j=path.pop(); a[j]-=1; s[gi[j]]-=1
            continue
        j=todo[-1].pop(); a[j]+=1; s[gi[j]]+=1
        if tuple(a) in dead: a[j]-=1; s[gi[j]]-=1; continue
        path.append(j)
        if len(path)==H: return True
        todo.append(opts(len(path)+1))
    return False
def rtree(rng,ng,nm,spread):
    return [tuple(max(1,int(1000*math.exp(rng.gauss(0,spread)))) for _ in range(rng.randint(*nm))) for _ in range(ng)]
if __name__=="__main__":
    rng=random.Random(2027)
    ex=[(17,1),(64,1),(75,1),(160,1)]
    print("example exact to 191/192",exact(ex,191),exact(ex,192)); print("levels",measure(ex,rule_levels(ex,320))," edf",measure(ex,rule_edf(ex,320)))
    for name,ng,nm,sp,H in (("4 groups of 2-5",4,(2,5),.8,300),("8 groups of 3-8",8,(3,8),.8,300),("16 groups of 5-20",16,(5,20),.8,600)):
        r=[]; t0=time.time(); N=60 if ng<16 else 25
        for _ in range(N):
            G=rtree(rng,ng,nm,sp); r.append((measure(G,rule_levels(G,H)),measure(G,rule_edf(G,H)),exact(G,H)))
        for k,nme in ((0,"levels"),(1,"edf")):
            print(name,nme,"member dev median %.3f max %.3f"%(st.median(x[k][1] for x in r),max(x[k][1] for x in r)),"group max %.3f"%max(x[k][0] for x in r),"trees violating quota",sum(x[k][2]>0 for x in r),"of",N,"share of house sizes %.3f"%(sum(x[k][2] for x in r)/N/H))
        print("   exact sequence found",sum(x[2] is True for x in r),"none exists",sum(x[2] is False for x in r),"undecided",sum(x[2] is None for x in r),round(time.time()-t0),"s",flush=True)
