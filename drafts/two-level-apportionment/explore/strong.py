# two-level, root-relative AND group-relative quota: smallest failing tree?
import sys,time
cei=lambda a,b:-(-a//b)
def parts(n,mx):
    if n==0: yield (); return
    for k in range(min(n,mx),0,-1):
        for r in parts(n-k,k): yield (k,)+r
def trees(D,ng):
    P={s:list(parts(s,s)) for s in range(1,D+1)}
    def rec(rem,s0,i0,g):
        if rem==0: yield (); return
        if g==0: return
        for s in range(min(rem,s0),0,-1):
            for i in range(i0 if s==s0 else 0,len(P[s])):
                for r in rec(rem-s,s,i,g-1): yield (P[s][i],)+r
    return rec(D,D,0,ng)
def feas(G):
    w=[x for g in G for x in g];gid=[k for k,g in enumerate(G) for _ in g];D=sum(w);n=len(w);W=[sum(g) for g in G]
    S={(0,)*n}
    for t in range(1,D+1):
        N=set()
        for a in S:
            s=[0]*len(W)
            for k,y in zip(gid,a): s[k]+=y
            for i in range(n):
                b=a[:i]+(a[i]+1,)+a[i+1:]
                if b in N: continue
                s[gid[i]]+=1
                ok=all(t*W[k]//D<=s[k]<=cei(t*W[k],D) for k in range(len(W))) and all(t*w[j]//D<=b[j]<=cei(t*w[j],D) and s[gid[j]]*w[j]//W[gid[j]]<=b[j]<=cei(s[gid[j]]*w[j],W[gid[j]]) for j in range(n))
                s[gid[i]]-=1
                if ok: N.add(b)
        S=N
        if not S: return t
    return 0
t0=time.time()
for ng in (2,3,4):
    c=0
    for D in range(2,40):
        if time.time()-t0>40*(ng-1): break
        for G in trees(D,ng):
            c+=1; r=feas(G)
            if r: print("strong fail",G,"at",r,flush=True); break
        else: continue
        break
    print(ng,"D reached",D,"trees",c,flush=True)
