"""Exact (integer) checks for README.md.  F(h) = N! * value.  No floating point in any comparison.
1. S<=4: optimal DP (all placements) = Leveling DP; inequalities (D), Schur, Lip of proof.md hold.
2. Each grouping step of proof.md (Lemma 2 and the source-by-source inequalities) rechecked on real value tables, S=3,4.
3. S=5..: Schur + Lip for the Leveling value up to a container count => Leveling optimal there (proof.md, sections 2 and 5).
4. Brute-force simulation of the original labelled model (all orders) on small bays as an independent oracle; blockers only, no extra moves."""
import sys
from math import factorial
from itertools import permutations, product
from functools import lru_cache
def parts(n,S,mx=None):
    if mx is None: mx=n
    if S==0:
        if n==0: yield ()
        return
    for x in range(min(n,mx),-1,-1):
        if x*S<n: break
        for r in parts(n-x,S-1,x): yield (x,)+r
def srt(t): return tuple(sorted(t,reverse=True))
def level_table(S,Nmax):
    L={(0,)*S:0}
    for N in range(1,Nmax+1):
        fm=factorial(N-1)
        for h in parts(N,S):
            tl=0;prev=None;c=0
            for i in range(S):
                if h[i]==prev: tl+=c; continue
                prev=h[i];c=0
                o=sorted(h[:i]+h[i+1:])
                for m in range(h[i]-1,-1,-1):
                    c+=(h[i]-1-m)*fm+L[srt([m]+o)]
                    if m: o[0]+=1;o.sort()
                tl+=c
            L[h]=tl
    return L
def opt_table(S,Nmax):
    V={(0,)*S:0}
    for N in range(1,Nmax+1):
        fm=factorial(N-1)
        for h in parts(N,S):
            t=0
            for i in range(S):
                cur={tuple(sorted(h[:i]+h[i+1:]))}
                for m in range(h[i]-1,-1,-1):
                    t+=(h[i]-1-m)*fm+min(V[srt((m,)+o)] for o in cur)
                    cur={tuple(sorted(o[:j]+(o[j]+1,)+o[j+1:])) for o in cur for j in range(S-1)}
            V[h]=t
    return V
def mv(h,a,b):
    x=list(h);x[a]-=1;x[b]+=1;return srt(x)
def add(z,*I):
    z=list(z)
    for i in I:z[i]+=1
    return srt(z)
def schur_lip(L):
    """returns count; asserts 0 <= N*(value(h)-value(h1)) <= N-1-h_b, h1 = h after one move a->b"""
    c=0
    for h in L:
        n=sum(h)
        for a in range(len(h)):
            for b in range(len(h)):
                if h[a]>=h[b]+2:
                    d=L[h]-L[mv(h,a,b)]; c+=1
                    assert d>=0,("Schur",h,a,b)
                    assert n*d<=(n-1-h[b])*factorial(n),("Lip",h,a,b)
    return c
def checkD(L,S,N):
    c=0
    for n in range(N-1):
        for z in parts(n,S):
            for p in range(S):
                for j in range(S):
                    for k in range(j,S):
                        if p in(j,k):continue
                        c+=1
                        assert L[add(z,p,p)]+L[add(z,j,k)]>=L[add(z,p,j)]+L[add(z,p,k)],("D",z,p,j,k)
    return c
def checksteps(L,S,N):
    """termwise source inequalities of proof.md, section 3"""
    fac=factorial;c=0
    def u(m,o,n):
        o=sorted(o)
        for _ in range(n): o[0]+=1;o.sort()
        return L[srt([m]+o)]
    def pl(z,*I):
        z=list(z)
        for i in I:z[i]+=1
        return z
    for n in range(N-1):
        for z in [q for w in parts(n,S) for q in set(permutations(w))]:
            p=0
            for j in range(1,S):
                for k in range(j,S):
                    st=[pl(z,p,p),pl(z,j,k),pl(z,p,j),pl(z,p,k)]; sg=[1,1,-1,-1]
                    for i in range(S):
                        lim=z[i]      # paired terms m<z_i ; for i outside {p,j,k} these are all terms
                        for m in range(lim):
                            t=sum(s*u(m,x[:i]+x[i+1:],x[i]-1-m) for s,x in zip(sg,st)); c+=1
                            assert t>=0,("step",z,j,k,i,m)
                    lo=sum(s*u(m,x[:i]+x[i+1:],x[i]-1-m) for s,x in zip(sg,st) for i in range(S) for m in range(z[i],x[i]))
                    im=2 if j==k else 1
                    assert lo+im*fac(n+1)>=0,("left",z,j,k)
    return c
def oracle(h,T):
    """labelled bay, all retrieval orders revealed online, height limit T,blockers only"""
    S=len(h);lab=iter(range(99));bay=tuple(tuple(next(lab) for _ in range(x)) for x in h)
    @lru_cache(None)
    def V(b):  # N! scaled, labels kept
        n=sum(map(len,b))
        if n==0:return 0
        return sum(dig(b,c) for s in b for c in s)
    @lru_cache(None)
    def dig(b,c):
        n=sum(map(len,b));i=next(i for i in range(S) if c in b[i])
        if b[i][-1]==c: return V(b[:i]+(b[i][:-1],)+b[i+1:])
        best=None;x=b[i][-1]
        for j in range(S):
            if j!=i and len(b[j])<T:
                q=list(b);q[i]=b[i][:-1];q[j]=b[j]+(x,)
                r=dig(tuple(q),c)
                if r is not None:
                    r+=factorial(n-1)
                    if best is None or r<best:best=r
        assert best is not None
        return best
    return V(bay)
if __name__=="__main__":
    big=len(sys.argv)>1
    for S,N in [(2,16),(3,16),(4,14)]:
        V=opt_table(S,N);L=level_table(S,N);assert V==L
        print("S",S,"N<=",N,"optimal=leveling on",len(L),"bays; Schur/Lip",schur_lip(L),"D",checkD(L,S,N),"ok",flush=True)
    for S,N in [(3,12),(4,9)]:
        print("S",S,"N<=",N,"proof-step inequalities",checksteps(level_table(S,N),S,N),"ok",flush=True)
    for S,N in ([(5,45),(6,40),(7,36),(8,34),(10,32),(12,30)] if big else [(5,26),(6,24),(8,22),(10,20)]):
        L=level_table(S,N);print("S",S,"N<=",N,"bays",len(L),"Schur+Lip hold",schur_lip(L),flush=True)
        if big and S<=8: print("   D also holds",checkD(L,S,min(N,24)),"for N<=",min(N,24),flush=True)
    c=0
    for S,N in [(3,6),(4,6),(5,5)]:
        L=level_table(S,N)
        for n in range(1,N+1):
            for h in parts(n,S):
                for T in range(h[0],n+1):
                    if n<=(S-1)*T+1 and (T<=3 or T==n): assert oracle(h,T)==L[h],(h,T);c+=1
    print("labelled-model oracle with height limits:",c,"bays ok")
