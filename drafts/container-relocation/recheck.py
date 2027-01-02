"""Independent recomputation (own code) of the finite tables behind claim a: Leveling value as an exact integer
F(h)=|h|!*value, blockers water-filled in closed form.  Checks for each (S,N): 0 <= value(h)-value(h after one
container goes from a higher stack a to b) <= 1 whenever h_a>=h_b+2.  These two inequalities imply Leveling is
optimal and that extra moves do not help (proof.md, sections 2-5)."""
import sys,time
from math import factorial
def parts(n,S,mx):
    if S==0:
        if n==0: yield ()
        return
    for x in range(min(n,mx),(n+S-1)//S-1,-1):
        for r in parts(n-x,S-1,x): yield (x,)+r
def fill(o,k):
    """o ascending; add k containers, always to a lowest stack -> ascending tuple"""
    s=0
    for r in range(1,len(o)+1):
        s+=o[r-1]
        if r==len(o) or o[r]*r-s>=k:
            q,e=divmod(s+k,r); return (q,)*(r-e)+(q+1,)*e+o[r:]
def run(S,N):
    F={(0,)*S:0}; cnt=0
    for n in range(1,N+1):
        f1=factorial(n-1); f=factorial(n); new={}
        for h in parts(n,S,n):
            tot=0
            for v in set(h):
                if v==0: continue
                i=h.index(v); o=tuple(reversed(h[:i]+h[i+1:])); t=0
                for m in range(v): t+=(v-1-m)*f1+F[tuple(sorted(fill(o,v-1-m)+(m,),reverse=True))]
                tot+=t*h.count(v)
            new[h]=tot
        for h in new:
            V=sorted(set(h),reverse=True)
            for a in V:
                for b in V:
                    if a>=b+2:
                        g=list(h); g[h.index(a)]-=1; g[h.index(b)]+=1
                        d=new[h]-new[tuple(sorted(g,reverse=True))]; cnt+=1
                        assert 0<=d<=f,(S,h,a,b)
        F.update(new)
    return len(F),cnt
for S,N in [(5,45),(6,40),(7,36),(8,34),(10,32),(12,30)]:
    t=time.time(); b,c=run(S,N); print("S",S,"N<=",N,"bays",b,"inequality pairs",c,"both hold  %.0fs"%(time.time()-t),flush=True)
