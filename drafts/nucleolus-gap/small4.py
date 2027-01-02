# n<=4: for every branch of the nucleolus computation (positive circuits) and every player p,
# LP over monotone subadditive c: max N_h(p)-N(p) subject to the branch's tightness.
# Branch list and ranks in exact rational arithmetic; each LP answer confirmed by an exact rational dual check.
import numpy as np, itertools, sys, time
from fractions import Fraction as Fr
from functools import lru_cache
from scipy.optimize import linprog

@lru_cache(None)
def _null(rows,m):
    """basis of {x: rows x = 0}, m columns, exact rationals"""
    A=[[Fr(v) for v in r] for r in rows];piv=[];r=0
    for j in range(m):
        k=next((i for i in range(r,len(A)) if A[i][j]!=0),None)
        if k is None: continue
        A[r],A[k]=A[k],A[r];q=A[r][j];A[r]=[a/q for a in A[r]]
        for i in range(len(A)):
            if i!=r and A[i][j]!=0: q=A[i][j];A[i]=[a-q*b for a,b in zip(A[i],A[r])]
        piv.append(j);r+=1
    out=[]
    for j in range(m):
        if j not in piv:
            x=[Fr(0)]*m;x[j]=Fr(1)
            for i,c in enumerate(piv): x[c]=-A[i][j]
            out.append(x)
    return out
def rank(V):
    return len(V[0])-len(_null(tuple(map(tuple,V)),len(V[0]))) if len(V) else 0
def circuits(n,fixed,cand):
    """minimal sets C of cand with sum_{C} l_S 1_S in span(fixed), l>0. Exact.
    K = basis of the vectors orthogonal to fixed, so 1_S lies in span(fixed) iff 1_S K = 0. C qualifies iff the
    relations sum l_S 1_S K = 0 form a line spanned by a vector with all entries of one strict sign."""
    M=lambda S:[S>>i&1 for i in range(n)]
    K=_null(tuple(tuple(M(S)) for S in fixed),n)
    v={S:[sum(a*b for a,b in zip(M(S),k)) for k in K] for S in cand}
    cand=[S for S in cand if any(v[S])];out=[]
    for k in range(2,len(K)+2):
        for C in itertools.combinations(cand,k):
            N=_null(tuple(tuple(v[S][j] for S in C) for j in range(len(K))),k)
            if len(N)==1 and (min(N[0])>0 or max(N[0])<0): out.append(C)
    return out
def branches(n,happy):
    F=(1<<n)-1;res=[]
    def rec(fixed,levs):
        r=rank([[S>>i&1 for i in range(n)] for S in fixed])
        if r==n: res.append(levs);return
        cand=[S for S in range(1,F) ]
        for C in circuits(n,fixed,cand): rec(fixed+list(C),levs+[C])
    rec([F],[]) # for happy the first level circuit plus P spans P's row too (P in span of balanced collection)
    return res
def disjoint(a,b): return a&b==0
def solve(n,bx,by,p):
    F=(1<<n)-1;M=lambda S:[S>>i&1 for i in range(n)]
    nv=F+2*n+len(bx)+len(by);Au=[];Ae=[]
    def r(d):
        q=[0]*nv
        for i,v in d:q[i]+=v
        return q
    c=lambda S:S-1
    for S in range(1,F+1):
        for i in range(n):
            if not S>>i&1: Au.append(r([(c(S),1),(c(S|1<<i),-1)]))
        for T in range(S+1,F+1):
            if S&T==0: Au.append(r([(c(S|T),1),(c(S),-1),(c(T),-1)]))
    Au+= [r([(c(1<<i),-1)]) for i in range(n)]
    for off,lev,e0,h in ((F,bx,F+2*n,0),(F+n,by,F+2*n+len(bx),1)):
        fixed=[F]
        for l,C in enumerate(lev):
            r0=rank([M(S) for S in fixed]);base=[(off+i,1) for i in range(n)]
            for S in range(1,F+1):
                row=[(off+i,1) for i in range(n) if S>>i&1]+[(c(S),-1)]
                if not(h and l==0): row=row+[(e0+l,-1)]
                if S in C: Ae.append(r(row))
                elif S!=F and (l==0 or rank([M(T) for T in fixed]+[M(S)])>r0): Au.append(r(row))
            fixed+=list(C)
    Ae.append(r([(F+i,1) for i in range(n)]+[(c(F),-1)]))
    Au.append(r([(F+2*n,-1)]))  # e1>=0
    o=r([(F+p,1),(F+n+p,-1)])
    box=r([(c(F),1)])
    R=linprog(o,np.array(Au+[box],float),[0]*len(Au)+[1],np.array(Ae,float),[0]*len(Ae),bounds=(None,None),method='highs')
    assert R.status==0,R.message
    val=-R.fun
    if val>1e-9: return val,R.x,False
    mu=-R.ineqlin.marginals[:-1];nu=-R.eqlin.marginals
    # exact: o + mu Au + nu Ae == 0 , mu>=0  => x_p-y_p = sum mu*(-Au z) >=0
    supp=[i for i in range(len(mu)) if mu[i]>1e-9];mf=[Fr(float(mu[i])).limit_denominator(5000) for i in supp];nf=[Fr(float(v)).limit_denominator(5000) for v in nu]
    for j in range(nv):
        if o[j]+sum(a*Au[i][j] for a,i in zip(mf,supp))+sum(a*Ae[k][j] for k,a in enumerate(nf) if a)!=0: return val,R.x,False
    return val,None,True
def run():
    good=True
    for n in (2,3,4):
        bx=branches(n,0);print(n,'branches',len(bx),flush=True)
        # x: first-level sets pairwise intersect when e1>0 (else a subadditivity contradiction)
        bx1=[b for b in bx if not any(disjoint(S,T) for S,T in itertools.combinations(b[0],2))]
        # relabelling: keep p=0 only, canonical under permutations of the other players
        seen=set();keep=[]
        for b in bx1:
            im=[]
            for pi in itertools.permutations(range(1,n)):
                q=(0,)+pi;f=lambda S:sum(1<<q[i] for i in range(n) if S>>i&1)
                im.append(tuple(tuple(sorted(map(f,C))) for C in b))
            k=min(im)
            if k not in seen:seen.add(k);keep.append(k)
        byy=sorted({tuple(tuple(sorted(C)) for C in b) for b in bx})
        # y: first-level sets cannot partition P (V_h<c(P))
        byy=[b for b in byy if not(sum(b[0])==(1<<n)-1 and not any(S&T for S,T in itertools.combinations(b[0],2)))]
        print('  x-branches up to symmetry',len(keep),'y-branches',len(byy),flush=True)
        t=time.time();mx=-1;bad=0;k=0
        for b in keep:
            for d in byy:
                v,z,ok=solve(n,b,d,0);k+=1;mx=max(mx,v)
                if not ok:
                    bad+=1
                    if bad<6:print('  not certified',b,d,v,flush=True)
        print('  pairs',k,'max',mx,'uncertified',bad,round(time.time()-t),'s',flush=True)
        good=good and bad==0 and mx<1e-9
    return good
if __name__=='__main__': sys.exit(not run())
