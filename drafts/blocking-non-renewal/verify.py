"""Checks: closed form = matrix limit; invariant-measure identity; exact finite-s chains converge to the limit and not to the
conjectured value; an independent sparse linear solve agrees with the block recursion; renewal controls; gamma != 1."""
import sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
from lib import *
bad=[]
def ok(name,c,info=""):
    print("ok  " if c else "FAIL",name,info)
    if not c: bad.append(name)
def sparse_solve(D0,D1,s,al):
    """stationary law of the full chain, state = busy servers x phase, by one sparse LU solve"""
    m=len(D0); up=sp.diags([np.ones(s)],[1],shape=(s+1,s+1)); top=sp.csr_matrix(([1.],([s],[s])),shape=(s+1,s+1))
    dn=sp.diags([np.arange(1,s+1)/al],[-1],shape=(s+1,s+1)); dd=sp.diags(np.arange(s+1)/al)
    Q=sp.kron(sp.eye(s+1),D0)+sp.kron(up+top,D1)+sp.kron(dn-dd,np.eye(m))
    ok(f"generator rows sum to zero s={s}",abs(Q@np.ones(Q.shape[0])).max()<1e-9)
    A=Q.T.tolil(); A[0,:]=1.; b=np.zeros(A.shape[0]); b[0]=1; x=spl.spsolve(A.tocsc(),b); q=x[-m:]
    return q@D1.sum(1),q.sum(),q@D1.sum(1)/q.sum()
rng=np.random.default_rng(7); e1=e2=0; mono=True
for _ in range(400):
    a=1+rng.exponential(3)+.02; b=rng.uniform(.01,.99); r=10**rng.uniform(-2,1.5); D=mmpp2(a,b,r); t,k,z=closed2(a,b,r)
    e1=max(e1,abs(limit(*D)[0]/t-1)); e2=max(e2,abs(conj(*D)/k-1)); mono&=t>k
ok("two-state closed form vs matrix limit (400 random)",e1<1e-7,e1); ok("conjectured closed form",e2<1e-10,e2); ok("truth > conjecture, b>0",mono)
# Theorem 1 by brute force: truncated recursion for Gs at very large s, random MAPs, three loads
def brute(D0,D1,al,s):
    m=len(D0); G=np.linalg.solve(-D0,D1)           # n=s: no further completion possible
    for n in range(s-1,0,-1): u=(s-n)/al; G=np.linalg.solve(u*np.eye(m)-D0-u*G,D1); G/=G.sum(1,keepdims=True)  # rows sum to 1 exactly; round-off grows for gamma>1
    K=D0+D1-s/al*(np.eye(m)-G); return statpi(K)@D1.sum(1)/statpi(K).sum()
w=0
for gam in (.7,1.,1.4):
    for m in (2,3,4):
        A=rng.exponential(size=(m,m))*(rng.random((m,m))<.6); A[0,0]+=.5; Q=rng.exponential(size=(m,m)); np.fill_diagonal(Q,0)
        D=normalize(Q-np.diag(Q.sum(1)+A.sum(1)),A); s=20000; w=max(w,abs(brute(*D,s/gam,s)/limit(*D,gam)[0]-1))
ok("Theorem 1, random MAPs, gamma .7/1/1.4, s=20000",w<1e-4,w)
def H2M():
    h=.5*(1+np.sqrt(.6)); return superpose(ph_renewal([h,1-h],np.diag([-h,-(1-h)])),(np.array([[-.5]]),np.array([[.5]])))
D=H2M(); R=1+.15/(.2+np.sqrt(.35)); ok("H2+Poisson corollary",abs(limit(*D)[0]-R)<1e-9 and abs(conj(*D)-1.125)<1e-12 and abs(limit(*mmpp2(1.3,.5,.2))[0]-R)<1e-9,1/R)
ok("H2+Poisson finite s=alpha=1600",abs(finite(*D,1600,1600)[2]/R-1)<1e-3,1/finite(*D,1600,1600)[2])
for nm,D in [("MMPP(2,.5,r=.1)",mmpp2(2,.5,.1)),("H2+Poisson",H2M())]:
    f=finite(*D,100,100); g=sparse_solve(*D,100,100); ok("recursion = sparse solve "+nm,max(abs(np.array(f)/np.array(g)-1))<1e-8,f)
D=mmpp2(3,0,.3); ok("control: interrupted Poisson",abs(finite(*D,400,400)[2]/conj(*D)-1)<1e-9 and abs(limit(*D)[0]/conj(*D)-1)<1e-9)
T=np.diag([-4.]*4)+np.diag([4.]*3,1); D=ph_renewal([1,0,0,0],T); k=(4/5)**4; ok("control: Erlang-4 renewal",abs(limit(*D)[0]-k/(1-k))<1e-9 and abs(finite(*D,200,200)[2]-k/(1-k))<1e-9)
D=normalize(*mmpp(np.array([[-.1,.1,0],[0,-3,3],[.1,0,-.1]]),[0,16,1])); t,k,f=limit(*D)[0],conj(*D),finite(*D,1600,1600)[2]
ok("three-state case: truth below conjecture",abs(f/t-1)<1e-3 and t<.76*k,(t,k,f))
print("Li-Whitt Table 5, H2+M / M: alpha, s, exact B_T/B_C, limit at gamma=s/alpha, limit at 1, conjecture at 1, their simulation")
D=H2M(); tab=[(10,24,.82),(10,20,.82),(10,14,.83),(50,77,.82),(50,68,.83),(50,53,.84),(100,137,.82),(100,124,.83),(100,100,.84)]; big=0; lim=0
for al,s,sim in tab:
    f=1/finite(*D,s,al)[2]; l=1/limit(*D,s/al)[0]; lim=max(lim,abs(l-f)); print("  ",al,s,round(f,4),round(l,4),round(1/R,4),.8889,sim)
    if al>=50: big=max(big,abs(f-sim))
ok("limit at gamma=s/alpha within .006 of exact",lim<.006,lim); ok("alpha 50,100: exact within .01 of published simulation",big<.01,big)
print("burstiness table a=2,b=.5: r, limit, conjecture, shortfall, exact s=alpha=25,100,400,1600")
for r in (10,3,1,.3,.1,.03,.01):
    t,k,_=closed2(2,.5,r); D=mmpp2(2,.5,r); print("  ",r,round(t,4),round(k,4),f"{1-k/t:.1%}",[round(float(finite(*D,s,s)[2]),4) for s in (25,100,400,1600)])
print("FAILED" if bad else "ALL PASSED",bad); sys.exit(bool(bad))
