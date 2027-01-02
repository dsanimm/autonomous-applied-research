"""Random contact model of Warren-Ball-Goldstein (rows of end-to-end fibres, random row offset,
partners reshuffled in every column) and its friction-locking threshold by linear programming."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ.setdefault(k,"1")
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog

def build(m,r,N,width,rng,offsets=None,per_fibre_rows=True):
    """returns i,a,j,b,z: contact k joins pin a (1..N) of fibre i with pin b of fibre j; j is over-wrapped."""
    L=r*N
    off=rng.integers(0,L,size=m) if offsets is None else np.asarray(offsets)
    c=np.arange(L)
    fib=np.empty((m,L),int); pin=np.empty((m,L),int)
    for p in range(m):
        x=(c-off[p])%L; fib[p]=p*r+x//N; pin[p]=x%N+1
    I=[];A=[];J=[];B=[]
    for q in range(L):
        s=rng.permutation(m); u=s[:m//2]; v=s[m//2:2*(m//2)]
        I.append(fib[u,q]);A.append(pin[u,q]);J.append(fib[v,q]);B.append(pin[v,q])
    I,A,J,B=map(np.concatenate,(I,A,J,B))
    z=1+width*(2*rng.random(I.size)-1) if np.isscalar(width) else width(rng,I.size)
    return I,A,J,B,z,off

def matrices(I,A,J,B,N,nf,sym=False):
    """D T = gain of fibre i at each contact; E T = -(loss) ; M T = capping tension"""
    K=I.size; n=nf*(N+1); k=np.arange(K)
    ix=lambda f,a:f*(N+1)+a
    d=sp.csr_matrix((np.r_[np.ones(K),-np.ones(K)],(np.r_[k,k],np.r_[ix(I,A),ix(I,A-1)])),(K,n))
    e=sp.csr_matrix((np.r_[np.ones(K),-np.ones(K)],(np.r_[k,k],np.r_[ix(J,B),ix(J,B-1)])),(K,n))
    M=abs(e)*.5
    if sym: M=(abs(e)+abs(d))*.25
    free=np.ones(n,bool); free[::N+1]=False; free[N::N+1]=False
    return d[:,free],e[:,free],M[:,free]

def excess(mats,z,eps,N):
    """t(eps)=min over T>=0 with mean 1 of max_k N(|transfer_k|-eps z_k cap_k); eps is at or above threshold iff t<=0"""
    d,e,M=mats; n=d.shape[1]; K=d.shape[0]; cap=sp.diags(eps*z)@M
    one=sp.csr_matrix(-np.ones((2*K,1)))
    Aub=sp.hstack([N*sp.vstack([d-cap,-d-cap]),one]).tocsr()
    Aeq=sp.vstack([sp.hstack([d+e,sp.csr_matrix((K,1))]),sp.csr_matrix(np.r_[np.ones(n),0.][None]/n)]).tocsr()
    import highspy
    h=highspy.Highs(); h.silent()
    for k,v in (("solver","ipm"),("run_crossover","off"),("threads",1),("ipm_optimality_tolerance",1e-7)): h.setOptionValue(k,v)
    A=sp.vstack([Aub,Aeq]).tocsc(); lp=highspy.HighsLp(); inf=highspy.kHighsInf
    lp.num_col_=n+1; lp.num_row_=A.shape[0]
    lp.col_cost_=np.r_[np.zeros(n),1.]; lp.col_lower_=np.r_[np.zeros(n),-inf]; lp.col_upper_=np.full(n+1,inf)
    lp.row_lower_=np.r_[np.full(2*K,-inf),np.zeros(K),1.]; lp.row_upper_=np.r_[np.zeros(3*K),1.]
    lp.a_matrix_.format_=highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_=A.indptr; lp.a_matrix_.index_=A.indices; lp.a_matrix_.value_=A.data
    h.passModel(lp); h.run()
    x=np.array(h.getSolution().col_value)
    if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal:
        h.setOptionValue("run_crossover","on"); h.setOptionValue("time_limit",60.); h.clearSolver(); h.run()
        if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal: raise RuntimeError(str(h.getModelStatus()))
        x=np.array(h.getSolution().col_value)
    return x[-1],x[:-1]

TOL=1e-4
def threshold(mats,z,N,lo=5.5,hi=8.5,tol=.03):
    """critical N*mean friction (regula falsi with bisection safeguard); inf if above 200"""
    from scipy.optimize import brentq
    f=lambda x:excess(mats,z,x/N,N)[0]
    while f(hi)>TOL:
        lo=hi; hi*=1.5
        if hi>200: return np.inf
    while f(lo)<=TOL: hi=lo; lo*=.7
    return brentq(lambda x:f(x)-TOL,lo,hi,xtol=tol,rtol=1e-6)

if __name__=="__main__":
    import sys,time
    m,r,N,S=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[5])
    w=4 if sys.argv[4]=="two" else float(sys.argv[4])      # "two": friction 0 (prob 3/4) or 4 times the mean (prob 1/4)
    if sys.argv[4]=="two": w=lambda rng,K:4.*(rng.random(K)<.25)
    LIMIT=float(os.environ.get("LIMIT","200"))
    sym=len(sys.argv)>6 and sys.argv[6]=="sym"
    out=[];t=time.time()
    for s in range(S):
        rng=np.random.default_rng([m,r,N,s])   # same geometry for every friction law
        I,A,J,B,z,off=build(m,r,N,w,rng)
        if time.time()-t>LIMIT: break
        try: out.append(threshold(matrices(I,A,J,B,N,m*r,sym),z,N))
        except RuntimeError as e: print("  solver failure, sample dropped",s,e,flush=True)
    o=np.array(out)
    np.save("s_%d_%d_%d_%s%s.npy"%(m,r,N,sys.argv[4],"_sym" if sym else ""),o)
    print(m,r,N,sys.argv[4],"sym" if sym else "","mean %.3f sd %.3f se %.3f median %.3f min %.3f max %.3f"%(o.mean(),o.std(),o.std()/len(o)**.5,np.median(o),o.min(),o.max()),"samples %d %.0fs"%(len(o),time.time()-t),flush=True)
