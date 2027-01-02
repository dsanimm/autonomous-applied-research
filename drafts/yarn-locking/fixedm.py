"""Long-fibre limit at a fixed number m of rows: each pin transfers to all other rows, averaged over partners.
Row phases u (fractions of a fibre length); G columns per fibre length. Writes N*mean friction at locking."""
import sys,time
from yarn import *
import highspy
from scipy.optimize import brentq
def setup(u,G):
    m=len(u); off=np.round(np.asarray(u)*G).astype(int)%G
    p,q=np.triu_indices(m,1); K=p.size*G; P=np.repeat(p,G);Q=np.repeat(q,G);c=np.tile(np.arange(G),p.size)
    row=lambda f,c:f*G+(c-off[f])%G
    col=np.arange(m*G)%G; f=np.arange(m*G)//G; n=m*(G+1)
    D=sp.csr_matrix((np.r_[np.ones(m*G),-np.ones(m*G)],(np.r_[:m*G,:m*G],np.r_[f*(G+1)+col+1,f*(G+1)+col])),(m*G,n))
    free=np.ones(n,bool);free[::G+1]=False;free[G::G+1]=False
    D=D[:,free]; C=abs(D)*.5
    k=np.arange(K)
    F=sp.csr_matrix((np.r_[np.ones(K),-np.ones(K)],(np.r_[row(P,c),row(Q,c)],np.r_[k,k])),(m*G,K))
    return D,F,abs(F).T@C
def excess(S,m,G,Ne):
    D,F,Cp=S; n=D.shape[1];K=F.shape[1]; h=highspy.Highs(); h.silent(); inf=highspy.kHighsInf
    lam=Ne/2; sc=1.0                      # variable g = G(m-1) * transfer
    one=sp.csr_matrix(-np.ones((K,1))); I=sp.identity(K)
    A=sp.vstack([sp.hstack([-lam*Cp, I,one]),sp.hstack([-lam*Cp,-I,one]),
       sp.hstack([G*D,-F/(m-1),sp.csr_matrix((m*G,1))]),sp.csr_matrix(np.r_[np.ones(n)/n,np.zeros(K+1)][None])]).tocsc()
    lp=highspy.HighsLp(); lp.num_col_=n+K+1; lp.num_row_=A.shape[0]
    lp.col_cost_=np.r_[np.zeros(n+K),1.]; lp.col_lower_=np.r_[np.zeros(n),np.full(K+1,-inf)]; lp.col_upper_=np.full(n+K+1,inf)
    lp.row_lower_=np.r_[np.full(2*K,-inf),np.zeros(m*G),1.]; lp.row_upper_=np.r_[np.zeros(2*K+m*G),1.]
    lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_=A.indptr; lp.a_matrix_.index_=A.indices; lp.a_matrix_.value_=A.data
    for k,v in (("solver","ipm"),("run_crossover","off"),("threads",1),("time_limit",60.)): h.setOptionValue(k,v)
    h.passModel(lp); h.run()
    if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal:
        h.setOptionValue("run_crossover","on"); h.clearSolver(); h.run()
        if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal: raise RuntimeError(str(h.getModelStatus()))
    return h.getInfo().objective_function_value
def limit_threshold(u,G,lo=5.5,hi=8.5,tol=.005):
    S=setup(u,G); m=len(u); f=lambda x:excess(S,m,G,x)-1e-5
    while f(hi)>0:
        lo=hi; hi*=1.5
        if hi>300: return np.inf
    while f(lo)<=0: hi=lo; lo*=.7
    return brentq(f,lo,hi,xtol=tol)
if __name__=="__main__":
    m,G,S=map(int,sys.argv[1:4]); t=time.time()
    if S==0: print(m,G,"even offsets %.3f"%limit_threshold(np.arange(m)/m,G),"%.0fs"%(time.time()-t)); sys.exit()
    o=np.array([limit_threshold(np.random.default_rng([m,s]).random(m),G) for s in range(S)])
    np.save("fixedm_%d_%d.npy"%(m,G),o); f=o[np.isfinite(o)]
    print(m,G,"S",S,"mean %.3f sd %.3f se %.3f median %.3f min %.3f max %.3f inf %d"%(f.mean(),f.std(),f.std()/len(f)**.5,np.median(o),o.min(),o.max(),len(o)-len(f)),"%.0fs"%(time.time()-t),flush=True)
