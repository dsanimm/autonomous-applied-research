# adversary: local optimisation from random stacks, no structure assumed; try to beat envelope and exact minimum
from front import *
import time
rng=np.random.default_rng(1)
def T_grad(ns_,d,n0,ns):
    """T and dT/dd via prefix/suffix products of real 2x2 matrices"""
    P=[np.eye(2)]; K=[]
    for n,x in zip(ns_,d):
        p=TP*n*x; M=np.array([[cos(p),sin(p)/n],[-n*sin(p),cos(p)]]); K.append(np.array([[-sin(p),cos(p)/n],[-n*cos(p),-sin(p)]])*TP*n); P.append(P[-1]@M)
    def parts(M): return np.array([n0*M[0,0]+ns*M[1,1], n0*ns*M[0,1]-M[1,0]])
    f=parts(P[-1]); q=f@f; Q=np.eye(2); gr=np.zeros(len(d))
    for i in range(len(d)-1,-1,-1):
        gr[i]=2*f@parts(P[i]@K[i]@Q)
        p=TP*ns_[i]*d[i]; n=ns_[i]; Q=np.array([[cos(p),sin(p)/n],[-n*sin(p),cos(p)]])@Q
    return 4*n0*ns/q, gr/q   # T, d ln(1/T)
def run(nH,nL,ns,n0,gam,trials,tmax):
    mats=[(nL,1.0),(nH,gam)]; ls=lam_star(mats); e=Env(mats,ls); A,b,B,a=best_period(e,n0,ns,.37); S=A-B
    worst=9; t0=time.time(); k=0
    while k<trials and time.time()-t0<tmax:
        m=int(rng.integers(2,26)); nn=[(nL,nH)[(i+int(k%2))%2] for i in range(m)]; c=np.array([1. if x==nL else gam for x in nn])
        lam=ls*rng.uniform(.6,1.02); x0=rng.uniform(0,.5,m)/np.array(nn)
        def F(d): T,g_=T_grad(nn,d,n0,ns); return .5*log(T)+lam*c@d, -.5*g_+lam*c
        r=minimize(F,x0,jac=True,method='L-BFGS-B',bounds=[(0,.5/n) for n in nn],options=dict(maxiter=400))
        for d in (x0,r.x):
            T=T_grad(nn,d,n0,ns)[0]; ph=c@d; worst=min(worst, ls*ph+S-acosh(max(1,T**-.5)))
        k+=1
    return ls,S,worst,k
if __name__=='__main__':
    for p in [(2.1,1.45,1.45,1,9.5),(2.1,1.45,1.45,1,7),(2.1,1.45,1.45,1,1),(2.1,1.45,1.45,1,.3),(3.5,1.45,1.45,1,2),(1.5,1.45,1.45,1,9.5),(2.1,1.45,3.5,1,9.5),(2.1,1.45,1.0,1.7,40),(3,1.2,1.45,1,0.)]:
        r=run(*p,120,12); print(p,'k=%.5f S=%.5f smallest slack %.3e trials %d'%(2*r[0],*r[1:]))
