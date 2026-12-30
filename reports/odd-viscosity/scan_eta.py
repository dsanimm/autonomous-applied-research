# usage: scan_eta.py eta|plane   : Taylor-Couette, G=lam*Om(r)/Om1, F=lam*A/Om1, b=lam*nubar ; lam=2 Om1 d^2/nu
import os,sys
for k in ('OMP','OPENBLAS','MKL'): os.environ[k+'_NUM_THREADS']='1'
from tc import *; import time
LMAX=3e4
def setup(eta,N,As):
    q=TC(eta,N); P=lambda b,G,F:np.stack([q.mats(a,b,G,F) for a in As])
    A0=P(0,0,0); Ab=P(1,0,0)-A0; Af=P(0,0,1)-A0
    g1=(q.om(1.,eta)[0]*0+1); g2=q.om(0.,eta)[0]     # Omega(mu)=affine in mu: Om(mu)=Om(0)+mu*(1-Om0-type)
    Om=lambda mu:q.om(mu,eta)
    G0=P(0,Om(0.)[0],0)-A0; G1=P(0,Om(1.)[0],0)-A0
    return q,A0,Ab,Af,G0,G1
def stat(A0,A1):
    m=np.linalg.eigvals(-np.linalg.solve(A0,A1))
    m=np.where((abs(m.imag)<1e-7*abs(m).max())&(m.real>1/LMAX),m.real,0).max(1)
    return np.where(m>0,1/np.maximum(m,1e-300),np.inf)
def run(S,As,nub,mu,eta,n=14):
    q,A0,Ab,Af,G0,G1=S; A=(mu-eta**2)/(1-eta**2)
    A1=nub*Ab+A*Af+(1-mu)*G0+mu*G1
    ls=stat(A0,A1); lm=np.minimum(ls,min(LMAX,3*ls.min()))
    fr=np.r_[np.geomspace(.02,.8,n-5),.85,.9,.95,.98,.996]
    e=np.linalg.eigvals(A0[:,None]+(fr[None]*lm[:,None])[...,None,None]*A1[:,None])
    k=e.real.argmax(-1); top=np.take_along_axis(e,k[...,None],-1)[...,0]; un=top.real>1e-6
    H=[(fr[un[i].argmax()]*lm[i],As[i],abs(top[i,un[i].argmax()].imag)) for i in range(len(As)) if un[i].any()]
    i=ls.argmin(); return ls[i],As[i],min(H) if H else None
