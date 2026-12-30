"""Independent check: Chebyshev collocation in primitive variables (u,v,w,p), pressure on interior nodes, curl form built by matrices."""
import sys
sys.dont_write_bytecode=True
import os
for q in ('OMP','OPENBLAS','MKL'): os.environ.setdefault(q+'_NUM_THREADS','1')
import numpy as np, scipy.linalg as sl
def spec(eta,mu,m,k,b,lam,N=34):
    j=np.arange(N+1); x=np.cos(np.pi*j/N); c=np.r_[2,np.ones(N-1),2]*(-1.)**j
    X=np.tile(x,(N+1,1)).T; D=np.outer(c,1/c)/(X-X.T+np.eye(N+1)); D-=np.diag(D.sum(1)); D=2*D
    r=(x+1)/2+eta/(1-eta); R=np.diag(1/r); I=np.eye(N+1); O=0*I
    A=(mu-eta**2)/(1-eta**2); Om=np.diag(A+(1-mu)/(1-eta**2)*(eta/(1-eta)/r)**2)
    Lap=D@D+R@D-m*m*R@R-k*k*I
    curl=np.block([[O,-1j*k*I,1j*m*R],[1j*k*I,O,-D],[-1j*m*R,D+R,O]])
    visc=np.block([[Lap-R@R,-2j*m*R@R,O],[2j*m*R@R,Lap-R@R,O],[O,O,Lap]])
    adv=np.block([[-.5j*m*Om,Om,O],[-A*I,-.5j*m*Om,O],[O,O,-.5j*m*Om]])
    H=visc+1j*k*b*curl+lam*adv
    i=np.arange(1,N); xi=x[i]   # pressure polynomial of degree N-2 through interior nodes -> values, derivative there
    V=np.polynomial.chebyshev.chebvander(xi,N-2); Dp=2*np.stack([np.polynomial.chebyshev.chebval(xi,np.polynomial.chebyshev.chebder(np.eye(N-1)[q])) if q else 0*xi for q in range(N-1)],1)@np.linalg.inv(V)
    ii=np.r_[i,i+N+1,i+2*N+2]; H=H[np.ix_(ii,ii)]; Ri=np.diag(1/r[i]); J=np.eye(N-1)
    Gp=np.vstack([Dp,1j*m*Ri,1j*k*J]).astype(complex); Dv=np.hstack([(D+R)[np.ix_(i,i)],1j*m*Ri,1j*k*J]); n=3*(N-1)
    Z=sl.null_space(Dv); Y=sl.null_space(Gp.conj().T)     # eliminate pressure and divergence
    e=sl.eigvals(Y.conj().T@H@Z,Y.conj().T@Z); e=e[np.isfinite(e)]; return e[np.argsort(-e.real)]
