"""Divergence-free Galerkin solver for Taylor-Couette perturbations exp(st+i m theta+i k z) with axial odd viscosity, any m.
s x = P[ -curl curl x + b dz curl x - i m (lam/2) Om x + (lam Om v, -lam Al u, 0) ],  no slip.
Units: gap d, time d^2/nu.  lam=2 Omega1 d^2/nu, b=nu_o/(4 nu), Om=Omega(r)/Omega1, Al=A/Omega1.
u=clamped polynomials, v=Dirichlet polynomials, w=(i/k)[(ru)'+i m v]/r from continuity; test space = trial space, so pressure drops out."""
import os
for q in ('OMP','OPENBLAS','MKL'): os.environ.setdefault(q+'_NUM_THREADS','1')
import numpy as np
from tc import TC
class T3:
    def __init__(s,eta,N): s.q=TC(eta,N); s.eta=eta; s.N=N
    def mats(s,m,k,mu):
        """returns A0,Ab,Al with generator = A0 + b*Ab + lam*Al (orthonormal coordinates of the energy norm)"""
        q=s.q; r=q.r; N=s.N; U,V=q.u,q.v; Z=np.zeros_like(U[0]); Om,Al=q.om(mu,s.eta)
        u=np.r_[U[0],Z]+0j; up=np.r_[U[1],Z]; upp=np.r_[U[2],Z]; v=np.r_[Z,V[0]]+0j; vp=np.r_[Z,V[1]]
        w=1j/k*(up+u/r+1j*m*v/r); wp=1j/k*(upp+up/r-u/r**2+1j*m*(vp/r-v/r**2))
        X=np.stack([u,v,w]); C=np.stack([1j*m*w/r-1j*k*v, 1j*k*u-wp, vp+v/r-1j*m*u/r])
        ip=lambda P,Q:sum((p.conj()*q.W)@g.T for p,g in zip(P,Q))
        K=ip(X,X); L=np.linalg.cholesky((K+K.conj().T)/2); Li=np.linalg.inv(L)
        f=lambda H:Li@H@Li.conj().T
        adv=np.stack([-.5j*m*Om*u+Om*v,-.5j*m*Om*v-Al*u,-.5j*m*Om*w])
        return f(-ip(C,C)),f(1j*k*ip(X,C)),f(ip(X,adv))
def top(A): return np.linalg.eigvals(A).real.max(-1)
def ratio(eta,mu):
    """proved axisymmetric bound on |nu_o/(4 nu)|: min over the gap of 2 sqrt(al)/|1-al|, al=A/Omega(r)"""
    A=(mu-eta**2)/(1-eta**2); al=np.array([A,A/mu]); return (2*np.sqrt(al)/abs(1-al)).min()
