"""Galerkin discretisation of axisymmetric Taylor-Couette perturbations with odd viscosity.
(M+s)M u = a^2 (b M + G) v ;  (M+s) v = -(b M + F) u ;  u=u'=v=0 at both walls
M = -D D* + a^2 (weight r); lengths in gap units, time in d^2/nu.
G = 2 Omega(r) d^2/nu, F = 2 A d^2/nu, b = nu_o/(4 nu).  eta=None: plane (narrow gap)."""
import numpy as np, scipy.linalg as sl
from numpy.polynomial import legendre as Lg
class TC:
    def __init__(s, eta=None, N=24, Q=None):
        Q=Q or 2*N+30
        x,w=Lg.leggauss(Q); z=(x+1)/2; w=w/2
        def basis(p):
            n=N; B=np.zeros((3,n,Q))
            pp=Lg.poly2leg({1:[1,0,-1],2:[1,0,-2,0,1]}[p])
            for j in range(n):
                c=np.zeros(j+1); c[j]=1; c=Lg.legmul(pp,c)
                for d in range(3): B[d,j]=Lg.legval(x,Lg.legder(c,d) if d else c)*2**d
            return B/np.sqrt((B[2-(p==1)]**2@w))[None,:,None]
        s.z=z; r=None if eta is None else z+eta/(1-eta)
        s.r=r; W=w if r is None else w*r; s.W=W; s.N=N
        U=basis(2);V=basis(1)
        ir=0 if r is None else 1/r
        Us=U[1]+U[0]*ir; Vs=V[1]+V[0]*ir
        LU=U[2]+U[1]*ir-U[0]*ir**2
        g=lambda X,Y:(X*W)@Y.T
        s.u,s.v=U,V
        s.uu=g(U[0],U[0]); s.us=g(Us,Us); s.ll=g(LU,LU); s.ul=-g(U[0],LU); s.ul=(s.ul+s.ul.T)/2
        s.vv=g(V[0],V[0]); s.vs=g(Vs,Vs); s.uv=g(U[0],V[0]); s.usv=g(Us,Vs)
        s.cv=np.linalg.cholesky(s.vv)
    def mats(s,a,b,G,F):
        """G: scalar or array on quadrature nodes"""
        K=s.us+a*a*s.uu; B=s.ll+2*a*a*s.us+a**4*s.uu
        C=s.usv+a*a*s.uv
        Gm=G*s.uv if np.isscalar(G) else (s.u[0]*s.W*G)@s.v[0].T
        N=s.N;A=np.zeros((2*N,2*N))
        A[:N,:N]=-B/a**2; A[:N,N:]=b*C+Gm; A[N:,:N]=-(b*C+F*s.uv).T; A[N:,N:]=-(s.vs+a*a*s.vv)
        c1=np.linalg.cholesky(K/a**2)
        L=np.zeros_like(A);L[:N,:N]=c1;L[N:,N:]=s.cv
        X=sl.solve_triangular(L,A,lower=True); return sl.solve_triangular(L,X.T,lower=True).T
    def eig(s,a,b,G,F):
        e=np.linalg.eigvals(s.mats(a,b,G,F)); return e[np.argsort(-e.real)]
    def om(s,mu,eta):  # Omega/Omega1 at nodes, and A/Omega1
        A=(mu-eta**2)/(1-eta**2); R1=eta/(1-eta)
        return A+(1-mu)/(1-eta**2)*(R1/s.r)**2, A
