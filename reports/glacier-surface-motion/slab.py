"""Checks used in proof.md: (1) decaying half-space solution G for ratio r; (2) slab symbol T(k)=(rho g/2eta) k^2/(cosh^2 k+k^2) by an independent ODE solve; (3) kernel K<0 somewhere, d=1,2."""
import numpy as np
from scipy.integrate import solve_bvp,quad
from scipy.special import j0
def G_check(r):
    c,q=np.sqrt(r),np.sqrt(1-r); m=np.array([c+1j*q,c-1j*q]); al=-1/(2*c)
    if q<1e-9: return 0.
    co=np.array([(al-1j*(-c*al/q))/2,(al+1j*(-c*al/q))/2])   # alpha cos + beta sin, beta=-c alpha/q
    d=[np.real(np.sum(co*m**j)) for j in range(5)]
    ode=max(abs(m**4-(4*r-2)*m**2+1)); return max(ode,abs(d[1]),abs(d[0]+d[2]),abs(d[3]+(1-4*r)*d[1]-1),abs(d[0]-al))
def T_ode(k):   # eta=1, rho g=1: psi''''-2k^2psi''+k^4psi=0, no slip z=0; top: tangential 0, normal traction -phi, phi=1
    # v_h=psi' (times -i factor absorbed): U=psi' sin, w=-k psi cos ; sigma_zz cos-amplitude = (psi'''+k^2psi'-4k^2psi')/k = -1 ; div U = k psi'
    f=lambda z,y:np.array([y[1],y[2],y[3],2*k*k*y[2]-k**4*y[0]])
    bc=lambda a,b:np.array([a[0],a[1],b[2]+k*k*b[0],(b[3]-3*k*k*b[1])/k+1])
    z=np.linspace(0,1,60); s=solve_bvp(f,bc,z,np.zeros((4,60)),tol=1e-9,max_nodes=20000); return k*s.y[1,-1]
T=lambda k:.5*k*k/(np.cosh(k)**2+k*k)
def K1(x): return quad(lambda k:T(k)*np.cos(k*x)/np.pi,0,40,limit=400)[0]
def K2(x): return quad(lambda k:T(k)*j0(k*x)*k/(2*np.pi),0,40,limit=400)[0]
def checks():
    a=max(G_check(r) for r in (1/3,.5,.8,.999)); b=max(abs(T_ode(k)/T(k)-1) for k in (.3,1.,2.5,5.))
    xs=np.linspace(.1,6,60); k1=[K1(x) for x in xs]; k2=[K2(x) for x in xs]
    return a,b,(xs[np.argmin(k1)],min(k1),K1(0)),(xs[np.argmin(k2)],min(k2),K2(0))
if __name__=='__main__': print(checks())
