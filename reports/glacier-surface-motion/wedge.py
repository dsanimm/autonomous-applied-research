"""No-slip/stress-free Stokes wedge of angle th: exponents lam (u~r^lam) solve F=cos^2(lam th)-lam^2 sin^2 th=0. Checked against the 4x4 determinant
(determinant = -64 lam^2(lam^2-1) F); then no root with -0.1<Re lam<1.4 for th=pi/8 (argument principle)."""
import numpy as np
from scipy.optimize import brentq
def det(lam,th):
    ms=[1j*(lam+1),-1j*(lam+1),1j*(lam-1),-1j*(lam-1)]; f=lambda m,j,p:m**j*np.exp(m*p)
    return np.linalg.det(np.array([[f(m,0,0) for m in ms],[f(m,1,0) for m in ms],[f(m,2,th)+(1-lam**2)*f(m,0,th) for m in ms],
      [f(m,3,th)+((lam+1)**2+2*lam*(lam-1))*f(m,1,th) for m in ms]]))
F=lambda l,th:np.cos(l*th)**2-(l*np.sin(th))**2
def check():
    rng=np.random.default_rng(0); e=0
    for th in (np.pi/8,.6,1.2):
        for _ in range(6):
            l=complex(rng.uniform(.2,3),rng.uniform(-2,2)); e=max(e,abs(det(l,th)/(-64*l*l*(l*l-1)*F(l,th))-1))
    th=np.pi/8; c=np.r_[np.linspace(-.1-20j,1.4-20j,4000),np.linspace(1.4-20j,1.4+20j,40000),np.linspace(1.4+20j,-.1+20j,4000),np.linspace(-.1+20j,-.1-20j,40000)]
    n=np.sum(np.angle(F(np.r_[c[1:],c[0]],th)/F(c,th)))/2/np.pi
    return e,n,brentq(lambda l:np.cos(l*th)-l*np.sin(th),1,3)
if __name__=='__main__': print(check())
