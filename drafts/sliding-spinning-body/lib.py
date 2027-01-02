"""Friction power D(X) of a ring of radius 1, unit load, spin 1, X=(v/w)^2, and X-derivatives.
d(x)=(1/2pi) int sqrt(1+x^2+2x cos t) dt = (2/pi)(1+x)E(m), m=4x/(1+x)^2."""
import numpy as np
from scipy.special import ellipk, ellipe
def d012(u):
    u=np.asarray(u,float); x=np.sqrt(u)
    small=x<1
    y=np.where(small,x,1/x); q=y*y
    K=ellipk(q);E=ellipe(q)
    # d(y)=(2/pi)(2E(q)-(1-q)K(q)), y<1 (parameter q=y^2); derivatives in q:
    a=2*E-(1-q)*K
    dE=(E-K)/(2*q); dK=(E-(1-q)*K)/(2*q*(1-q))
    a1=2*dE+K-(1-q)*dK
    # a1 simplifies to (E-(1-q)K)/(2q)
    B=E-(1-q)*K
    a1=B/(2*q)
    dB=dE+K-(1-q)*dK           # = K/2
    a2=(K/2)/(2*q)-B/(2*q*q)
    # series for tiny q
    t=q<1e-4
    a1=np.where(t,np.pi/2*(1/4+q/32+3*q*q/256),a1); a2=np.where(t,np.pi/2*(1/32+3*q/128+75*q*q/4096),a2)
    c=2/np.pi; e0,e1,e2=c*a,c*a1,c*a2
    # u>1: d=sqrt(u) e(1/u)
    s=np.sqrt(u)
    o0=s*e0; o1=e0/(2*s)-e1/u**1.5; o2=-e0/(4*u**1.5)+e1*(-.5+1.5)/u**2.5+e2/u**3.5
    return np.where(small,e0,o0),np.where(small,e1,o1),np.where(small,e2,o2)
def ring(r,X):
    u=X/r**2; a,b,c=d012(u); return r*a,b/r,c/r**3
def G(D,D1,X): return D/(2*D1)-X   # = ratio*torque/force
