import os
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
import numpy as np
from scipy.linalg import eigh
from scipy.special import ellipk
def pts(n,side,low):
    t=np.linspace(0,side,n);return np.tile(t,n)-side/2,np.repeat(low+t,n)
def coh(y,z,f,U,q=1.25,s=2.):
    g=np.sqrt(np.outer(z,z))/10
    a=45*f**.92*abs(np.subtract.outer(y,y))*g**-.4/U;b=13*f**.85*abs(np.subtract.outer(z,z))**q*g**-.5/U
    return np.exp(-(a**s+b**s)**(1/s))
def repl(y,z,f,U):
    l=U*(z/10)**.4/45/f**.92;G=(13*f**.85/U)**.8*50/3*(z/10)**.6;Q=(l[:,None]**2+l**2)/2
    return np.sqrt(np.outer(l,l)/Q)*np.exp(-((abs(np.subtract.outer(y,y))/np.sqrt(Q))**1.6+np.subtract.outer(G,G)**2)**.625)
def clip(K):
    w,V=eigh(K);P=(V*np.maximum(w,0))@V.T;d=np.sqrt(np.diag(P));return P/np.outer(d,d),w
def agm(a,b):
    for _ in range(40):a,b=(a+b)/2,np.sqrt(a*b)
    return a
