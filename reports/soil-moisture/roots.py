"""Exact roots of the two equations for given (tH,tV)=TB/T on a soil curve.
For each soil state the difference equation fixes g uniquely (positive root of a quadratic), leaving one scalar residual."""
import numpy as np
from model import *
def roots(tH,tV,m,H,V,s,Q,w):
    rH,rV=rough(H,V,s,Q)
    g=g_pan(1-rH,1-rV,tH,tV,w); F=tb(rV,g,w)-tV
    i=np.where((F[1:]*F[:-1]<0)|(F[:-1]==0))[0];x=F[i]/(F[i]-F[i+1])
    M=m[i]+x*(m[i+1]-m[i]);G=g[i]+x*(g[i+1]-g[i]);ok=G<=1+1e-6
    return list(zip(M[ok],G[ok]))
