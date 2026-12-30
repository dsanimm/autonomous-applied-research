import numpy as np, sys
from scipy.optimize import linprog
def lp(p,h,Pc,Pd,eta,S,x0=0.,mode='sep',cyc=False):
    n=len(p); L=np.tril(np.ones((n,n)))*h
    A=[np.hstack([L,-L/eta]),np.hstack([-L,L/eta])]; b=[np.full(n,S-x0),np.full(n,x0)]
    if mode=='shared': A.append(np.hstack([np.eye(n)/Pc,np.eye(n)/Pd])); b.append(np.ones(n))
    kw={}
    if cyc: kw=dict(A_eq=np.hstack([L[-1:],-L[-1:]/eta]),b_eq=[0.])
    r=linprog(np.r_[p,-p]*h,A_ub=np.vstack(A),b_ub=np.concatenate(b),bounds=[(0,Pc)]*n+[(0,Pd)]*n,method='highs',**kw)
    return -r.fun,r.x
