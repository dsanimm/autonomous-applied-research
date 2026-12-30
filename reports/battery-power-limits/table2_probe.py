import numpy as np,time,sys
from probe import lp
from scipy.optimize import milp,LinearConstraint,Bounds
def mip(p,h,Pc,Pd,eta,S,x0,tl=8):
    n=len(p);L=np.tril(np.ones((n,n)))*h;I=np.eye(n);Z=np.zeros((n,n))
    A=np.vstack([np.hstack([L,-L/eta,Z]),np.hstack([I,Z,-Pc*I]),np.hstack([Z,I,Pd*I])])
    lo=np.r_[np.full(n,-x0),np.full(2*n,-np.inf)];hi=np.r_[np.full(n,S-x0),np.zeros(n),np.full(n,Pd)]
    r=milp(np.r_[p,-p,np.zeros(n)]*h,constraints=LinearConstraint(A,lo,hi),integrality=np.r_[np.zeros(2*n),np.ones(n)],bounds=Bounds(np.zeros(3*n),np.r_[np.full(n,Pc),np.full(n,Pd),np.ones(n)]),options=dict(time_limit=tl,mip_rel_gap=1e-3))
    return -r.fun
