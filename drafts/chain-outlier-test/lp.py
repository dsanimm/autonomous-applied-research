import os
for v in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import numpy as np
from scipy.optimize import linprog
def phi(u,v,l): return (1-l)*(1-np.maximum(u,v))-np.maximum(u*v-l*(u+v)/2,0)
def solve(l,n):   # alpha symmetric, piecewise linear on grid, alpha(u)+alpha(v)<=phi ; maximise 2*int alpha
    g=np.arange(n+1)/n; i,j=np.triu_indices(n+1); A=np.zeros((len(i),n+1)); r=np.arange(len(i))
    np.add.at(A,(r,i),1); np.add.at(A,(r,j),1)
    c=np.ones(n+1)/n; c[0]=c[-1]=.5/n
    s=linprog(-2*c,A_ub=A,b_ub=phi(g[i],g[j],l),bounds=[(None,None)]*(n+1),method='highs'); return -s.fun,s.x
if __name__=="__main__":
    for l in np.arange(.2,.71,.05): print(round(l,2),solve(l,40)[0])
    for l in (.4,.45,.5): print(l,solve(l,80)[0],np.round(solve(l,16)[1],4),solve(l,16)[0])
