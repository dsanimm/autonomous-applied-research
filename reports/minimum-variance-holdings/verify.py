"""Numerical checks on the dual and three loading geometries."""
import sys, os, subprocess, warnings; os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['MKL_NUM_THREADS']='1'; warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import nnls
from lomv import *
rng = np.random.default_rng(11); bad = 0
def ck(name, ok, *info):
    global bad; bad += not ok; print('ok  ' if ok else 'FAIL', name, *info, flush=True)
# 0. dual = primal, including K=1 and N=1,2
g = 0; e = 0
for K, N in ((1,1),(1,2),(1,200),(2,200),(4,200)):
    B = rng.normal(size=(N,K))*.5; B[:,0] += 1; V = np.eye(K)*.02+.005; d = rng.uniform(.03,.2,N)
    w, x = weights(B,V,d); g = max(g, kkt_gap(B,V,d,w))
    y, _ = nnls(np.vstack([np.linalg.cholesky(V).T@B.T, np.diag(np.sqrt(d)), 1e4*np.ones(N)]), np.r_[np.zeros(N+K),1e4], maxiter=9999)
    lam = w@(B@(V@(B.T@w))+d*w); F = .5*x@np.linalg.solve(V,x)+.5*np.sum(np.maximum(1-B@x,0)**2/d)
    e = max(e, abs(w-y/y.sum()).max(), abs(lam*2*F-1))
ck('dual solves the original program; variance = 1/(2F)', g < 1e-9 and e < 1e-5, g, e)
# 5. growth exponents when all exposures are positive
def ball(N,K):
    h = rng.normal(size=(N,K)); h /= np.linalg.norm(h,axis=1)[:,None]; h *= rng.random((N,1))**(1/K); h[:,0] += 2; return h
def facet(N,K): h = rng.random((N,K))*2-1; h[:,0] = 1+rng.random(N); return h
for K in (1,2,3):
    for nm, f, ex in (('curved',ball,2/(K+3)),('vertex',lambda N,K:1+rng.random((N,K)),1/(K+1)),('facet',facet,.5)):
        k = [np.mean([(weights(f(N,K),np.eye(K),np.ones(N))[0]>0).sum() for _ in range(R)]) for N,R in ((2000,60),(128000,6))]
        sl = np.log(k[1]/k[0])/np.log(64); ck(f'K={K} {nm} exponent', abs(sl-ex) < .05, round(sl,3), 'theory', round(ex,3), 'held', np.round(k,1))
sys.exit(bad > 0)
