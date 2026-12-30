"""Long-only minimum variance under Sigma = B V B' + diag(d), via its K-dimensional dual."""
import numpy as np
from scipy.stats import norm
from scipy.optimize import brentq, minimize

def dual(B, V, d, tol=1e-12, itmax=500):
    """argmin_x  x'V^-1 x/2 + sum (1-b_i.x)_+^2/(2 d_i): damped Newton. Asset i is held iff b_i.x<1."""
    K = B.shape[1]; Vi = np.linalg.inv(V); x = np.zeros(K)
    f = lambda x: .5*x@Vi@x + .5*np.sum(np.maximum(1-B@x, 0)**2/d)
    fx = f(x)
    for _ in range(itmax):
        r = 1-B@x; a = r > 0; Ba = B[a]/d[a, None]
        g = Vi@x - Ba.T@r[a]; H = Vi + Ba.T@B[a]
        s = np.linalg.solve(H, g); dec = g@s
        if dec < tol*max(fx, 1e-300): break
        t = 1.
        while f(x-t*s) > fx - 1e-4*t*dec and t > 1e-12: t /= 2
        x = x-t*s; fx = f(x)
    return x

def weights(B, V, d):
    x = dual(B, V, d); w = np.maximum(1-B@x, 0)/d
    return w/w.sum(), x

def kkt_gap(B, V, d, w):
    """relative KKT violation of the ORIGINAL QP: (Sigma w)_i = lam on w>0, >= lam elsewhere."""
    Sw = B@(V@(B.T@w)) + d*w; lam = w@Sw; h = w > 0
    return max(abs(Sw[h]/lam-1).max(), max(0, (1-Sw[~h]/lam).max()) if (~h).any() else 0)
