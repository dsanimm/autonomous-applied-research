"""Checks the core claims without core.py/fap.py: subspaces by SVD/QR, plain Monte Carlo, exact factor by finite differences.
Exits nonzero on failure. About a minute, one thread."""
import os; os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import sys, numpy as np
from scipy.special import erfc
ok = True
def check(name, cond, info=''):
    global ok; ok &= bool(cond); print('PASS' if cond else 'FAIL', name, info, flush=True)
def design(N, eps): return np.r_[eps*np.arange(N-1)/(N-2), 1.]
def plane(t, f):
    p = 2*np.pi*f*t; k = np.round(f); p = p-2*np.pi*k*(t == 1)            # remove whole turns at the lone time
    s, c = np.sin(p), -2*np.sin(p/2)**2                                    # cos-1 without cancellation
    A = np.stack([s/np.linalg.norm(s), c/np.linalg.norm(c)], 1); A -= A.mean(0)
    A /= np.linalg.norm(A, axis=0); return np.linalg.svd(A, full_matrices=False)[0]
def freqs(m, eps, per):
    s = np.sinh(np.linspace(-np.arcsinh(.45/eps), np.arcsinh(.45/eps), per))*eps
    f = np.concatenate([k+k*0+s for k in range(1, int(m)+1)]+[np.linspace(.02, .55, 30)])
    return np.sort(f[(f > 0) & (f <= m)])
def closed(N, sd, m, z): return np.exp(-z)*(1+m*np.sqrt(4*np.pi)*sd*np.sqrt(z))
Q3 = lambda z: erfc(np.sqrt(z))+2*np.sqrt(z/np.pi)*np.exp(-z)
rng = np.random.default_rng(2026)
def mc(t, m, eps, zs, per, draws):
    fs = freqs(m, eps, per); B = np.concatenate([plane(t, f) for f in fs], 1)
    U, s, _ = np.linalg.svd(B, full_matrices=False); C = (U[:, s > 1e-8*s[0]].T@B).astype(np.float32)   # exact reduction
    h = np.zeros(len(zs))
    for _ in range(draws//10000):
        q = ((rng.standard_normal((10000, len(C)), dtype=np.float32)@C)**2).reshape(10000, -1, 2).sum(-1).max(1)/2
        h += [(q > z).sum() for z in zs]
    p = h/draws; return p, np.sqrt(p/draws)
# 1. false-alarm probability above both closed expressions, and above the proved lower bound
zs = np.array([3., 5., 7.])
for N, m, eps in ((100, 1.1, 1e-3), (300, 2.1, 1e-3), (3000, 5.1, 1e-3)):
    t = design(N, eps); p, e = mc(t, m, eps, zs, 160, 1200000); c = closed(N, t.std(), m, zs)
    check(f'N={N} fmax={m}/T: simulated FAP > closed', np.all(p-4*e > c), f'ratio {np.round(p/c,3)} +- {np.round(e/c,3)}')
    lb = .5*Q3(zs)+.5*np.exp(-zs); check('   and >= proved lower bound (5% grid/MC allowance)', np.all(p+3*e > .95*lb), f'{np.round(p/lb,3)}')
# 2. exact factor by small rotations of the plane: X/W = int mean_theta |residual rotation| df / (2 pi sd fmax)
def exact_ratio(t, m, eps, per):
    f = freqs(m, eps, per); f = np.concatenate([np.linspace(1e-3, f[0], 20)[:-1], f]); L = 0.
    th = np.linspace(0, np.pi, 65)[:-1]; n = np.stack([np.cos(th), np.sin(th)]); a = plane(t, f[0])
    for i in range(1, len(f)):
        b = plane(t, f[i]); s = np.clip(np.linalg.svd(a.T@b)[1], 0, 1); ang = np.arccos(s)
        L += np.sqrt((ang[0]*n[0])**2+(ang[1]*n[1])**2).mean(); a = b
    return L/(2*np.pi*t.std()*m)
for N, m, M in ((30, 1.1, 1), (100, 3.1, 3), (300, 5.1, 5)):
    r = exact_ratio(design(N, 1e-3), m, 1e-3, 1500); b = M/m*N/(2*np.pi*np.sqrt(N-1))
    check(f'exact/closed factor N={N} fmax={m}/T above proved bound', r > b > .8 and r > 1, f'{r:.3f} (bound {b:.3f})')
# 3. algebra of the proof: solvability of (2) when x2, x3 share a sign, for random node sets
bad = 0
for _ in range(2000):
    n = rng.integers(3, 9); y = np.r_[0, rng.random(n-1)]; V = np.linalg.qr(np.vander(y, 3, increasing=True))
    R = np.linalg.inv(V[1]); P = R*np.sign(np.diag(R)); x = rng.standard_normal(3); x[2] = abs(x[2])*np.sign(x[1])
    q = P[:, 1]*x[0]+P[:, 2]*x[1]; q[0] -= x[2]*np.sqrt((n+1)/n); bad += q[1]**2-4*q[0]*q[2] < 0
check('step 3 root always exists (2000 random node sets)', bad == 0)
sys.exit(0 if ok else 1)
