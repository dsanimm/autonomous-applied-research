"""Checks the sentences of README.md that verify.py does not test. Own code, not that of verify.py.
(1) Theorem 3: N e* >= N/(Z D) on random instances WITH friction scatter, and the probability bound by exact
    enumeration of the row offsets.  (2) size of the bound at m=20, K=7.3, Z=1.2.
(3) three quarters of contacts frictionless, m=20, r=1, N=50: threshold and its dependence on the solver tolerance.
    Part 3 measures; it has no pass mark.   Usage: python -B recheck.py [1 for the full run of part 3]"""
import os, sys, itertools, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
fails = 0


class Yarn:
    """tension lives on the links between neighbouring pins of a fibre; each row is r fibres end to end on a ring"""
    def __init__(s, m, N, off, law, rng, r=1):
        s.m, s.N = m, N
        x = (np.arange(r * N)[None] - np.asarray(off)[:, None]) % (r * N)
        s.pos = x % N; fib = x // N + r * np.arange(m)[:, None]           # pin number 0..N-1 and fibre of row p in column c
        give, take = [], []
        for c in range(r * N):
            q = rng.permutation(m)
            for a, b in zip(q[::2], q[1::2]):
                take.append((fib[a, c], s.pos[a, c])); give.append((fib[b, c], s.pos[b, c]))  # second one is over-wrapped
        s.K = len(take); s.z = law(rng, s.K)
        nT = m * r * (N - 1); s.nT = nT
        def diff(pins):                                                   # tension after the pin minus before it
            R, C, V = [], [], []
            for k, (f, p) in enumerate(pins):
                if p < N - 1: R.append(k); C.append(f * (N - 1) + p); V.append(1.)
                if p > 0: R.append(k); C.append(f * (N - 1) + p - 1); V.append(-1.)
            return sp.csr_matrix((V, (R, C)), shape=(s.K, nT))
        s.gain = diff(take); s.loss = diff(give); s.cap = abs(s.loss) / 2

    def excess(s, x):
        """least worst violation N|transfer| - x z cap, over tensions >= 0 with mean 1"""
        cap = sp.diags(x * s.z) @ s.cap; one = np.ones((s.K, 1))
        Aub = sp.vstack([sp.hstack([s.N * s.gain - cap, -one]), sp.hstack([-s.N * s.gain - cap, -one])]).tocsr()
        Aeq = sp.vstack([sp.hstack([s.gain + s.loss, sp.csr_matrix((s.K, 1))]),
                         sp.csr_matrix(np.r_[np.full(s.nT, 1 / s.nT), 0.][None])]).tocsr()
        o = linprog(np.r_[np.zeros(s.nT), 1.], A_ub=Aub, b_ub=np.zeros(2 * s.K), A_eq=Aeq, b_eq=np.r_[np.zeros(s.K), 1.],
                    bounds=[(0, None)] * s.nT + [(None, None)], method="highs",
                    options=dict(primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9, time_limit=60))
        return o.fun if o.status == 0 else None

    def threshold(s, tol, lo=2., hi=128., rel=.01):
        v = s.excess(hi)
        if v is None: return np.nan
        if v > tol: return np.inf
        while hi / lo > 1 + rel:
            x = (lo * hi) ** .5; v = s.excess(x)
            if v is None: return np.nan
            if v <= tol: hi = x
            else: lo = x
        return lo                                                         # infeasible (at this tolerance) here

    def D(s):
        return np.minimum(s.pos, s.N - s.pos).sum(0).min()                # pins to the nearer fibre end, best boundary


# (1a) deterministic bound with scatter
rng = np.random.default_rng(2027); out = []
for _ in range(8):
    m, N, Z = 4, 24, 1.8
    y = Yarn(m, N, rng.integers(0, N, m), lambda g, K: g.uniform(.2, 1.8, K), rng)
    b = N / (Z * y.D()) if y.D() else np.inf; t = y.threshold(1e-7, lo=.5, hi=4096.)
    fails += not t * 1.011 >= b; out.append("%.2f>=%.2f" % (t, b))
print("1a. N e* against N/(Z D), friction spread 0.8:", *out, flush=True)
# (1b) P( N/(Z D) >= K ) >= (m Z K)^-(m-1), all offsets relative to row 1
worst = np.inf
for m, N in ((2, 7), (2, 60), (4, 6), (4, 15), (4, 24)):
    o = np.array(list(itertools.product(range(N), repeat=m - 1)))
    p = np.stack([(c - np.c_[np.zeros(len(o), int), o]) % N for c in range(N)], 0)
    D = np.minimum(p, N - p).sum(2).min(0)
    for Z in (1., 1.5):
        for K in (1 / (m * Z), 1., 3., 7.3, 20.):
            P = np.mean(N >= K * Z * D * (1 - 1e-12)); B = (m * Z * K) ** -(m - 1.)
            fails += P < B * (1 - 1e-12); worst = min(worst, P / B)
print("1b. exact probability over bound, smallest ratio %.3f (must be >= 1)" % worst)
# (2)
b = (20 * 1.2 * 7.3) ** -19.; print("2. bound at m=20, K=7.3, Z=1.2: %.1e" % b); fails += not 1e-43 < b < 1e-42
# (3) threshold at several tolerances, same instances
T = (1e-4, 1e-6, 1e-7); S = float(sys.argv[1]) if len(sys.argv) > 1 else .1     # 1 = the full run (several minutes)
two = lambda h, K: 4. * (h.random(K) < .25); uni = lambda h, K: h.uniform(.8, 1.2, K)
for name, law, m, r, N, n in (("three quarters frictionless", two, 20, 1, 50, 30), ("spread 0.2", uni, 20, 1, 20, 20),
                              ("spread 0.2", uni, 20, 1, 50, 20), ("spread 0.2", uni, 20, 4, 50, 4)):
    n = max(2, int(n * S)); rows = []; t0 = time.time()
    for i in range(n):
        g = np.random.default_rng([m, r, N, i, 99]); y = Yarn(m, N, g.integers(0, r * N, m), law, g, r)
        rows.append([y.threshold(t) for t in T])
    R = np.array(rows); ok = np.isfinite(R).all(1); Q = R[ok]
    print("3. %s, m=%d r=%d N=%d, %d instances (%d unsolved): at tolerance %s mean N mu %s se %s, median %s, %.0fs" % (
        name, m, r, N, n, (~ok).sum(), T, np.round(Q.mean(0), 2), np.round(Q.std(0, ddof=1) / len(Q) ** .5, 2), np.round(np.median(Q, 0), 2), time.time() - t0), flush=True)
print("FAILURES", fails); sys.exit(int(fails > 0))
