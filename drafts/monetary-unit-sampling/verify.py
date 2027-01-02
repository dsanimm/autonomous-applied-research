"""Checks for paper.tex. Run: python -B verify.py   (about a minute; exit code 1 if any check fails)
Planted errors (each must make the run fail):
  python -B verify.py --plant lower   replaces the lower constant 0.95/1.478 by 1.2
  python -B verify.py --plant upper   replaces the bound Var K <= 42 n by Var K <= 0.2 n
  python -B verify.py --plant ident   replaces the variance identity by half its value
Passing checks are evidence, not a proof: the theorems are proved in paper.tex. Table 1 and the c_n come from table.py."""
import os, sys
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[v] = '1'
import numpy as np
from fractions import Fraction as F
from itertools import accumulate, permutations, combinations, product
from math import comb, cos, exp, pi, sqrt, erfc, log
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else ''
LOW = 1.2 if plant == 'lower' else .95 / 1.478
UPP = .2 if plant == 'upper' else 42.
IDF = .5 if plant == 'ident' else 1.
bad = 0
def chk(name, ok, info=''):
    global bad; bad += not ok; print('ok  ' if ok else 'FAIL', name, info, flush=True)

# ---------- exact enumeration, fractions, selection done literally ----------
def enum(x, A):
    """mean and variance of K (number of selected items in A) and P(K=0), over all circular orders and the start"""
    N, n = len(x), int(sum(x)); assert sum(x) == n
    m0 = m1 = m2 = F(0); c = 0
    for p in permutations(range(1, N)):
        p = (0,) + p; cum = [F(0)]
        for i in p: cum.append(cum[-1] + x[i])
        br = sorted({t % 1 for t in cum} | {F(0), F(1)})
        for a, b in zip(br, br[1:]):
            m = (a + b) / 2; k = K = 0
            for t in range(n):
                while cum[k + 1] <= m + t: k += 1
                K += p[k] in A
            m0 += (K == 0) * (b - a); m1 += K * (b - a); m2 += K * K * (b - a)
        c += 1
    return m1 / c, m2 / c - (m1 / c) ** 2, m0 / c

# 1. two-item effect and Rao's 1961 formula for four items, samples of two
T = F(1, 10)
chk('sizes .9 .9 .1 .1: P(miss both small) = 5/6 > .81', enum([9*T, 9*T, T, T], {2, 3})[2] == F(5, 6) > F(81, 100))
def rao(a, b, c, d):
    a, b = sorted((a, b)); c, d = sorted((c, d))       # Rao's convention: a <= b, c <= d
    far = a + b + c - 1 if a + d >= 1 else a            # the two items are not neighbours on the circle
    return F(2, 3) * max(F(0), a + b - 1) + F(1, 3) * far
ok = True; viol = tot = 0
for v in product(range(1, 11), repeat=4):
    if sum(v) != 20 or v[0] > v[1] or v[2] > v[3]: continue
    x = [F(t, 10) for t in v]
    # P(both of first two in sample) = P(neither of the last two in sample) when n = 2
    ok &= enum(x, {2, 3})[2] == rao(*x); tot += 1; viol += rao(*x) > x[0] * x[1]
chk('Rao (1961) formula = enumeration, all four-item sizes in tenths', ok, f'{viol} of {tot} pairs exceed the product')
ok = True
for I in range(2, 9):
    for v in product(range(1, I + 1), repeat=3):
        if sum(v) % I: continue
        x = [F(t, I) for t in v]
        for A in ({0, 1}, {0, 2}, {1, 2}, {0, 1, 2}):
            pr = F(1)
            for i in A: pr *= 1 - x[i]
            ok &= enum(x, A)[2] <= pr
chk('three items: product bound never fails on the grid', ok)
x = [T, T, 2*T, 2*T, 5*T, 9*T]; A = {0, 1, 2, 3}   # n=2, so missing A = selecting {.5,.9}
chk('example printed by Correa et al.: .46 > .45', enum(x, A)[2] == F(46, 100))

# 2. closed form for n items K/(K+1) and n items 1/(K+1)
def closed(n, K): return sum((4 * cos(pi * j / (K + 2)) ** 2) ** n for j in range(1, (K + 3) // 2)) / ((K + 1) * comb(2*n - 1, n))
ok = all(abs(closed(n, K) - float(enum([F(K, K+1)] * n + [F(1, K+1)] * n, set(range(n, 2*n)))[2])) < 1e-12 for n in (2, 3, 4) for K in (1, 2, 3, 4))
chk('closed form = enumeration', ok); chk('31 of 900 and 31 of 100: .1527', abs(closed(31, 9) - .1527) < 5e-5, closed(31, 9))

# 3. literal simulation of the selection
rng = np.random.default_rng(11)
def sim(val, A, n, R):
    val = np.asarray(val, float); I = val.sum() / n; N = len(val); k = np.arange(n) * I; Ks = np.empty(R); c = 0
    for r in range(R):
        p = rng.permutation(N); cu = np.cumsum(val[p]); a = A[p]
        Ks[r] = a[np.minimum(np.searchsorted(cu, k + rng.random() * I, side='right'), N - 1)].sum()
        c += not a[np.minimum(np.searchsorted(cu, k + rng.random(n) * I, side='right'), N - 1)].any()
    return (Ks == 0).mean(), c / R, Ks
B = lambda a, m: np.r_[np.zeros(a, bool), np.ones(m, bool)]
s, c, _ = sim([900] * 31 + [100] * 31, B(31, 31), 31, 20000)
chk('31+31 simulated', abs(s - .1527) < 4 * sqrt(.13 / 20000) and c < .05, f'one start {s:.4f}, one point per interval {c:.4f}')

# 4. lower bound (Theorem 1): a limit LOW*sqrt(n) must fail; n large items, 40n small misstated ones
chk('Massart constant', sqrt(log(2) / 2) + sqrt(pi / 8) * erfc(sqrt(log(2))) < .739)
def kuiper(n, R):
    U = np.sort(rng.random((R, n)), 1); i = np.arange(n); return ((i + 1) / n - U).max(1) + (U - i / n).max(1)
for n in (16, 64, 196):
    lam = LOW * sqrt(n) * 1.0001; m = 40 * n
    s, _, _ = sim(np.r_[np.full(n, (n - lam) / n), np.full(m, lam / m)], B(n, m), n, 4000)
    v = kuiper(n, 40000); lim = np.maximum(1 - lam * v, 0).mean()
    chk(f'limit {LOW:.3f} sqrt(n) fails at n={n}: P(miss) > .05', s > .05 + 3 * sqrt(.05 / 4000), f'P={s:.3f}, Kuiper value {lim:.3f}')
    chk(f'  and agrees with E(1-lam V)+', lim - 4 * sqrt(.25 / 4000) - .01 < s < lim + .06)
# exact count in integers (remark after Theorem 1): 10 correct items of 699/1000 and 3010 wrong items of 1/1000, 3.01 intervals
def trace(n, b, r):                          # trace of T^n, T = 1[j <= i + r], 0 <= i, j < b
    tot = 0
    for a in range(b):
        v = [0] * b; v[a] = 1
        for _ in range(n):
            tail = list(accumulate(reversed(v)))[::-1]; v = [tail[max(0, j - r)] for j in range(b)]
        tot += v[a]
    return tot
chk('same count as the closed form for 31+31', trace(31, 9, 1) * 10**6 // (10 * comb(61, 31)) == int(closed(31, 9) * 10**6))
tr, den = trace(10, 699, 301), 1000 * comb(3019, 9)
chk('n=10: 3.01 intervals missed with probability > .05, exactly', 20 * tr > den, tr / den)

# 5. variance identity and the bounds behind Theorem 2
gx, gw = np.polynomial.legendre.leggauss(120); W = (gx + 1) / 2; GW = gw / 2
def dprod(z):
    P = np.ones(len(W), complex); D = np.zeros(len(W), complex)
    for t in z: D = D * (1 + W * t) + P * t; P = P * (1 + W * t)
    return D
def I_h(h, x, a):
    z = np.exp(2j * pi * h * x) - 1; return float((GW @ (dprod(z[a]) * dprod(z[~a]))).real)
def var_id(x, a, H): return IDF * sum(I_h(h, x, a) / (2 * pi**2 * h * h) for h in range(1, H + 1))
ok = True; worst = 0
for xs in ([9, 9, 1, 1], [4, 4, 10, 11, 11], [6, 9, 10, 11, 4, 20], [3, 17, 8, 12, 1, 19]):
    x = [F(t, 20) for t in xs] if sum(xs) % 20 == 0 else [F(t, sum(xs) // 2) for t in xs]
    for r in (1, 2, 3):
        for A in list(combinations(range(len(x)), r))[::3]:
            e = enum(x, set(A)); xf = np.array([float(t) for t in x]); a = np.isin(np.arange(len(x)), A)
            d = abs(float(e[1]) - var_id(xf, a, 300)); worst = max(worst, d); ok &= d < .004
chk('variance identity = enumeration (series cut at 300)', ok, f'largest gap {worst:.4f}')
ok = True; r1 = 0; r2 = 0
for _ in range(40):
    N = int(rng.integers(4, 60)); x = rng.random(N) ** rng.choice([.1, 1, 4]); x = np.minimum(x, 1)
    n = max(1, int(x.sum())); x *= n / x.sum(); a = rng.random(N) < rng.choice([.2, .5])
    if x.max() > 1 or a.all() or not a.any(): continue
    V = 0
    for h in range(1, 41):
        i = I_h(h, x, a); S = (np.sin(pi * h * x) ** 2).sum(); Nh = (x > 1 / (4 * h)).sum()
        r1 = max(r1, abs(i) / (89 * S + 58 * Nh + 1e-9)); V += i / (2 * pi**2 * h * h)
    r2 = max(r2, V / n)
chk('|I_h| <= 89 S_h + 58 N_h on random populations', r1 <= 1, f'largest ratio {r1:.4f}')
chk(f'Var K <= {UPP} n on random populations', r2 <= UPP, f'largest Var/n {r2:.3f}')
def var_two(n, lam, M, m, H=1500, Q=3000):   # M equal correct, m equal misstated items
    w = (np.arange(Q) + .5) / Q; t = 0
    for h in range(1, H + 1):
        zs = np.exp(2j*pi*h*(n-lam)/M) - 1; zr = np.exp(2j*pi*h*lam/m) - 1
        t += (m*zr*(1+w*zr)**(m-1) * M*zs*(1+w*zs)**(M-1)).mean().real / (2*pi**2*h*h)
    return IDF * t
r = [var_two(n, l * sqrt(n), n, 40 * n) / n for n in (25, 100, 400) for l in (.5, 1, 2)]
chk(f'Var K <= {UPP} n in the lower-bound family', max(r) <= UPP, [round(t, 3) for t in r])
_, _, Ks = sim(np.r_[np.full(100, .9), np.full(4000, .0025)], B(100, 4000), 100, 4000)
chk('identity = simulated variance, n=100', abs(Ks.var() / var_two(100, 10, 100, 4000) - 1) < .15, f'{Ks.var():.1f} and {var_two(100,10,100,4000):.1f}')
chk('Cantelli step: 19*42 <= 28.3^2', 19 * 42 <= 28.3 ** 2)

# 6. worked example (interval 10,000, sample 60, total 600,000; 312 wrong claims of 100 = 3.12 intervals)
claims = np.full(312, 100.)
for name, L, lo, hi in (('60 grants of 9,480', np.full(60, 9480.), .45, .50), ('120 grants of 4,740', np.full(120, 4740.), .24, .285),
                        ('120 grants, sd 5%', rng.normal(1, .05, 120), .11, .18), ('120 grants, sd 20%', rng.normal(1, .2, 120), .03, .06)):
    L = L * 568800 / L.sum(); s, c, _ = sim(np.r_[L, claims], B(len(L), 312), 60, 8000)
    chk(name, lo < s < hi and c < .05 and L.max() < 10000, f'one start {s:.3f}, one point per interval {c:.3f}')
L = np.exp(rng.normal(0, 1, 3000)); L *= 600000 / L.sum(); A = np.zeros(3000, bool); o = np.argsort(L); A[o[np.cumsum(L[o]) <= 31200]] = True
s, c, _ = sim(L, A, 60, 6000); chk('ordinary skewed ledger, smallest items wrong: no excess', s < .0498 + 4 * sqrt(.05 / 6000) and L.max() < 10000, f'{s:.3f} and {c:.3f}')
print('FAILED' if bad else 'all checks passed', bad); sys.exit(bool(bad))
