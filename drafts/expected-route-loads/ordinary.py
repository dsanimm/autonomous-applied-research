"""Size of the effect in ordinary cases: optima under detour-to-depot by exhaustive dynamic programming in floating point, 11 customers, 10 t truck, 0.5 t units.
Customers uniform in a 60 km x 60 km square, depot in the middle. Prints the cost increase caused by the expected-load rule."""
import math, random, sys
import numpy as np
Q = 20; n = 11; FULL = (1 << n) - 1
def law_cv(mean, cv):                                  # gamma density at 0.5, 1, ..., 60 t, normalised; mean and spread are targets and can come out slightly different
    k = 1 / cv ** 2; x = np.arange(0, 121); p = np.where(x > 0, x ** (k - 1.0) * np.exp(-x * k / mean), 0.0); return p / p.sum()
def law_rare(mean, size):                              # an order of fixed size or nothing
    p = np.zeros(121); p[size] = mean / size; p[0] += 1 - mean / size; return p
def optimum(P, laws):
    D = [[math.dist(a, b) for b in P] for a in P]; L = 121 * 4; mu = [float(p @ np.arange(121)) for p in laws]
    tail = [None] * (FULL + 1); sums = {0: np.eye(1, 1)[0]}; exF = np.zeros(FULL + 1); m = np.zeros(FULL + 1)
    def crossings(pmf): x = np.arange(len(pmf)); return float(pmf @ np.maximum(-(-x // Q) - 1, 0))
    for S in range(1, FULL + 1):                       # expected number of failures on a route depends only on the set served so far; tails after the last entry > 1e-13 are dropped
        j = (S & -S).bit_length() - 1; pmf = np.convolve(sums[S & (S - 1)], laws[j]); nz = np.nonzero(pmf > 1e-13)[0][-1]; sums[S] = pmf[:nz + 1]
        exF[S] = crossings(sums[S]); m[S] = m[S & (S - 1)] + mu[j]
    H = np.full((FULL + 1, n), np.inf); R = np.full(FULL + 1, np.inf)
    for S in range(1, FULL + 1):
        for j in range(n):
            if S >> j & 1:
                T = S ^ (1 << j); base = D[0][j + 1] if T == 0 else min(H[T, i] + D[i + 1][j + 1] for i in range(n) if T >> i & 1)
                H[S, j] = base + 2 * D[0][j + 1] * (exF[S] - exF[T])
        R[S] = min(H[S, j] + D[j + 1][0] for j in range(n) if S >> j & 1)
    out = []
    for cap in (np.inf, Q + 1e-9):
        r = np.where(m <= cap, R, np.inf); V = np.zeros(FULL + 1)
        for S in range(1, FULL + 1):
            low = S & -S; rest = S ^ low; best = np.inf; T = rest
            while True:
                x = r[T | low] + V[rest ^ T]
                if x < best: best = x
                if T == 0: break
                T = (T - 1) & rest
            V[S] = best
        out.append(V[FULL])
    return out
rnd = random.Random(1)
cases = {'means 1-4 t, spread 30%': lambda: law_cv(rnd.uniform(2, 8), .3), 'means 2-6 t, spread 30%': lambda: law_cv(rnd.uniform(4, 12), .3),
         'means 2-6 t, spread 80%': lambda: law_cv(rnd.uniform(4, 12), .8), 'means 5.1-6 t, spread 10%': lambda: law_cv(rnd.uniform(10.2, 12), .1),
         'order of 10.5 t with probability 0.55': lambda: law_rare(.55 * 21, 21)}
for name, f in cases.items():
    z = []
    for _ in range(12):
        P = [(0, 0)] + [(rnd.uniform(-30, 30), rnd.uniform(-30, 30)) for _ in range(n)]; V, E = optimum(P, [f() for _ in range(n)]); z.append((E / V, V, E))
    r = sorted(x[0] for x in z); print('%-40s increase: median %.1f%%, largest %.1f%%; mean cost %.0f -> %.0f km' % (name, 100 * (np.median(r) - 1), 100 * (r[-1] - 1), np.mean([x[1] for x in z]), np.mean([x[2] for x in z])), flush=True)
