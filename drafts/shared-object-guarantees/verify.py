"""Checks for paper.tex. Standard library + NumPy/SciPy, one thread, under a minute. Exit code 0 only if every check passes.
  python -B verify.py                     all checks
  python -B verify.py --plant threshold   alters Theorem 3 to "three varying objects still split": must fail
  python -B verify.py --plant threshold1  alters Theorem 3 to "two varying objects need not split": must fail
  python -B verify.py --plant surcharge   alters the three-object formula (wrong constant): must fail
Random tests use finite type sets; the proofs, not these tests, cover infinite type sets."""
import os, sys, random, itertools
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
PLANT = sys.argv[2] if len(sys.argv) == 3 and sys.argv[1] == "--plant" else None
LIMIT = {"threshold": 3, "threshold1": 1}.get(PLANT, 2)      # Theorem 3: all tight guarantees split iff at most LIMIT objects vary
CONST = 0 if PLANT == "surcharge" else 1
rnd = random.Random(7)

def need(ok, msg):
    if not ok: print("FAIL:", msg); sys.exit(1)

def bundles(m): return range(1 << m)
def val(x, B): return sum(x[a] for a in range(len(x)) if B >> a & 1)          # additive value of bundle B
def divisions(m, n):
    out = set()
    for f in itertools.product(range(n), repeat=m):
        d = [0] * n
        for a, i in enumerate(f): d[i] |= 1 << a
        out.add(tuple(d))
    return sorted(out)

def tight(T, W, n):
    """random tight guarantee, exact: start from a valid one, lower each type once as far as all profiles allow"""
    prof = list(itertools.combinations_with_replacement(range(len(T)), n)); w = {p: W([T[i] for i in p]) for p in prof}
    by = [[p for p in prof if i in p] for i in range(len(T))]
    g = [F(rnd.randint(0, 12), 2) for _ in T]; s = max(w[p] - sum(g[i] for i in p) for p in prof) / n; g = [v + s for v in g]
    order = list(range(len(T))); rnd.shuffle(order)
    for i in order: g[i] = max((w[p] - sum(g[j] for j in p if j != i)) / p.count(i) for p in by[i])
    need(all(sum(g[i] for i in p) >= w[p] for p in prof), "greedy result not a guarantee")
    need(all(any(sum(g[i] for i in p) == w[p] for p in by[i]) for i in range(len(T))), "greedy result not tight")
    return g

def Wadd(ps): return sum(max(c) for c in ps and zip(*ps))
def separable(T, g):
    """exact test that g on the product set T is a sum of functions of single coordinates"""
    G = dict(zip(T, g)); z = T[0]
    return all(G[x] - G[z] == sum(G[z[:a] + (x[a],) + z[a+1:]] - G[z] for a in range(len(z))) for x in T)

def surcharge(x, n, p, D):                     # three objects, prices p, surcharge D once if two or more are taken
    return F(sum(p) + CONST * D) / n + max(val(x, B) - val(p, B) - (D if bin(B).count("1") >= 2 else 0) for B in bundles(3))

# --- Theorem 1 and Theorem 2: arbitrary type sets, arbitrary (not only additive) valuations, signs allowed
def check_form():
    c = 0
    for m, n, reps in ((1, 2, 30), (1, 3, 30), (2, 2, 60), (2, 3, 60), (2, 4, 15), (3, 2, 60), (3, 3, 25)):
        D = divisions(m, n)
        for _ in range(reps):
            T = list({(0,) + tuple(rnd.randint(-5, 9) for _ in range((1 << m) - 1)) for _ in range(rnd.randint(1, 6))})
            W = lambda ps: F(max(sum(v[B] for v, B in zip(ps, d)) for d in D))
            g = tight(T, W, n); t = [max(v[B] - gv for v, gv in zip(T, g)) for B in bundles(m)]
            need(all(sum(t[B] for B in d) <= 0 for d in D), "price budget")
            need(all(gv == max(v[B] - t[B] for B in bundles(m)) for v, gv in zip(T, g)), "Theorem 1: g is not g_t")
            if m == 2:
                p = (t[1] - t[0], -n * t[0] - t[1] + t[0])
                need(all(gv == F(sum(p)) / n + max(v[B] - val(p, B) for B in bundles(2)) for v, gv in zip(T, g)), "Theorem 2")
            c += 1
    print("Theorems 1, 2:", c, "random tight guarantees on arbitrary type sets")

# --- Theorem 3: the number of varying objects decides
def check_threshold():
    for d in range(0, 5):
        found = 0
        for _ in range(12 if d < 4 else 4):
            n = rnd.choice((2, 3)); k = max(d, 1) + (d < 4 and rnd.random() < .5)
            sets = [sorted(rnd.sample(range(-4, 8), rnd.choice((2, 3)) if d < 3 else 2)) for _ in range(d)]
            if d >= 3 and n == 2: sets[0] = sorted(rnd.sample(range(-4, 8), 3))
            sets += [[rnd.randint(-4, 7)] for _ in range(k - d)]
            T = list(itertools.product(*sets))
            if d < 3:
                for _ in range(6): found += not separable(T, tight(T, lambda ps: F(Wadd(ps)), n))
            else:                                   # the explicit function of the proof, on any three varying objects
                lo = [s[0] for s in sets]; D = min(s[-1] - s[0] for s in sets[:3])
                g = [surcharge(x[:3], n, lo[:3], D) + sum(F(s[0], n) + max(x[a] - s[0], 0) for a, s in enumerate(sets) if a >= 3) for x in T]
                best = {x: None for x in T}; gd = dict(zip(T, g))
                for ps in itertools.combinations_with_replacement(T, n):
                    gap = sum(gd[x] for x in ps) - Wadd(ps); need(gap >= 0, "explicit function is not a guarantee")
                    for x in ps: best[x] = gap if best[x] is None else min(best[x], gap)
                need(all(v == 0 for v in best.values()), "explicit function is not tight")
                found += not separable(T, g)
        need((found == 0) == (d <= LIMIT), f"Theorem 3: {d} varying objects, non-splitting tight guarantees found: {found}, claimed limit {LIMIT}")
        print("Theorem 3:", d, "varying objects, non-splitting found:", found)

# --- Theorem 5 (parameters), Propositions 6 and 7
def check_parameters():
    for n, reps in ((2, 60), (3, 25)):
        H = (3, 4, 6); T = [tuple(h if C >> a & 1 else 0 for a, h in enumerate(H)) for C in bundles(3)] + [(1, 2, 5), (3, 1, 3)]
        D = divisions(3, n)
        for _ in range(reps):
            g = tight(T, lambda ps: F(Wadd(ps)), n); t = [max(val(x, B) - v for x, v in zip(T, g)) for B in bundles(3)]
            need(all(t[B] == val(H, B) - g[B] for B in bundles(3)), "t(B) = H(B) - g(corner B)")
            need(all(0 <= t[B | 1 << a] - t[B] <= H[a] for B in bundles(3) for a in range(3) if not B >> a & 1), "increments")
            need(all(any(B in d and sum(t[C] for C in d) == 0 for d in D) for B in bundles(3)), "zero-sum division")
            p = [t[1 << a] - t[0] for a in range(3)]; s = t[7] - t[0] - sum(p)
            need(all(v == surcharge(x, n, p, s) for x, v in zip(T, g)) and (n == 2 or s >= 0) and all(0 <= q + s <= h for q, h in zip(p, H)), "three-object form")
    for m in range(1, 6):
        full = (1 << m) - 1; e = F(1, 4)
        psi = lambda k: F(k) if 2 * k == m or k in (0, m) else k - e if 2 * k < m else k + e
        for n in (2, 3):
            t = [psi(bin(B).count("1")) - F(m, n) for B in bundles(m)]; rows = []
            for d in divisions(m, n):
                s = sum(t[B] for B in d); need(s <= 0, "interior point violates the budget")
                if s == 0: rows.append([d.count(B) for B in bundles(m)])
            need(all(0 < t[B | 1 << a] - t[B] < 2 for B in bundles(m) for a in range(m) if not B >> a & 1), "interior increments")
            need((1 << m) - np.linalg.matrix_rank(np.array(rows, float)) == (m if m <= 2 else 1 << (m - 1)), "dimension")
    print("Theorem 5, Propositions 6, 7: price conditions, three-object form, dimension 2^(m-1) for m <= 5")

# --- distances
def dist(T, g, tight_n=None):
    """sup-distance from g to separable functions on T (linear program)"""
    m = len(T[0]); idx = {}; 
    for x in T:
        for a in range(m): idx.setdefault((a, x[a]), len(idx))
    A = np.zeros((len(T), len(idx)))
    for r, x in enumerate(T):
        for a in range(m): A[r, idx[a, x[a]]] = 1
    b = np.array([float(v) for v in g]); o = np.ones((len(T), 1))
    r = linprog(np.r_[np.zeros(len(idx)), 1], A_ub=np.block([[A, -o], [-A, -o]]), b_ub=np.r_[b, -b], bounds=(None, None), method="highs")
    return r.fun
def check_distance():
    cube = list(itertools.product((0, 1), repeat=3)); grid = list(itertools.product((0, F(1, 4), F(1, 2), F(3, 4), 1), repeat=3))
    for n in (2, 3, 5):
        g = [surcharge(x, n, (0, 0, 0), 1) for x in cube]
        need(abs(dist(cube, g) - .25) < 1e-9, "distance 1/4 to separable functions")
        lam = F(1, 2) if n == 2 else F(1, 3); want = F(1, 4) if n == 2 else F(1, 3)
        far = max(abs(surcharge(x, n, (0, 0, 0), 1) - sum(lam / n + max(x[a] - lam, 0) for a in range(3))) for x in grid)
        need(far == want, "nearest tight splitting guarantee")
        q = np.linspace(0, 1, 13); low = min(max(abs(float(v) - sum(p / n + max(x[a] - p, 0) for a, p in enumerate(ps))) for x, v in zip(cube, g)) for ps in itertools.product(q, repeat=3))
        need(low >= float(want) - 1e-9, "some splitting guarantee is closer")
    six = list(itertools.product((0, 1), repeat=6)); g = [surcharge(x[:3], 3, (0,)*3, 1) + surcharge(x[3:], 3, (0,)*3, 1) for x in six]
    need(abs(dist(six, g) - .5) < 1e-9, "two triples: distance 2/4")
    top = sum((-1) ** bin(B).count("1") * (bin(B).count("1") >= 3) for B in bundles(5)); need(abs(top) == 6, "majority schedule, m = 5")
    print("Propositions 6, 8: distances 1/4 and 1/3, growth with the number of objects")

# --- averages: best caps for a known law of types
def best_caps(T, w, n):
    """least n * E g over all guarantees, by Theorem 1 a program in 2^m prices; and over splitting ones"""
    m = len(T[0]); N = len(T); K = 1 << m; A, b = [], []
    for r, x in enumerate(T):
        for B in bundles(m): row = np.zeros(N + K); row[r] = row[N + B] = -1; A.append(row); b.append(-val(x, B))
    for d in {tuple(sorted(d)) for d in divisions(m, n)}:
        row = np.zeros(N + K)
        for B in d: row[N + B] += 1
        A.append(row); b.append(0)
    r = linprog(np.r_[w, np.zeros(K)], A_ub=np.array(A), b_ub=b, bounds=(None, None), method="highs")
    s = sum(min(p / n + sum(q * max(x[a] - p, 0) for q, x in zip(w, T)) for p in {x[a] for x in T}) for a in range(m))
    return n * r.fun, n * s
def check_average():
    T = [(0, 0, 0), (90, 90, 0), (90, 0, 90), (0, 90, 90)]
    for n, w in ((2, [1/4] * 4), (3, [1/2, 1/6, 1/6, 1/6])):
        a, s = best_caps(T, w, n); need(abs(a - 225) < 1e-6 and abs(s - 270) < 1e-6, "worked example 225 against 270")
        ex = n * sum(q * float(surcharge(x, n, (0, 0, 0), 90)) for q, x in zip(w, T)); need(abs(ex - 225) < 1e-9, "the example formula attains 225")
    need(sum(Wadd(p) for p in itertools.product(T, repeat=2)) / 16 == 202.5, "average surplus 202.5")
    for n in (2, 3):                                  # independent objects: nothing to gain
        laws = [(sorted(rnd.sample(range(0, 20), 3)), [rnd.random() for _ in range(3)]) for _ in range(3)]
        T2 = list(itertools.product(*[v for v, _ in laws])); w = [np.prod([q[v.index(c)] / sum(q) for c, (v, q) in zip(x, laws)]) for x in T2]
        a, s = best_caps(T2, w, n); need(abs(a - s) < 1e-7, "independent objects should give equality")
    print("Proposition 9: worked example 225 against 270; no gain with independent objects")

check_form(); check_threshold(); check_parameters(); check_distance(); check_average(); print("ALL CHECKS PASSED")
