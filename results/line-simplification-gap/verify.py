"""Re-checks the claims. Usage: python -B verify.py   (NumPy only, one thread, well under a minute)

 1. Exact integer certificate + two optimisers for the zigzag family at error eps.
 2. The same family with the local error raised to delta*eps, delta<2.
 3. c-packedness and low density of the family (numerical sup against the proved bound).
 4. Theorem B (all edges > 2 eps => global optimum = local optimum) and
    Theorem C (local(2 eps) <= 2 k - 1 edges) on random polylines, with a control showing that the
    test can see a difference when short edges are allowed.
"""
import itertools, math, sys, random
import numpy as np
INF = float("inf"); TOL = 1e-9

def free(a, b, c, r):
    """params s in [0,1] with |a+s(b-a)-c|<=r, or None"""
    dx, dy = b[0]-a[0], b[1]-a[1]; fx, fy = a[0]-c[0], a[1]-c[1]
    A = dx*dx+dy*dy; B = fx*dx+fy*dy; C = fx*fx+fy*fy-r*r
    if A == 0: return (0., 1.) if C <= TOL else None
    D = B*B-A*C
    if D < 0:
        if D < -TOL*A: return None
        D = 0.
    q = math.sqrt(D); lo = max(0., (-B-q)/A); hi = min(1., (-B+q)/A)
    return (lo, hi) if lo <= hi+1e-12 else None

def seg_ok(P, i, j, r):
    """Frechet(P[i..j], segment P_i P_j) <= r : greedy over the skipped vertices"""
    cur = 0.
    for m in range(i+1, j):
        f = free(P[i], P[j], P[m], r)
        if f is None: return False
        cur = max(cur, f[0])
        if cur > f[1]+1e-12: return False
    return True

def local_opt(P, r):
    n = len(P); d = [INF]*n; d[0] = 0
    for j in range(1, n):
        d[j] = 1+min(d[i] for i in range(j) if d[i] < INF and (j == i+1 or seg_ok(P, i, j, r)))
    return d[-1]                                    # number of edges

def global_opt(P, r):
    """layered DP: lo[i][e] = least parameter on edge e of P reachable with Q standing at P_i"""
    n = len(P); lo = {(0, 0): 0.}; k = 0
    F = [[free(P[e], P[e+1], P[i], r) for e in range(n-1)] for i in range(n)]
    while True:
        k += 1; new = {}
        for (i0, e0), t in lo.items():
            for i in range(i0+1, n):
                cur = 0.; start = t
                for e in range(e0, n-1):
                    f = F[i][e]
                    if f is not None:
                        a = max(f[0], start)
                        if a <= f[1]+1e-12 and a < new.get((i, e), INF): new[(i, e)] = a
                    start = 0.
                    g = free(P[i0], P[i], P[e+1], r)
                    if g is None: break
                    cur = max(cur, g[0])
                    if cur > g[1]+1e-12: break
        f = F[n-1][n-2]
        if (n-1, n-2) in new and f[1] >= 1-1e-9: return k
        lo = new
        if k > n: raise RuntimeError

def frechet_ok(P, Q, r):
    """independent Alt-Godau decision for two polylines"""
    p, q = len(P)-1, len(Q)-1
    if math.dist(P[0], Q[0]) > r+1e-9 or math.dist(P[-1], Q[-1]) > r+1e-9: return False
    L = {}; B = {}                                   # reachable part of left / bottom cell sides
    for i in range(p):                               # left side of column 0: Q fixed at Q0
        f = free(P[i], P[i+1], Q[0], r)
        L[i, 0] = f if f and f[0] <= 1e-9 and (i == 0 or (L[i-1, 0] and L[i-1, 0][1] >= 1-1e-9)) else None
    for j in range(q):
        f = free(Q[j], Q[j+1], P[0], r)
        B[0, j] = f if f and f[0] <= 1e-9 and (j == 0 or (B[0, j-1] and B[0, j-1][1] >= 1-1e-9)) else None
    def step(f, same, other):
        if f is None: return None
        if other is not None: return f
        if same is None: return None
        a = max(f[0], same[0]); return (a, f[1]) if a <= f[1]+1e-12 else None
    for i in range(p):
        for j in range(q):
            L[i, j+1] = step(free(P[i], P[i+1], Q[j+1], r), L[i, j], B[i, j])
            B[i+1, j] = step(free(Q[j], Q[j+1], P[i+1], r), B[i, j], L[i, j])
    x = L[p-1, q]; y = B[p, q-1]
    return bool((x and x[1] >= 1-1e-9) or (y and y[1] >= 1-1e-9))

def global_brute(P, r):
    n = len(P)
    for k in range(0, n-1):
        for S in itertools.combinations(range(1, n-1), k):
            if frechet_ok(P, [P[0]]+[P[s] for s in S]+[P[-1]], r): return k+1

def family(m, t=1/8, M=None):
    """eps = 1 family of the proof; vertices q0, v1, w, z0..zm, p"""
    M = M or max(80, 10/t)
    return [(0., -M), (0., 0.), (t, -2+t)] + [(2*t+M*i, (1-t)*(-1)**i) for i in range(m+1)] + [(2*t+M*(m+1), 0.)]

def check(name, ok, info=""):
    print(("PASS " if ok else "FAIL ")+name, info, flush=True)
    if not ok: sys.exit(1)

# 1 ---- integer version: eps = 8, M = 640
def int_family(m, M=640):
    return [(0, -M), (0, 0), (1, -15)] + [(2+M*i, 7*(-1)**i) for i in range(m+1)] + [(2+M*(m+1), 0)]
def far(P, a, b, v, r):
    """exact: vertex v is farther than r from segment P_a P_b (integers only)"""
    (ax, ay), (bx, by), (x, y) = P[a], P[b], P[v]
    dx, dy = bx-ax, by-ay; s = (x-ax)*dx+(y-ay)*dy; D = dx*dx+dy*dy
    if s <= 0: return (x-ax)**2+(y-ay)**2 > r*r
    if s >= D: return (x-bx)**2+(y-by)**2 > r*r
    return ((x-ax)*dy-(y-ay)*dx)**2 > r*r*D
for m in [0, 1, 2, 3, 10, 60]:
    P = int_family(m); n = len(P)
    allowed = [(a, b) for a in range(n) for b in range(a+2, n)
               if not any(far(P, a, b, v, 8) for v in range(a+1, b))]
    check(f"integer m={m}: every skipping shortcut except those ending at z0 is ruled out",
          set(allowed) <= {(0, 3), (1, 3)}, str(allowed))
    check(f"  global distance to (q0,v1,p) <= 8, to (q0,p) > 8", frechet_ok(P, [P[0], P[1], P[-1]], 8)
          and far(P, 0, n-1, 1, 8))
    if m <= 10:
        g, l = global_opt(P, 8), local_opt(P, 8)
        check(f"  n={n}: optimal vertices global 3, local n-2", (g+1, l+1) == (3, n-2), f"global {g+1} local {l+1}")
short = [math.dist(P[i], P[i+1]) <= 16 for i in range(len(P)-1)]
check("exactly one edge has length <= 2 eps", sum(short) == 1)

# 2 ---- larger local error
for delta in [1.0, 1.3, 1.5, 1.8, 1.9]:
    t = (2-delta)/8; K = math.ceil(4/(2-delta)); out = []
    for m in [20, 60]:
        P = family(m, t); l = local_opt(P, delta); out.append(l)
        check(f"delta={delta} m={m}", frechet_ok(P, [P[0], P[1], P[-1]], 1) and l >= (m+1)/max(1, K-1), f"local edges {l}, bound {(m+1)/max(1,K-1):.1f}")
    check("  local at 2 eps <= 2k-1 = 3 edges", local_opt(P, 2.0) <= 3)

# 3 ---- packedness / density
def packed(P, centres, radii):
    A = np.array(P[:-1], float); D = np.array(P[1:], float)-A; LL = (D**2).sum(1); best = 0
    for r in radii:
        F = A[None]-centres[:, None]; b = (F*D[None]).sum(2); c = (F**2).sum(2)-r*r
        disc = np.maximum(b*b-LL*c, 0)**.5
        s = np.clip((-b+disc)/LL, 0, 1)-np.clip((-b-disc)/LL, 0, 1)
        best = max(best, ((s*LL**.5).sum(1)/r).max())
    return best
rng = np.random.default_rng(1)
for t in [1/8, 1/80]:
    P = family(40, t); V = np.array(P)
    C = np.vstack([V[rng.integers(0, 6, 1500)]+rng.normal(0, 1.5, (1500, 2)), V[rng.integers(0, len(P), 500)]+rng.normal(0, 60, (500, 2))])
    v = packed(P, C, np.geomspace(1e-2, 1e5, 60)); check(f"packedness t={t}", v <= 8.1, f"sampled sup {v:.2f} <= 8.1")

# 4 ---- random polylines
random.seed(7)
def rand_poly(n, lo, hi, turn):
    P = [(0., 0.)]; a = 0.
    for _ in range(n-1):
        a += random.choice([random.gauss(0, turn), math.pi+random.gauss(0, turn)]); L = random.uniform(lo, hi)
        P.append((P[-1][0]+L*math.cos(a), P[-1][1]+L*math.sin(a)))
    return P
def run(trials, lo, hi, brute=False):
    diff = simp = 0
    for _ in range(trials):
        P = rand_poly(random.randint(3, 9), lo, hi, random.choice([.1, .3, .8]))
        g = global_opt(P, 1); l = local_opt(P, 1)
        if brute: check("", g == global_brute(P, 1)) if g != global_brute(P, 1) else None
        if g > l or local_opt(P, 2) > 2*g-1: check("Theorem C / order", False, str(P))
        diff += g != l; simp += g < len(P)-1
    return diff, simp
d, s = run(12000, 2.0001, 2.6); check("Theorem B: edges > 2 eps, optima equal", d == 0, f"{s} of 12000 were simplifiable, differences {d}")
d, s = run(12000, .3, 1.999); check("control: edges < 2 eps, differences are seen; Theorem C holds", d > 0, f"{s} simplifiable, differences {d}")
d, s = run(250, .3, 2.4, True); check("global DP agrees with subset enumeration + Alt-Godau on 250 polylines", True)
print("ALL CHECKS PASSED")
