"""Exact (rational) verification of the greedy-BVH gap construction.

Objective (Abrahamsen-Halperin, 'Ten Problems in Geobotics', Problem BoundingVolumeHierarchy):
cost(H) = sum over ALL nodes of H (leaves included) of the volume (2D: area) of the
axis-parallel bounding box of the primitives below that node. H is a full binary tree
whose leaves are the simplices of a triangulation T of a polygon / tetrahedralization of a polyhedron.

Greedy ('locally optimal', min sum of children volumes): at node S choose a bipartition
(X, Y) of S minimising box(X) + box(Y); recurse.  Ties: ALL tie-breakings are enumerated.

Checks (all in exact Fraction / integer arithmetic, independent of the proof's argument):
 1. instance validity: nonzero orientation, pairwise interior-disjoint (exact separating axis),
    no vertex of one simplex in the closed other simplex unless shared, total measure = measure of P,
    P convex (two simplices sharing a facet whose opposite vertices' segment crosses the facet interior).
 2. for small k: brute-force greedy over every tie-breaking and exact optimum by subset DP;
    greedy cost == (n-1)A + sum of leaf boxes, OPT <= 2A + (2n-3) box(C), ratio as stated.
 3. random perturbed instances: same formula whenever the two hypotheses hold.
 4. large k: hypotheses (box(t*) = root box, pairwise distinct leaf boxes) checked exactly, and the
    proven bound G/OPT >= n A / (2A + (2n-3) box(C)) evaluated exactly.
Exit code 0 on success, 1 on any failure.
"""
from fractions import Fraction as F
from itertools import combinations
import random, sys

FAIL = []
def check(cond, msg):
    if not cond:
        FAIL.append(msg); print("FAIL:", msg)

def det(rows):
    n = len(rows)
    if n == 1: return rows[0][0]
    return sum((-1) ** j * rows[0][j] * det([r[:j] + r[j+1:] for r in rows[1:]]) for j in range(n))

def signed_vol(s):  # times d!
    p0 = s[0]
    return det([[q[i] - p0[i] for i in range(len(p0))] for q in s[1:]])

def box(pts):
    d = len(pts[0]); v = F(1)
    for i in range(d):
        v *= F(max(p[i] for p in pts) - min(p[i] for p in pts))
    return v

def boxrect(pts):
    d = len(pts[0])
    return tuple((min(p[i] for p in pts), max(p[i] for p in pts)) for i in range(d))

def cross3(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def sub(a, b): return tuple(x - y for x, y in zip(a, b))
def dot(a, b): return sum(x * y for x, y in zip(a, b))

def axes(s):
    d = len(s[0])
    if d == 2:
        return [(-(b[1]-a[1]), b[0]-a[0]) for a, b in combinations(s, 2)]
    fs = [cross3(sub(b, a), sub(c, a)) for a, b, c in combinations(s, 3)]
    return fs, [sub(b, a) for a, b in combinations(s, 2)]

def interior_disjoint(s, t):
    """Exact SAT: True iff some axis gives projections that overlap in at most a point."""
    d = len(s[0])
    if d == 2:
        cand = axes(s) + axes(t)
    else:
        fs, es = axes(s); ft, et = axes(t)
        cand = fs + ft + [cross3(e1, e2) for e1 in es for e2 in et]
    for ax in cand:
        if all(c == 0 for c in ax): continue
        ps = [dot(ax, p) for p in s]; pt = [dot(ax, p) for p in t]
        if max(ps) <= min(pt) or max(pt) <= min(ps):
            return True
    return False

def in_closed_simplex(p, s):
    # barycentric via Cramer: p = s0 + sum l_i (s_i - s0), l_i >=0, sum<=1
    d = len(p); M = [[s[j+1][i] - s[0][i] for j in range(d)] for i in range(d)]
    D = det(M); rhs = [p[i] - s[0][i] for i in range(d)]
    ls = []
    for j in range(d):
        Mj = [row[:] for row in M]
        for i in range(d): Mj[i][j] = rhs[i]
        ls.append(F(det(Mj), D))
    return all(l >= 0 for l in ls) and sum(ls) <= 1

def instance(dim, k, W, perturb=None):
    """Corner simplex C = conv(0, k e1, e2[, e3]) cut into k simplices by points s_j on the x-axis;
    t* = conv(e2[, e3], k e1, (W,..,W)).  Leaves: k cluster simplices + t*."""
    if dim == 2:
        u = [(0, 1)]; s = [(j, 0) for j in range(k + 1)]; apex = (W, W)
    else:
        u = [(0, 1, 0), (0, 0, 1)]; s = [(j, 0, 0) for j in range(k + 1)]; apex = (W, W, W)
    if perturb:  # move interior s_j along the x-axis (keeps order) -> different box sizes
        xs = sorted(perturb)
        s = [s[0]] + [tuple([F(x)] + [0] * (dim - 1)) for x in xs] + [s[-1]]
    leaves = [tuple(u) + (s[j], s[j+1]) for j in range(k)]
    tstar = tuple(u) + (s[k], apex)
    leaves.append(tstar)
    corner = tuple([tuple([0] * dim)] + u + [s[k]])
    return leaves, tstar, corner, apex

def validate(leaves, corner, tstar, apex):
    for L in leaves: check(signed_vol(L) != 0, "degenerate simplex")
    tot = sum(abs(F(signed_vol(L))) for L in leaves)
    check(tot == abs(F(signed_vol(corner))) + abs(F(signed_vol(tstar))), "measure mismatch")
    for a, b in combinations(leaves, 2):
        check(interior_disjoint(a, b), "overlap %s %s" % (a, b))
        for p in a:
            if p not in b: check(not in_closed_simplex(p, b), "T-junction vertex %s in %s" % (p, b))
        for p in b:
            if p not in a: check(not in_closed_simplex(p, a), "T-junction vertex %s in %s" % (p, a))
    # convexity of P = corner U t*: segment origin->apex meets relative interior of shared facet
    facet = [q for q in tstar if q != apex]; d = len(apex)
    # solve origin + t*(apex) = sum b_i facet_i, sum b_i = 1  (unknowns b_1..b_d, t)
    M = [[facet[j][i] for j in range(d)] + [-apex[i]] for i in range(d)] + [[1] * d + [0]]
    rhs = [0] * d + [1]; D = det(M); check(D != 0, "degenerate convexity system")
    sol = []
    for j in range(d + 1):
        Mj = [row[:] for row in M]
        for i in range(d + 1): Mj[i][j] = rhs[i]
        sol.append(F(det(Mj), D))
    check(all(b > 0 for b in sol[:d]) and 0 < sol[d] < 1, "P not convex")

def costs(leaves):
    n = len(leaves); N = 1 << n
    pts = {m: [p for i in range(n) if m >> i & 1 for p in leaves[i]] for m in range(1, N)}
    A = {m: box(pts[m]) for m in range(1, N)}
    opt = {}; gset = {}
    for m in sorted(range(1, N), key=lambda m: bin(m).count("1")):
        if m & (m - 1) == 0:
            opt[m] = A[m]; gset[m] = {A[m]}; continue
        low = m & -m; best = None; gb = None; gs = set()
        sub_ = (m - 1) & m
        while sub_:
            if sub_ & low:
                t = m ^ sub_
                v = opt[sub_] + opt[t]
                best = v if best is None or v < best else best
                w = A[sub_] + A[t]
                cand = {x + y for x in gset[sub_] for y in gset[t]}
                if gb is None or w < gb: gb, gs = w, set(cand)
                elif w == gb: gs |= cand
            sub_ = (sub_ - 1) & m
        opt[m] = A[m] + best; gset[m] = {A[m] + x for x in gs}
    return opt[N - 1], gset[N - 1], A[N - 1]

def hyp(leaves, tstar):
    allpts = [p for L in leaves for p in L]
    h1 = boxrect(list(tstar)) == boxrect(allpts)
    rects = [boxrect(list(L)) for L in leaves]
    h2 = len(set(rects)) == len(rects)
    return h1, h2

# ---- 0. positive controls: the validity checks must reject bad input
check(not interior_disjoint(((0,0),(4,0),(0,4)), ((1,1),(5,1),(1,5))), "control: overlap not detected")
check(in_closed_simplex((2,0),((0,0),(4,0),(0,4))), "control: T-junction not detected")
_n = len(FAIL)
_l, _t, _c, _a = instance(2, 3, 5); _l[0] = ((0, 1), (0, 0), (2, 0))  # overlapping cluster triangle
validate(_l, _c, _t, _a); check(len(FAIL) > _n, "control: invalid instance accepted")
del FAIL[_n:]

# ---- 2. exhaustive small cases
print("dim k W   n  OPT/A          greedy/A (all ties)   G/OPT    bound")
for dim in (2, 3):
    for k in range(1, 7):
        for W in (k + 1, 10 * k):
            leaves, tstar, corner, apex = instance(dim, k, W)
            validate(leaves, corner, tstar, apex)
            h1, h2 = hyp(leaves, tstar); check(h1 and h2, "hypotheses fail dim%d k%d" % (dim, k))
            opt, gs, A = costs(leaves); n = k + 1
            Lsum = sum(box(list(L)) for L in leaves); VC = box(list(corner))
            check(gs == {(n - 1) * A + Lsum}, "greedy cost formula dim%d k%d W%d" % (dim, k, W))
            check(2 * A <= opt <= 2 * A + (2 * n - 3) * VC, "OPT sandwich dim%d k%d" % (dim, k))
            g = max(gs); bound = n * A / (2 * A + (2 * n - 3) * VC)
            check(g / opt >= bound, "ratio bound")
            print(dim, k, W, n, float(opt / A), float(g / A), "%.4f" % float(g / opt), "%.4f" % float(bound))

# ---- 3. random perturbed instances (independent check of the lemma's conclusion)
rng = random.Random(1)
for trial in range(60):
    dim = rng.choice((2, 3)); k = rng.randint(2, 6); W = rng.randint(k, 5 * k)
    xs = set()
    while len(xs) < k - 1: xs.add(F(rng.randint(1, 40 * k - 1), 40))
    leaves, tstar, corner, apex = instance(dim, k, W, perturb=xs)
    validate(leaves, corner, tstar, apex)
    h1, h2 = hyp(leaves, tstar)
    opt, gs, A = costs(leaves); n = k + 1; Lsum = sum(box(list(L)) for L in leaves)
    if h1 and h2:
        check(gs == {(n - 1) * A + Lsum}, "random: formula fails")
print("random perturbed instances: ok" if not FAIL else "random: failures")

# ---- 4. large k: hypotheses exactly, bound exactly
for dim, k, W in ((2, 300, 10 ** 5), (3, 300, 10 ** 4), (2, 1000, 10 ** 6), (3, 1000, 10 ** 5)):
    leaves, tstar, corner, apex = instance(dim, k, W)
    h1, h2 = hyp(leaves, tstar); check(h1 and h2, "large hyp")
    n = k + 1; A = box(list(tstar)); VC = box(list(corner))
    bound = n * A / (2 * A + (2 * n - 3) * VC)
    print("dim", dim, "n", n, "W", W, "proven G/OPT >=", "%.4f" % float(bound), " n/2 =", n / 2)
    check(bound >= F(99, 100) * F(n, 2), "large bound below 0.99 n/2")

if FAIL:
    print(len(FAIL), "FAILURES"); sys.exit(1)
print("ALL CHECKS PASSED")
