"""Exact (rational) re-check of claim.md. Mesh-current method; shares no code with the search,
which used nodal equations. Exit code 0 only if every check passes."""
from fractions import Fraction as Q
import random, sys

def spanning(n, E, alive):
    """BFS tree from node 0 -> (parent, parent-edge, order) or None if disconnected."""
    adj = [[] for _ in range(n)]
    for k in alive:
        a, b = E[k]; adj[a].append((b, k)); adj[b].append((a, k))
    par = [None]*n; pe = [None]*n; order = [0]; par[0] = 0
    for u in order:
        for v, k in adj[u]:
            if par[v] is None: par[v] = u; pe[v] = k; order.append(v)
    return (par, pe, order) if len(order) == n else None

def gauss(A, b):
    n = len(b); M = [r[:]+[x] for r, x in zip(A, b)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c]); M[c], M[p] = M[p], M[c]
        for i in range(c+1, n):
            if M[i][c]:
                q = M[i][c]/M[c][c]; M[i] = [x-q*y for x, y in zip(M[i], M[c])]
    x = [Q(0)]*n
    for i in range(n-1, -1, -1):
        x[i] = (M[i][n]-sum(M[i][j]*x[j] for j in range(i+1, n)))/M[i][i]
    return x

def flow(n, E, r, d, alive):
    """Resistive flow, positive in direction E[k][0]->E[k][1]; checks both Kirchhoff laws."""
    par, pe, order = spanning(n, E, alive)
    base = {k: Q(0) for k in alive}; dn = [Q(x) for x in d]
    for v in reversed(order[1:]):
        base[pe[v]] = dn[v] if E[pe[v]][1] == v else -dn[v]; dn[par[v]] += dn[v]
    def rootpath(v):
        p = {}
        while v: p[pe[v]] = 1 if E[pe[v]][1] == v else -1; v = par[v]
        return p
    cyc = []
    for k in alive:
        if k in pe: continue
        a, b = E[k]; c = {k: 1}
        for e, s in rootpath(a).items(): c[e] = c.get(e, 0)+s
        for e, s in rootpath(b).items(): c[e] = c.get(e, 0)-s
        cyc.append({e: s for e, s in c.items() if s})
    A = [[sum((r[e]*s*c2[e] for e, s in c1.items() if e in c2), Q(0)) for c2 in cyc] for c1 in cyc]
    x = gauss(A, [-sum(r[e]*s*base[e] for e, s in c.items()) for c in cyc])
    f = dict(base)
    for c, xi in zip(cyc, x):
        for e, s in c.items(): f[e] += s*xi
    net = [Q(0)]*n
    for k in alive: net[E[k][1]] += f[k]; net[E[k][0]] -= f[k]
    assert all(net[v] == d[v] for v in range(1, n))
    assert all(sum(r[e]*s*f[e] for e, s in c.items()) == 0 for c in cyc)
    return f

loss = lambda r, f: sum(r[k]*v*v for k, v in f.items())

def nonbridges(n, E, alive): return [k for k in alive if spanning(n, E, [x for x in alive if x != k])]

def disjoint_paths(n, E, alive, s, t):
    use = {}; c = 0                                  # unit-capacity augmenting paths
    while True:
        prev = {s: None}; st = [s]
        for u in st:
            for k in alive:
                a, b = E[k]
                for x, y, z in ((a, b, 1), (b, a, -1)):
                    if x == u and y not in prev and use.get(k, 0) != z: prev[y] = (u, k, z); st.append(y)
        if t not in prev: return c
        v = t
        while prev[v]: u, k, z = prev[v]; use[k] = use.get(k, 0)+z; v = u
        c += 1

def heuristic(n, E, r, d, bound=False):
    alive = list(range(len(E))); order = []; strict = True; prod = Q(1); E0 = None
    while True:
        f = flow(n, E, r, d, alive); L = loss(r, f)
        if E0 is None: E0 = L
        if len(alive) == n-1: break
        c = sorted(nonbridges(n, E, alive), key=lambda k: abs(f[k]))
        strict &= len(c) < 2 or abs(f[c[0]]) < abs(f[c[1]])
        e = c[0]; order.append(e); alive = [k for k in alive if k != e]
        if bound:
            lam = disjoint_paths(n, E, alive, *E[e]); L2 = loss(r, flow(n, E, r, d, alive))
            assert L2 <= L*(1+Q(1, lam)); prod *= 1+Q(1, lam)
    if bound: assert L <= prod*E0 <= 2**(len(E)-n+1)*E0
    return alive, order, strict, L, E0

def family(p, R, tie, direct, load=None):
    """root 0; feeders 0-i; ring 1-2-...-p-x-1; x=p+1. load 0 at node 1, 1 elsewhere."""
    x = p+1; E = [(0, i) for i in range(1, p+1)]+[(i, i+1) for i in range(1, p+1)]+[(1, x)]
    r = [Q(z) for z in R]+[Q(tie)]*p+[Q(direct)]
    return p+2, E, r, load or [0, 0]+[1]*p

def subdivide(n, E, r, d, small):
    """replace each integer-resistance line by unit lines; every joint gets load `small`."""
    E2 = []; d = list(d); own = []
    for k, (a, b) in enumerate(E):
        u = a
        for s in range(int(r[k])):
            if s == int(r[k])-1: v = b
            else: v = n; n += 1; d.append(small)
            E2.append((u, v)); own.append(k); u = v
    return n, E2, [Q(1)]*len(E2), d, own

print("1. family, exact")
for p in range(2, 13):
    eta = Q(1, 1000*p*p); n, E, r, d = family(p, [1+eta*i for i in range(1, p+1)], Q(1, 10**9), Q(2*p, 10**9))
    T, order, strict, L, _ = heuristic(n, E, r, d)
    ref = list(range(p))+[2*p]; Lr = loss(r, flow(n, E, r, d, ref))
    assert len(E)-n+1 == p == n-2 and strict and order == [2*p]+list(range(p-1, 0, -1))
    assert L/Lr > p-Q(1, 100); print("  p=k=%d  ratio %.5f" % (p, L/Lr))
print("2. tie resistance 1/10 of a feeder, 6 feeders")
n, E, r, d = family(6, [1+Q(i, 5) for i in range(1, 7)], Q(1, 10), Q(6, 5)); T, o, s, L, E0 = heuristic(n, E, r, d)
Lr = loss(r, flow(n, E, r, d, list(range(6))+[12])); print("   ratio %.4f strict %s" % (L/Lr, s)); assert s and L/Lr > Q(458, 100)
print("3. identical unit lines, every non-root node loaded (joints 1/1000, node 1 1/1000)")
n, E, r, d = family(3, [12, 14, 16], 1, 4, [0, Q(1, 1000), 1, 1, 1])
n2, E2, r2, d2, own = subdivide(n, E, r, d, Q(1, 1000)); T, o, s, L, E0 = heuristic(n2, E2, r2, d2)
cut = [min(k for k in range(len(E2)) if own[k] == g) for g in (3, 4, 5)]      # reference: open the three ties
Lr = loss(r2, flow(n2, E2, r2, d2, [k for k in range(len(E2)) if k not in cut]))
print("   nodes %d lines %d ratio %.4f strict %s" % (n2, len(E2), L/Lr, s)); assert min(d2[1:]) > 0 and L/Lr > Q(5, 2)
print("4. upper bound, every step, random exact instances")
rng = random.Random(5); cnt = 0; worst = 0
while cnt < 150:
    n = rng.randint(3, 7); E = [(rng.randrange(i), i) for i in range(1, n)]
    E += [tuple(sorted(rng.sample(range(n), 2))) for _ in range(rng.randint(1, 5))]
    r = [Q(rng.choice([1, 2, 5, 50, 1000]), rng.choice([1, 3, 100])) for _ in E]; d = [0]+[rng.randint(-3, 9) for _ in range(n-1)]
    if any(d): 
        _, _, _, L, E0 = heuristic(n, E, r, d, True); cnt += 1; worst = max(worst, L/E0/(len(E)-n+2))
print("   150 instances ok; max loss/meshed/(k+1) = %.3f" % worst)
# tightness of the refined bound: k+1 equal parallel lines, one load
for k in range(1, 8): 
    _, _, _, L, E0 = heuristic(2, [(0, 1)]*(k+1), [Q(1)]*(k+1), [0, 1], True); assert L == (k+1)*E0
print("ALL CHECKS PASSED")
