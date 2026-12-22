"""Re-checks for LPAL (line planning on all lines).
T: trees, dfix=0: optimum = sum (cfix+c_e) u_e - max weight capacitated b-matching (proof.md, Theorem 1),
   and the polynomial algorithm (exact LP -> proximity window -> small matching problem).
N: any graph: some optimal plan has s distinct lines with 2^s <= (s+1)^m (proof.md, Theorem 2).
Exit code 0 iff every check passes."""
import itertools, random, sys, time
sys.modules['pandas'] = None   # optional networkx dependency; its binary build is broken on this machine
import numpy as np, networkx as nx
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def need(c, msg):
    if not c:
        print("FAIL:", msg); sys.exit(1)

def rand_tree(rng, n):
    kind = rng.randrange(4)
    if kind == 0: return [(0, i) for i in range(1, n)]
    if kind == 1: return [(i, i+1) for i in range(n-1)]
    if kind == 2: return [(max(0, i-rng.randint(1, 2)), i) for i in range(1, n)]
    return [(rng.randrange(i), i) for i in range(1, n)]

def simple_paths(n, E):
    """edge sets of all simple paths with at least one edge, by DFS"""
    adj = {v: [] for v in range(n)}
    for i, (u, v) in enumerate(E):
        adj[u].append((v, i)); adj[v].append((u, i))
    out = set()
    def go(v, seen, es):
        if es: out.add(frozenset(es))
        for w, i in adj[v]:
            if w not in seen: go(w, seen | {w}, es + [i])
    for v in range(n): go(v, {v}, [])
    return sorted(out, key=sorted)

def solve_milp(c, A, lo, hi, ub, extra_int=None):
    r = milp(c, constraints=LinearConstraint(A, lo, hi), integrality=np.ones(len(c)),
             bounds=Bounds(0, ub), options={"mip_rel_gap": 0})
    need(r.status == 0, "milp status %s" % r.message)
    return r

# ---- oracle 1: integer program over all paths (the definition of LPAL, dfix = 0)
def oracle_paths(n, E, cf, c, lo, hi):
    P = simple_paths(n, E)
    A = np.zeros((len(E), len(P)))
    for j, p in enumerate(P):
        for e in p: A[e, j] = 1
    cost = np.array([cf + sum(c[e] for e in p) for p in P], float)
    return round(solve_milp(cost, A, lo, hi, np.inf).fun)

# ---- oracle 2: pseudo-polynomial DP in the style of Heinrich-Schiewe-Seebach
def oracle_dp(n, E, cf, c, lo, hi):
    INF = float("inf"); B = sum(hi)
    ch = {v: [] for v in range(n)}
    for i, (u, v) in enumerate(E):
        ch[min(u, v)].append((max(u, v), i))     # generator gives parent < child
    def ends(v):                                  # T[k] = min cost with exactly k line ends at v
        T = {0: 0}
        for w, e in ch[v]:
            S = ends(w); up = {}
            for a in range(lo[e], hi[e]+1):
                best = min(val - cf*min(a, k) for k, val in S.items())
                up[a] = best + a*(cf + c[e])
            N = {}
            for k1, v1 in T.items():
                for k2, v2 in up.items():
                    for m in range(min(k1, k2)+1):
                        k = k1 + k2 - 2*m; val = v1 + v2 - m*cf
                        if val < N.get(k, INF): N[k] = val
            T = N
        return T
    return min(ends(0).values())

# ---- the matching model
def model(n, E, cf, c, lo, hi):
    """nodes = (edge,endpoint); arcs = slack arcs + join arcs. returns b, arcs[(a,b,u,w)]"""
    idx, b = {}, []
    for e, (u, v) in enumerate(E):
        for x in (u, v): idx[e, x] = len(b); b.append(hi[e])
    arcs = [(idx[e, u], idx[e, v], hi[e]-lo[e], cf + c[e]) for e, (u, v) in enumerate(E)]
    inc = {v: [] for v in range(n)}
    for e, (u, v) in enumerate(E): inc[u].append(e); inc[v].append(e)
    for v in range(n):
        for e, f in itertools.combinations(inc[v], 2):
            arcs.append((idx[e, v], idx[f, v], min(hi[e], hi[f]), cf))
    return b, arcs

def bm_int(b, arcs):
    """small capacitated b-matching by integer programming; returns integer x"""
    if not arcs: return []
    A = lil_matrix((len(b), len(arcs)))
    for j, (p, q, u, w) in enumerate(arcs): A[p, j] = 1; A[q, j] = 1
    r = solve_milp(-np.array([a[3] for a in arcs], float), A.tocsr(), -np.inf, np.array(b, float),
                   np.array([a[2] for a in arcs], float))
    return [int(round(t)) for t in r.x]

def bm_edmonds(b, arcs):
    """same problem through ordinary maximum weight matching (tiny sizes), as in the proof"""
    G = nx.Graph(); Z = 2*(1 + max(a[3] for a in arcs)); units = 0
    for j, (p, q, u, w) in enumerate(arcs):
        for i in range(u):
            units += 1
            G.add_edge(("p", j, i), ("q", j, i), weight=2*Z)
            for k in range(b[p]): G.add_edge((p, k), ("p", j, i), weight=Z + w)
            for k in range(b[q]): G.add_edge((q, k), ("q", j, i), weight=Z + w)
    M = nx.max_weight_matching(G)
    tot = sum(G[s][t]["weight"] for s, t in M)
    return (tot - 2*Z*units)//2

def lp2(b, arcs):
    """2*(optimal LP solution), exact integers, by min cost flow on the bipartite double cover"""
    G = nx.DiGraph(); G.add_node("s", demand=-sum(b)); G.add_node("t", demand=sum(b))
    for v, bv in enumerate(b):
        G.add_edge("s", ("L", v), capacity=bv, weight=0); G.add_edge(("R", v), "t", capacity=bv, weight=0)
    G.add_edge("s", "t", capacity=sum(b), weight=0)
    for p, q, u, w in arcs:
        G.add_edge(("L", p), ("R", q), capacity=u, weight=-w); G.add_edge(("L", q), ("R", p), capacity=u, weight=-w)
    _, f = nx.network_simplex(G)
    return [f["L", p]["R", q] + f["L", q]["R", p] for p, q, u, w in arcs]

def poly(n, E, cf, c, lo, hi, W=None):
    """polynomial algorithm; W = window radius (proof: number of arcs)"""
    b, arcs = model(n, E, cf, c, lo, hi)
    if W is None: W = len(arcs)
    y2 = lp2(b, arcs)
    L = [max(0, (t+1)//2 - W) for t in y2]
    H = [min(a[2], t//2 + W) for a, t in zip(arcs, y2)]
    b2 = list(b); room = [0]*len(b)
    for (p, q, u, w), l, h in zip(arcs, L, H):
        for z in (p, q): b2[z] -= l; room[z] += h - l
    b2 = [min(x, r) for x, r in zip(b2, room)]
    need(min(b2) >= 0, "negative residual degree")
    x = bm_int(b2, [(p, q, h-l, w) for (p, q, u, w), l, h in zip(arcs, L, H)])
    x = [a + l for a, l in zip(x, L)]
    cost = sum((cf + c[e])*hi[e] for e in range(len(E))) - sum(a[3]*t for a, t in zip(arcs, x))
    return cost, x, arcs, y2

def build_plan(n, E, hi, x, arcs):
    """turn the matching into explicit lines: dict {frozenset of edges: frequency}, greedy joining"""
    m = len(E); F = [hi[e] - x[e] for e in range(m)]
    lines = {(u, v): F[e] for e, (u, v) in enumerate(E) if F[e]}
    T = nx.Graph(); T.add_edges_from(E); path = dict(nx.all_pairs_shortest_path(T))
    j = m; inc = {v: [] for v in range(n)}
    for u, v in E: inc[u].append(v); inc[v].append(u)
    for v in range(n):
        at = {w: [] for w in inc[v]}
        for (a, b_), f in list(lines.items()):
            if v in (a, b_):
                o = b_ if a == v else a
                at[path[v][o][1]].append([o, f]); del lines[a, b_]
        for w1, w2 in itertools.combinations(inc[v], 2):
            need(arcs[j][3] >= 0, "arc order"); r = x[j]; j += 1
            while r:
                while at[w1][-1][1] == 0: at[w1].pop()
                while at[w2][-1][1] == 0: at[w2].pop()
                A, B = at[w1][-1], at[w2][-1]; t = min(r, A[1], B[1])
                A[1] -= t; B[1] -= t; r -= t
                k = (min(A[0], B[0]), max(A[0], B[0])); lines[k] = lines.get(k, 0) + t
        for w in at:
            for o, f in at[w]:
                if f: k = (min(o, v), max(o, v)); lines[k] = lines.get(k, 0) + f
    ei = {frozenset(e): i for i, e in enumerate(E)}
    return {frozenset(ei[frozenset(s)] for s in zip(path[a][b_], path[a][b_][1:])): f for (a, b_), f in lines.items()}

def check_plan(plan, E, cf, c, lo, hi, cost):
    for e in range(len(E)):
        s = sum(f for p, f in plan.items() if e in p); need(lo[e] <= s <= hi[e], "plan infeasible")
    need(cost == sum(f*(cf + sum(c[e] for e in p)) for p, f in plan.items()), "plan cost mismatch")

def inst(rng, n, B, fixed=False):
    E = rand_tree(rng, n); m = len(E)
    lo = [rng.randint(0, B) for _ in E]
    hi = lo[:] if fixed else [l + (rng.randint(0, B) if rng.random() < .7 else 0) for l in lo]
    return E, rng.choice([0, 1, 3, 10, 50]), [rng.choice([0, 0, 1, 2, 5]) for _ in E], lo, hi

def test_trees(seed=1):
    rng = random.Random(seed); t0 = time.time(); k = 0; frac = 0
    for it in range(400):
        n = 2 if it < 10 else rng.randint(2, 9); E, cf, c, lo, hi = inst(rng, n, rng.choice([1, 2, 5]))
        a = oracle_paths(n, E, cf, c, lo, hi); b = oracle_dp(n, E, cf, c, lo, hi) if n <= 6 else a
        cost, x, arcs, y2 = poly(n, E, cf, c, lo, hi)
        need(a == b == cost, f"cost mismatch {a} {b} {cost} on {E,cf,c,lo,hi}")
        check_plan(build_plan(n, E, hi, x, arcs), E, cf, c, lo, hi, cost)
        frac += any(t % 2 for t in y2); k += 1
    print(f"T1 {k} small trees: path IP = DP = matching, explicit plans valid; LP fractional on {frac} [{time.time()-t0:.0f}s]")
    for it in range(25):
        n = rng.randint(2, 4); E, cf, c, lo, hi = inst(rng, n, 2); b, arcs = model(n, E, cf, c, lo, hi)
        v = bm_edmonds(b, arcs); w = sum((cf + c[e])*hi[e] for e in range(n-1)) - oracle_paths(n, E, cf, c, lo, hi)
        need(v == w, f"Edmonds reduction {v} {w}")
    print("T2 25 trees: reduction to ordinary matching agrees")
    for it in range(60):   # medium bounds, window active, compared with the path IP
        n = rng.randint(3, 7); E, cf, c, lo, hi = inst(rng, n, 3000)
        need(poly(n, E, cf, c, lo, hi)[0] == oracle_paths(n, E, cf, c, lo, hi), "medium mismatch")
    print("T3 60 trees with bounds up to 6000: windowed algorithm = path IP")
    for it in range(60):   # fmin = fmax with 60-digit bounds: closed form of the minimum number of line ends
        n = rng.randint(2, 7); E, cf, c, lo, hi = inst(rng, n, 10**60, True); s = sum((cf+c[e])*lo[e] for e in range(n-1))
        for v in range(n):
            F = [lo[e] for e in range(n-1) if v in E[e]]; s -= cf*min(sum(F)//2, sum(F) - max(F))
        cost, x, arcs, _ = poly(n, E, cf, c, lo, hi); need(cost == s, "60-digit mismatch")
        check_plan(build_plan(n, E, hi, x, arcs), E, cf, c, lo, hi, cost)
    for it in range(40):   # interval bounds, 60 digits: shift invariance + valid plan + LP bound
        n = rng.randint(3, 7); E, cf, c, lo, hi = inst(rng, n, 10**60)
        cost, x, arcs, y2 = poly(n, E, cf, c, lo, hi); check_plan(build_plan(n, E, hi, x, arcs), E, cf, c, lo, hi, cost)
        lp = 2*sum((cf+c[e])*hi[e] for e in range(n-1)) - sum(a[3]*t for a, t in zip(arcs, y2))
        need(0 <= 2*cost - lp <= cf*2*n, "gap to LP bound")
    print("T4 100 trees with 60-digit bounds: exact formula (60) / valid plan within LP gap (40)")

def test_inf(seed=3):
    rng = random.Random(seed); diff = 0
    for it in range(80):    # no upper bounds: replace infinity by sum of lower bounds
        n = rng.randint(2, 7); E, cf, c, lo, _ = inst(rng, n, rng.choice([1, 3, 40])); m = n - 1
        a = oracle_paths(n, E, cf, c, lo, [np.inf]*m)
        need(poly(n, E, cf, c, lo, [sum(lo)]*m)[0] == a, "unbounded mismatch")
        diff += a < oracle_paths(n, E, cf, c, lo, lo)
    print(f"T5 80 trees without upper bounds: agrees with path IP (raising an edge above its minimum paid off in {diff})")

# ---- Theorem 2
def reduce_support(plan):
    """plan {edge frozenset: freq}. exchange step of the proof, exhaustive search for equal sums"""
    plan = {p: f for p, f in plan.items() if f}
    while True:
        P = list(plan); seen = {}; hit = None
        for mask in range(1 << len(P)):
            v = {}
            for i, p in enumerate(P):
                if mask >> i & 1:
                    for e in p: v[e] = v.get(e, 0) + 1
            k = tuple(sorted(v.items()))
            if k in seen: hit = (seen[k], mask); break
            seen[k] = mask
        if not hit: return plan
        a, b = hit[0] & ~hit[1], hit[1] & ~hit[0]
        if bin(a).count("1") < bin(b).count("1"): a, b = b, a
        A = [p for i, p in enumerate(P) if a >> i & 1]; B = [p for i, p in enumerate(P) if b >> i & 1]
        need(A and B, "empty side"); t = min(plan[p] for p in A)
        for p in A: plan[p] -= t
        for p in B: plan[p] += t
        plan = {p: f for p, f in plan.items() if f}

def test_np(seed=2):
    rng = random.Random(seed); big = 0
    for it in range(150):
        n = rng.randint(2, 6); G = nx.gnp_random_graph(n, .7, seed=rng.randrange(10**9)); E = list(G.edges())
        if not E: continue
        m = len(E); P = simple_paths(n, E); S = rng.sample(P, min(len(P), rng.randint(1, 13)))
        plan = {p: rng.randint(1, 10**20) for p in S}; q = reduce_support(plan); s = len(q)
        load = lambda pl: [sum(f for p, f in pl.items() if e in p) for e in range(m)]
        need(load(plan) == load(q), "loads changed"); need(sum(q.values()) <= sum(plan.values()), "more runs")
        need(set(q) <= set(plan), "new line"); need(2**s <= (s+1)**m, "support bound"); big = max(big, len(plan)-s)
    for m in range(1, 3000):    # closed form s < 2m log2(4m)
        s = 1
        while 2**s <= (s+1)**m if m < 40 else s <= m*np.log2(s+1): s += 1
        need(s - 1 < 2*m*np.log2(4*m), "closed form")
        if m > 200: break
    print(f"N1 random plans on graphs: loads kept, runs not increased, 2^s <= (s+1)^m (largest drop {big} lines)")

if __name__ == "__main__":
    t = time.time(); test_trees(); test_inf(); test_np(); print(f"ALL CHECKS PASSED in {time.time()-t:.0f}s")
