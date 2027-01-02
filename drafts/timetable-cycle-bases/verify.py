"""Re-check the necklace reduction: subset sum -> minimum-width integral cycle basis.
Exhaustive over all circuits and all integral cycle bases for small instances.
Exits nonzero on any mismatch.  python -B verify.py [--n6]"""
import itertools, math, sys
import numpy as np

def pad(q):
    """Append zero items: at least one, and make the count even and >= 4."""
    q = tuple(q) + (0,)
    while len(q) < 4 or len(q) % 2: q += (0,)
    return q

def build(q, B):
    """q: nonnegative items (already padded: n even >= 4, contains a 0); 0 <= B <= Q.
    Necklace on n vertices v0..v_{n-1}; link i joins v_i -> v_{i+1 mod n} by two parallel
    arcs of equal span d = T/2 + T/n - 1 (< T-1).  Offset difference t_i = T/2 + n q_i."""
    n = len(q); Q = sum(q)
    assert n >= 4 and n % 2 == 0 and 0 in q and Q >= 1 and 0 <= B <= Q
    M = -(-(n * Q + 1) // 2); T = 2 * n * M; d = n * M + 2 * M - 1
    c = [0] * n; c[0] = 1 + n * B          # C = 1 + n*C', C' = B (even parity)
    arcs = []
    for i in range(n):
        h = (i + 1) % n
        l0 = c[i] % T;                      arcs.append((i, h, l0, l0 + d))
        l1 = (c[i] - n * M - n * q[i]) % T; arcs.append((i, h, l1, l1 + d))
    return T, arcs

def width(g, arcs, T):
    a = sum(l if s > 0 else -u for s, (_, _, l, u) in zip(g, arcs) if s)
    b = sum(u if s > 0 else -l for s, (_, _, l, u) in zip(g, arcs) if s)
    return math.floor(b / T) - math.ceil(a / T) + 1   # exact ints: use // below
def width_i(g, arcs, T):
    a = sum(l if s > 0 else -u for s, (_, _, l, u) in zip(g, arcs) if s)
    b = sum(u if s > 0 else -l for s, (_, _, l, u) in zip(g, arcs) if s)
    return b // T - (-((-a) // T)) + 1

def cycle_vectors(n, arcs):
    """All nonzero {-1,0,1} vectors in the cycle space; flag circuits."""
    m = len(arcs); Bm = np.zeros((n, m), int)
    for j, (t, h, _, _) in enumerate(arcs):
        Bm[t, j] -= 1; Bm[h, j] += 1
    out = []
    for g in itertools.product((-1, 0, 1), repeat=m):
        if not any(g): continue
        if np.any(Bm @ np.array(g)): continue
        supp = [j for j in range(m) if g[j]]
        deg = [0] * n
        for j in supp: deg[arcs[j][0]] += 1; deg[arcs[j][1]] += 1
        verts = [v for v in range(n) if deg[v]]
        circ = all(deg[v] == 2 for v in verts)
        if circ:  # connected?
            adj = {v: set() for v in verts}
            for j in supp: adj[arcs[j][0]].add(arcs[j][1]); adj[arcs[j][1]].add(arcs[j][0])
            seen = {verts[0]}; st = [verts[0]]
            while st:
                x = st.pop()
                for y in adj[x]:
                    if y not in seen: seen.add(y); st.append(y)
            circ = len(seen) == len(verts)
        out.append((g, circ))
    return out

def winding(g, n):  # net traversal of link 0 (both arcs of link 0)
    return g[0] + g[1]

def feasible(n, arcs, T):
    """PESP feasibility by DP over the ring: reachable potentials of v_i from pi_0=0."""
    reach = {0}
    for i in range(n):
        nxt = set()
        a0, a1 = arcs[2 * i], arcs[2 * i + 1]
        for p in reach:
            for x in range(T):
                if all((x - l) % T <= u - l for (_, _, l, u) in (a0, a1)):
                    nxt.add((p + x) % T)
        reach = nxt
    return 0 in reach

def subset_sum(q, B):
    return any(sum(s) == B for r in range(len(q) + 1) for s in itertools.combinations(q, r))

def check(q, B, exhaustive=True):
    q = pad(q); n = len(q); T, arcs = build(q, B); m = 2 * n; mu = m - n + 1
    assert all(0 <= l < T and T // 2 <= u - l < T - 1 for (_, _, l, u) in arcs)
    vecs = cycle_vectors(n, arcs)
    circs = [g for g, c in vecs if c]
    assert len(circs) == 2 * (n + 2 ** n), len(circs)   # both orientations
    W = {g: width_i(g, arcs, T) for g, _ in vecs}
    assert all(W[g] == width(g, arcs, T) for g in W)
    yes = subset_sum(q, B)
    # lemma checks
    assert feasible(n, arcs, T), "instance infeasible"
    assert min(W.values()) >= 2
    for g in circs:
        if winding(g, n) == 0: assert W[g] == 2
        else: assert W[g] in (n // 2, n // 2 + 1)
    wl = min(W[g] for g in circs if winding(g, n) != 0)
    assert wl == (n // 2 if yes else n // 2 + 1)
    pred2204 = 2 ** n * wl; pred2507 = wl - 1
    if exhaustive:
        # one orientation per circuit; integral basis <=> det of cotree columns = +-1
        uniq = []
        for g in circs:
            if tuple(-x for x in g) not in uniq: uniq.append(g)
        # spanning tree: arc 0 of links 0..n-2 ; cotree = the other mu columns
        tree = [2 * i for i in range(n - 1)]
        cot = [j for j in range(m) if j not in tree]
        M = np.array([[g[j] for j in cot] for g in uniq], float)
        w = np.array([W[g] for g in uniq], float)
        combos = np.array(list(itertools.combinations(range(len(uniq)), mu)), dtype=np.int16)
        best1 = best2 = None; nb = 0
        for k in range(0, len(combos), 50000):
            C = combos[k:k + 50000]
            d = np.rint(np.abs(np.linalg.det(M[C]))).astype(int)
            C = C[d == 1]; nb += len(C)
            if len(C) == 0: continue
            p1 = int(np.prod(w[C], axis=1).min()); p2 = int(np.prod(w[C] - 1, axis=1).min())
            best1 = p1 if best1 is None else min(best1, p1)
            best2 = p2 if best2 is None else min(best2, p2)
        assert nb > 0
        assert best1 == pred2204 and best2 == pred2507, (best1, pred2204, best2, pred2507)
    # general {-1,0,1} cycle vectors as basis elements: lower bound still holds
    assert all(W[g] >= wl for g, _ in vecs if winding(g, n) % 2)
    return T, yes, wl, pred2204, pred2507

if __name__ == "__main__":
    cases = [((1, 2, 3), 4), ((1, 2, 3), 5), ((2, 2, 2), 3), ((2, 2, 2), 4), ((1, 1, 1), 1),
             ((1, 1, 1), 3), ((5, 1, 1), 3), ((1,), 1), ((4, 7), 7), ((4, 7), 5)]
    if "--n6" in sys.argv:   # padded n=6: all circuits / cycle vectors checked, bases not enumerated
        cases += [((1, 2, 4, 8), 11), ((2, 4, 6, 8), 9), ((3, 3, 5, 7), 11), ((1, 3, 5, 7), 14), ((1, 2, 4, 8, 16), 21), ((2, 4, 6, 8, 10), 15), ((3, 5, 7, 9), 13)]
    ok = True
    for q, B in cases:
        try:
            T, yes, wl, p1, p2 = check(q, B, exhaustive=len(pad(q)) <= 4)
            print(f"q={q} B={B} T={T} subsetsum={yes} min long width={wl} "
                  f"minW(2204)={p1} minW(prod b-a)={p2}  OK")
        except AssertionError as e:
            ok = False; print(f"q={q} B={B} FAIL {e}")
    import random
    rng = random.Random(12345); nr = 0
    for _ in range(60):
        k = rng.choice((1, 2, 3, 3)); q = tuple(rng.randint(1, 9) for _ in range(k)); B = rng.randint(0, sum(q))
        try:
            check(q, B, exhaustive=(len(pad(q)) == 4)); nr += 1
        except AssertionError as e:
            ok = False; print(f"random q={q} B={B} FAIL {e}")
    print(f"random instances passed: {nr}/60 (padded n=4: exhaustive over all integral bases)")
    sys.exit(0 if ok else 1)
