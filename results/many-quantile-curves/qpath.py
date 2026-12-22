"""All K isotonic quantile curves by shared recursion.  Exact integer arithmetic.
data: list of groups (one per distinct x, x increasing); group = list of (y, w), w positive int.
levels: increasing list of ints t; quantile tau = t/D, 0<t<D.
Curves returned are the pointwise SMALLEST optimal nondecreasing fits."""
import heapq

def solve_items(items, t, D):
    """smallest isotonic t/D quantile fit; items = [p,q,W,B,acts,L,U]"""
    h = []; tops = []; push = heapq.heappush; pop = heapq.heappop
    for p, q, W, B, acts, L, U in items:
        A = W - B
        for y, w in acts:
            push(h, [-y, w * D]); A -= w
        if B: push(h, [-L, B * D])
        if A: push(h, [-U, A * D])
        ex = (D - t) * W
        while ex:
            c = h[0][1]
            if c <= ex: pop(h); ex -= c
            else: h[0][1] = c - ex; ex = 0
        tops.append(-h[0][0])
    m = None
    for i in range(len(tops) - 1, -1, -1):
        if m is None or tops[i] < m: m = tops[i]
        tops[i] = m
    return tops

def compress(raw, lo, hi, D, stats=None):
    """merge maximal runs without active data and with constant bounds to hull edges"""
    out = []; i = 0; n = len(raw)
    while i < n:
        it = raw[i]
        if it[4]:
            out.append(it); i += 1; continue
        L, U = it[5], it[6]; st = [it]; i += 1
        while i < n:
            e = raw[i]
            if e[4] or e[5] != L or e[6] != U or e[0] != st[-1][1]: break
            i += 1
            while st and st[-1][3] * e[2] <= e[3] * st[-1][2]:
                f = st.pop(); e = [f[0], e[1], f[2] + e[2], f[3] + e[3], e[4], L, U]
            st.append(e)
        # slopes decrease along st; glue those >=hi and those <=lo
        r = []; low = None
        for e in st:
            if e[3] * D >= hi * e[2]:
                if r: r[0] = [r[0][0], e[1], r[0][2] + e[2], r[0][3] + e[3], (), L, U]
                else: r.append(e)
            elif e[3] * D <= lo * e[2]:
                if low is None: low = e
                else: low = [low[0], e[1], low[2] + e[2], low[3] + e[3], (), L, U]
            else:
                r.append(e)
                if stats is not None: stats['phi'] += 1
        out.extend(r)
        if low is not None: out.append(low)
    return out

def all_curves(data, levels, D, stats=None):
    """returns rectangles (k0,k1,p,q,v): curves k0..k1-1 equal v on groups p..q-1 (disjoint tiling)"""
    INF = float('inf'); K = len(levels); rect = []
    root = [[g, g + 1, sum(w for _, w in d), 0, list(d), -INF, INF] for g, d in enumerate(data)]
    level = [(-1, K, root)]; depth = 0
    while level:
        nxt = []
        S = {'nodes': len(level), 'items': 0, 'act': 0, 'phi': 0}
        for a, b, items in level:
            S['items'] += len(items); S['act'] += sum(len(it[4]) for it in items)
            m = (a + b) // 2; t = levels[m]
            M = solve_items(items, t, D); left = []; right = []
            for it, v in zip(items, M):
                p, q, W, B, acts, L, U = it
                rect.append((m, m + 1, p, q, v))
                if m - a > 1:
                    if L == v: rect.append((a + 1, m, p, q, v))
                    else: left.append([p, q, W, B, [z for z in acts if z[0] < v] if acts else (), L, v])
                if b - m > 1:
                    if U == v: rect.append((m + 1, b, p, q, v))
                    else:
                        ac = [z for z in acts if z[0] > v] if acts else ()
                        nb = B + sum(z[1] for z in acts if z[0] <= v) if acts else B
                        right.append([p, q, W, nb, ac, v, U])
            tl = levels[a] if a >= 0 else 0; th = levels[b] if b < K else D
            if left: nxt.append((a, m, compress(left, tl, t, D, S)))
            if right: nxt.append((m, b, compress(right, t, th, D, S)))
        if stats is not None: S['depth'] = depth; stats.append(S)
        level = nxt; depth += 1
    return rect

def direct(data, t, D):
    INF = float('inf')
    return solve_items([[g, g + 1, sum(w for _, w in d), 0, d, -INF, INF] for g, d in enumerate(data)], t, D)

def fill(rect, K, n):
    M = [[None] * n for _ in range(K)]
    for a, b, p, q, v in rect:
        for k in range(a, b):
            r = M[k]
            for i in range(p, q):
                assert r[i] is None; r[i] = v
    return M
