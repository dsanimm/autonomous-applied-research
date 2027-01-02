"""Checks for paper.tex. Exits nonzero on failure.   python -B verify.py            (about a minute)
Planted errors, each of which must make it fail:    python -B verify.py --plant constant | growth | direction
  constant : claim 2.9 instead of 3            growth : let the large core bin also grow to the left
  direction: drive the small core bin towards the side on which it still grows
All comparisons are exact (integers and fractions); the checker shares nothing with earlier code."""
import itertools as it, random, sys
from fractions import Fraction as F
PLANT = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else ''
C = F(29, 10) if PLANT == 'constant' else F(3)
rnd = random.Random(7); ok = True
def chk(name, good):
    global ok; ok &= bool(good); print('PASS' if good else 'FAIL', name, flush=True)
def ceil(x, q): return -(-x // q)

# ---------- construction of Section 4. d = depot distances, v = gap heights, w = loads, cap = capacity (integers)
class Bin:
    def __init__(s, items, kind): s.it = list(items); s.kind = kind; s.dir = 1
def split(a, b, d, v):
    """children of the arc [a,b] as runs (lo, hi)"""
    m = min([d[j] for j in range(a, b + 1)] + [v[j] for j in range(a, b)]); out = []; cur = None
    for j in range(a, b + 1):
        if d[j] == m:
            if cur is not None: out.append((cur, j - 1)); cur = None
            out.append((j, j))
        else:
            if cur is None: cur = j
            if j == b or v[j] == m: out.append((cur, j)); cur = None
    return out
def pack(d, v, w, cap):
    n = len(d); load = lambda B: sum(w[j] for j in B.it); mu = lambda a, b: sum(w[a:b + 1]); rng = lambda c: range(c[0], c[1] + 1)
    log = []                                            # finished heavy arcs
    def right(bl, c):
        R = bl['R']; x = mu(*c)
        for B in ([R[-1]] if R else [bl['E'], bl['D']]):
            if load(B) + x <= cap: B.it += rng(c); return
        R.append(Bin(rng(c), 'R'))
    def left(bl, c):
        L = bl['L']; x = mu(*c)
        for B in ([L[-1]] if L else [bl['E']] + ([bl['D']] if PLANT == 'growth' else [])):
            if load(B) + x <= cap: B.it += rng(c); return
        L.append(Bin(rng(c), 'L'))
    def build(a, b):
        ch = split(a, b, d, v); heavy = [mu(*c) > cap for c in ch]; blocks = []
        if not any(heavy):
            k = 0; P = []
            while sum(w[j] for j in P) + mu(*ch[k]) <= cap: P += rng(ch[k]); k += 1
            P = Bin(P, ''); S = Bin(rng(ch[k]), '')
            D, E_ = (P, S) if load(P) >= load(S) else (S, P); D.kind = 'D'; E_.kind = 'E'
            blocks = [dict(D=D, E=E_, L=[], R=[], grow=None)]
            for c in ch[k + 1:]: right(blocks[0], c)
        else:
            f = heavy.index(True); blocks = build(*ch[f])
            for c in reversed(ch[:f]): left(blocks[0], c)
            for c, h in zip(ch[f + 1:], heavy[f + 1:]):
                if h: blocks += build(*c)
                else: right(blocks[-1], c)
        for i, bl in enumerate(blocks):                 # first arc at which a side is closed fixes the direction of E
            if bl['grow'] is None:
                if bl['L'] or i > 0: bl['grow'] = 1       # left closed: E can only grow to the right
                elif bl['R'] or i < len(blocks) - 1: bl['grow'] = -1
        log.append((a, b, len(blocks) == 1 and not blocks[0]['L'] and not blocks[0]['R'])); return blocks
    bins = []; arcs = []                                # maximal arcs, then all arcs with their thickness
    def tree(a, b, base):
        m = min([d[j] for j in range(a, b + 1)] + [v[j] for j in range(a, b)]); arcs.append((a, b, m - base))
        for c in split(a, b, d, v):
            if c[0] < c[1] or d[c[0]] > m: tree(c[0], c[1], m)
    a = 0
    for j in range(n):
        if j == n - 1 or v[j] == 0:
            tree(a, j, 0)
            if mu(a, j) <= cap: bins.append(Bin(range(a, j + 1), 'M'))
            else:
                for bl in build(a, j):
                    bl['E'].dir = (bl['grow'] or 1) * (-1 if PLANT == 'direction' else 1)
                    for B in bl['L']: B.dir = -1
                    bins += [bl['D'], bl['E']] + bl['L'] + bl['R']
            a = j + 1
    for B in bins: B.it.sort(reverse=B.dir < 0)
    return bins, arcs, {(a, b): two for a, b, two in log}

# ---------- 1. structure and the per-arc inequality, arbitrary (also dependent) demands
def fails(s, t, Q): return (ceil(t, Q) - 1 if t else 0) - (ceil(s, Q) - 1 if s else 0)   # DTD failures while cumulative demand goes s -> t
def shape(n):
    d = [rnd.randint(1, rnd.choice([2, 4, 30])) for _ in range(n)]
    return d, [rnd.choice([0, 1, 1, 1]) and rnd.randint(1, min(x, y)) for x, y in zip(d, d[1:])]
def demands(n, S, Q):
    """S equally likely scenarios; column sums at most S*Q"""
    m = rnd.randrange(5); cols = []
    for _ in range(n):
        while True:
            if m == 0: c = [rnd.randint(0, 2 * Q) for _ in range(S)]
            elif m == 1: c = [rnd.choice([0, 1, Q // 2, Q // 2 + 1, Q - 1, Q, Q + 1]) for _ in range(S)]
            elif m == 2: k = rnd.randint(1, Q); c = [k] * S
            elif m == 3: c = [0] * S; c[rnd.randrange(S)] = rnd.choice([1, Q, Q + 1, S * Q // 2 + 1, S * Q - 1, rnd.randint(0, S * Q)])
            else: c = [rnd.choice([0, 0, 0, 1, rnd.randint(0, Q // 3), 1 + rnd.randint(0, 1) * Q]) for _ in range(S)]
            if sum(c) <= S * Q: cols.append(c); break
    if rnd.random() < .3: n_ = rnd.randint(0, 2); cols = [c if rnd.random() < .5 else [rnd.randint(0, 1) for _ in c] for c in cols]
    return cols
def closure(d, v):
    n = len(d); c = [[0] * (n + 1) for _ in range(n + 1)]; INF = 10 ** 9
    for i in range(n + 1):
        for j in range(n + 1): c[i][j] = 0 if i == j else INF
    for i in range(n): c[0][i + 1] = c[i + 1][0] = d[i]
    for i in range(n - 1): c[i + 1][i + 2] = c[i + 2][i + 1] = d[i] + d[i + 1] - 2 * v[i]
    for k in range(n + 1):
        for i in range(n + 1):
            for j in range(n + 1): c[i][j] = min(c[i][j], c[i][k] + c[k][j])
    return c
def test_arcs(N):
    bad = dict.fromkeys('fit spans push arc cost fee'.split(), 0); worst = F(0); wtot = F(0); heavyarcs = two = 0
    for _ in range(N):
        n = rnd.randint(2, 14); S = rnd.randint(1, 5); Q = rnd.choice([4, 6, 10]); d, v = shape(n); x = demands(n, S, Q)
        w = [sum(c) for c in x]; cap = S * Q; bins, arcs, log = pack(d, v, w, cap)
        bad['fit'] += sorted(j for B in bins for j in B.it) != list(range(n)) or any(sum(w[j] for j in B.it) > cap for B in bins)
        # failures[j] = number over all scenarios of detour-to-depot failures at j on its new route
        fl = [0] * n
        for B in bins:
            for s in range(S):
                t = 0
                for j in B.it: fl[j] += fails(t, t + x[j][s], Q); t += x[j][s]
        whole = sum(fails(0, sum(x[j][s] for j in range(n)), Q) for s in range(S)); bad['fee'] += sum(fl) > whole   # fees per failure
        lay = new = 0
        for a, b, th in arcs:
            mu = sum(w[a:b + 1]); met = [B for B in bins if min(B.it) <= b and max(B.it) >= a]; k = len(met)
            W = sum(max(1, ceil(sum(x[j][s] for j in range(a, b + 1)), Q)) for s in range(S)); cost = k * S + sum(fl[a:b + 1])
            if mu <= cap: bad['spans'] += k > 2
            else:
                heavyarcs += 1; bad['spans'] += not k * cap < 2 * mu; tw = log[(a, b)]; two += tw; bad['push'] += tw and k != 2
                for B in met:                           # load of B outside the arc must be served after the arc
                    first = min(i for i, j in enumerate(B.it) if a <= j <= b); pushed = first > 0
                    bad['push'] += pushed and not (tw and B.kind == 'E')
            bad['arc'] += not cost < C * W; worst = max(worst, F(cost, W)); lay += th * W; new += th * cost
        c = closure(d, v); tour = lambda r: sum(c[p][q] for p, q in zip([0] + r, r + [0]))
        true = S * sum(tour([j + 1 for j in B.it]) for B in bins) + sum(2 * d[j] * fl[j] for j in range(n)); old = S * tour(list(range(1, n + 1)))
        for s in range(S):
            t = 0
            for j in range(n): old += 2 * d[j] * fails(t, t + x[j][s], Q); t += x[j][s]
        bad['cost'] += not (true <= 2 * new and 2 * lay <= old and true < C * 2 * lay); wtot = max(wtot, F(true, 2 * lay))
    print('   ', N, 'routes,', heavyarcs, 'heavy arcs,', two, 'of them covered by two bins; worst arc ratio %.4f, worst route cost / lower bound %.4f' % (worst, wtot), bad)
    return not any(bad.values())
chk('1 construction: loads, span counts, no pushed load, failure count, every arc and every route below the constant', test_arcs(40000))

# ---------- 2. exact optima, independent demands, both policies, Q = 4
Q = 4
def metric(n):
    k = rnd.randrange(3)
    if k == 0: P = [(0, 0)] + [(rnd.randint(-9, 9), rnd.randint(-9, 9)) for _ in range(n)]; return [[abs(a[0] - b[0]) + abs(a[1] - b[1]) for b in P] for a in P]
    if k == 1: P = [0] + [rnd.randint(1, 23) for _ in range(n)]; return [[min(abs(a - b), 24 - abs(a - b)) for b in P] for a in P]
    return [[0 if i == j or i * j else 5 for j in range(n + 1)] for i in range(n + 1)]
def dtd(r, D, law):
    dist = {0: F(1)}; e = F(D[0][r[0]] + sum(D[a][b] for a, b in zip(r, r[1:])) + D[r[-1]][0])
    for j in r:
        nd = {}
        for s, p in dist.items():
            for z, q in law[j]: e += p * q * 2 * D[0][j] * fails(s, s + z, Q); nd[s + z] = nd.get(s + z, 0) + p * q
        dist = nd
    return e
def restock(r, D, law):
    nxt = [F(D[r[-1]][0])] * (Q + 1)                       # cost to go after serving the last customer, by stock
    for k in range(len(r) - 1, -1, -1):
        j = r[k]; arr = []
        for q in range(Q + 1):
            e = F(0)
            for z, p in law[j]: f = ceil(max(0, z - q), Q); e += p * (2 * D[0][j] * f + nxt[q - z + f * Q])
            arr.append(e)
        if k == 0: return D[0][j] + arr[Q]
        i = r[k - 1]; nxt = [min(D[i][j] + arr[q], D[i][0] + D[0][j] + arr[Q]) for q in range(Q + 1)]
def parts(s):
    if not s: yield []; return
    for k in range(len(s)):
        for c in it.combinations(s[1:], k):
            for q in parts([x for x in s[1:] if x not in c]): yield [(s[0],) + c] + q
best = F(0); good = True; cnt = 0; lim = True
while cnt < 300:
    n = rnd.choice([2, 3, 4, 4]); D = metric(n)
    if min(D[0][1:]) <= 0: continue
    law = {}
    while len(law) < n:
        lo = rnd.choice([0, 0, 1, 2]); hi = rnd.choice([3, 4, 5, 5, 6, 9]); p = F(rnd.randint(1, 19), 20)
        if lo * (1 - p) + hi * p <= Q: law[len(law) + 1] = [(lo, 1 - p), (hi, p)]
    mean = {i: sum(z * p for z, p in law[i]) for i in law}; A = {}; B = {}
    for k in range(1, n + 1):
        for S in it.combinations(range(1, n + 1), k):
            A[S] = min(dtd(r, D, law) for r in it.permutations(S)); B[S] = min(restock(r, D, law) for r in it.permutations(S))
    al = list(parts(list(range(1, n + 1)))); feas = [p for p in al if all(sum(mean[i] for i in s) <= Q for s in p)]
    V = [min(sum(T[s] for s in p) for p in al) for T in (A, B)]; E = [min(sum(T[s] for s in p) for p in feas) for T in (A, B)]
    good &= E[0] < C * V[0] and E[1] < C * V[1] and E[0] < C * V[1] and V[1] <= V[0]; best = max(best, E[0] / V[1]); cnt += 1
    for K in range(1, n + 1):                              # at most K routes, and exactly K routes: cap costs at most a factor 2K
        for sel in (lambda p: len(p) <= K, lambda p: len(p) == K):
            f = [p for p in feas if sel(p)]
            if f: lim &= all(min(sum(T[s] for s in p) for p in f) <= 2 * K * min(sum(T[s] for s in p) for p in al if sel(p)) for T in (A, B))
print('    300 instances; largest (restricted, detour) / (unrestricted, restocking) = %.4f' % best)
chk('2 exact optima: both ratios and the mixed ratio below the constant', good)
chk('2b with at most or exactly K routes: both ratios at most 2K', lim)

# ---------- 3. lower bound family: n customers at one point, demand 1+e with probability p
n, e = 10 ** 6, F(1, 10 ** 5); p = (F(1, 2) + e) / (1 + e)
r = n * (1 + p) / (1 + n * (F(1, 2) + e)); print('    ratio at least %.5f' % r)
chk('3 family exceeds constant - 0.001 and stays below the constant', C - F(1, 1000) < r < C)

# ---------- 4. limits of the statement: no triangle inequality; at most K routes
M = 1000; D = [[0, 1, M, 1], [1, 0, 1, 2], [M, 1, 0, 1], [1, 2, 1, 0]]; Q = 10; law = {1: [(0, F(1, 3)), (15, F(2, 3))], 2: [(1, F(1))]}; law[3] = law[1]
chk('4a without the triangle inequality: unrestricted 4+32/9, restricted at least 2M', dtd((1, 2, 3), D, law) == 4 + F(32, 9))
fine = True
for K in range(2, 7):
    a = [(K + 1) ** k for k in range(K)]; q = sum(a)
    fine &= [c for c in it.product(range(K + 1), repeat=K) if sum(x * y for x, y in zip(c, a)) == q] == [(1,) * K]
    fine &= F(2 * K * K, sum(2 * max(1, ceil(K * x, q)) for x in a)) >= F(K, 2)
chk('4b at most K routes: ratio at least K/2', fine)
print('ALL PASSED' if ok else 'FAILED'); sys.exit(0 if ok else 1)
