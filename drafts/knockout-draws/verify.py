"""AI generated, unconfirmed.  Checks for paper.tex.  Run: python -B verify.py      (about half a minute, exits 1 on any failure)
      python -B verify.py --plant   alters Theorem 2 from "opponents of teams 7 and 8 fixed" to "opponent of team 8 fixed" and must fail.
All checks of impossibility use exact rational or integer arithmetic.  They show that a positive combination of order
inequalities W_i - W_j >= 0 is negative for EVERY format of the stated kind (maximum over all pairing decisions, so
random and history-dependent decisions are covered, the combination being linear in the format).
For Theorems 1 and 2 the first-round meetings forced by Step 1 of the proof are taken as given; Step 1 itself is checked for 8 teams.
Theorem 3 is only tested, in floating-point arithmetic."""
import os, sys, json, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache
import random
PLANT = "--plant" in sys.argv; T0 = time.time(); BAD = []
def chk(c, s):
    print("PASS" if c else "FAIL", s, "[%.0f s]" % (time.time() - T0), flush=True)
    if not c: BAD.append(s)
H = F(1, 2)
def matrix(n, f):
    """f(i,j) for i<j, teams 1..n; asserts strong stochastic transitivity"""
    p = [[H] * (n + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1): p[i][j] = F(f(i, j)); p[j][i] = 1 - p[i][j]
    assert all(H <= p[i][j] <= 1 for i in range(1, n) for j in range(i + 1, n + 1))
    assert all(p[i][j] <= p[i][j + 1] for i in range(1, n + 1) for j in range(1, n)), "not SST"
    return p
# ---- matrices of the proofs
def low(n, t): return lambda i, j: 1 if i <= n - t < j else H
def mC(n, e): return lambda i, j: 1 - e if (i == 1 and j >= 3) or (i == 2 and j >= n - 1) else H
def mD(n): return lambda i, j: F(3, 4) if i <= 2 and j >= n - 1 else H
def mK(n, e): return lambda i, j: 1 - e if i == 1 else H
def mB(n, e): return lambda i, j: 1 - e if i <= 2 < j else H
def mE(n, e): return lambda i, j: 1 - e if i <= 2 < j or (i == 3 and j >= n - 2) else H
def mM(e, d): return lambda i, j: (1 - d if j == 8 else 1 - e) if i <= 2 < j else (1 - e if 3 <= i <= 5 < j else H)
# ---- 8 teams, full evaluation
def matchings(s):
    if not s: return [()]
    return [((s[0], b),) + m for b in s[1:] for m in matchings([x for x in s[1:] if x != b])]
SEMI = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
def title4(p, S, k):
    g, h = [(S[a], S[b]) for a, b in SEMI[k]]; w = {}
    for (x, y), (u, v) in ((g, h), (g[::-1], h), (h, g), (h[::-1], g)):
        w[x] = p[x][y] * (p[u][v] * p[x][u] + p[v][u] * p[x][v])
    return w
def outcomes(p, m):
    for o in product((0, 1), repeat=4):
        q = 1; S = []
        for (a, b), c in zip(m, o):
            w, l = (a, b) if c == 0 else (b, a); q *= p[w][l]; S.append(w)
        yield o, q, tuple(sorted(S))
def best8(combo, m):
    """combo: list of (weight, matrix, i, j).  Maximum over all semifinal rules of sum weight*(W_i-W_j), first round m"""
    tot = {}
    for wt, p, i, j in combo:
        for o, q, S in outcomes(p, m):
            for k in range(3):
                w = title4(p, S, k); tot.setdefault(o, [0, 0, 0])[k] += wt * q * (w.get(i, 0) - w.get(j, 0))
    return sum(max(v) for v in tot.values())
ALL = matchings(list(range(1, 9))); CHALK = ((1, 8), (2, 7), (3, 6), (4, 5))
# Step 1
L = [matrix(8, low(8, t)) for t in (1, 2, 3)]
left = [m for m in ALL if all(best8([(1, p, i, i + 1)], m) >= 0 for p in L for i in range(1, 8))]
chk(len(ALL) == 105 and left == [CHALK], "n=8: three matrices exclude 104 of the 105 first rounds whatever follows")
left = [m for m in ALL if all(best8([(1, p, i, i + 1)], m) >= 0 for p in L[:2] for i in range(1, 8))]
two = [m for m in ALL if (1, 8) in m and (2, 7) in m]
chk(left == two and len(two) == 3, "n=8: the first two of them leave exactly the three first rounds with 1-8 and 2-7")
# Theorem 2
e = F(1, 100); c = F(1, 10**14)
combo = [(1, matrix(8, mM(e, e / 4)), 6, 7), (1, matrix(8, mD(8)), 1, 2), (10 / c, matrix(8, mC(8, c)), 7, 8)]
fam = two if not PLANT else [m for m in ALL if (1, 8) in m]
v = max(best8(combo, m) for m in fam)
chk(v < 0, "Theorem 2, n=8, %s: largest value of one positive combination over all formats is %.3g (must be < 0)" % ("opponents of 7 and 8 fixed" if not PLANT else "PLANTED: only the opponent of 8 fixed", float(v)))
# ---- Theorem 1 for n = 8, 16, 32, 64 : teams 4..n-3 form an anonymous block 'b'
def partial(A):
    if not A: yield (), (); return
    for m, f in partial(A[1:]): yield m, (A[0],) + f
    for b in A[1:]:
        for m, f in partial(tuple(x for x in A[1:] if x != b)): yield ((A[0], b),) + m, f
def reduced(n, combo, uniform=False):
    """combo: list of (p, {class: coefficient of its title probability}); classes 1,2,3,b,n-2,n-1,n.  Max over all later rounds (or value for uniform draws)"""
    r = n.bit_length() - 1; cl = [{1: 1, 2: 2, 3: 3, 'b': 4, n - 2: n - 2, n - 1: n - 1, n: n}] * 1; cl = cl[0]
    ps = [(p, co) for p, co in combo]
    def dfac(m): return 1 if m < 2 else (m - 1) * dfac(m - 2)
    def perm(a, b): return 1 if b == 0 else a * perm(a - 1, b - 1)
    @lru_cache(None)
    def val(rd, al, res):
        if rd > r:
            s = F(0); ch = al[0] if al else 'b'
            for p, co in ps:
                if co.get(ch):
                    q = co[ch]
                    for w, l in res: q = q * p[cl[w]][cl[l]]
                    s += q
            return s
        m = 2 ** (r - rd + 1); blk = m - len(al); best = None; avg = F(0)
        for mt, fr in partial(al):
            if len(fr) > blk or (blk - len(fr)) % 2: continue
            gm = mt + tuple((f, 'b') for f in fr); t = F(0)
            for o in product((0, 1), repeat=len(gm)):
                rs = [(x, y) if z == 0 else (y, x) for (x, y), z in zip(gm, o)]
                t += val(rd + 1, tuple(sorted(w for w, _ in rs if w != 'b')), tuple(sorted(res + tuple(rs), key=str)))
            best = t if best is None or t > best else best
            avg += t * F(perm(blk, len(fr)) * dfac(blk - len(fr)), dfac(m))
        return avg if uniform else best
    tot = F(0)
    for o in product((0, 1), repeat=3):
        rs = [(i, n + 1 - i) if z == 0 else (n + 1 - i, i) for i, z in zip((1, 2, 3), o)]
        tot += val(2, tuple(sorted(w for w, _ in rs)), tuple(sorted(rs, key=str)))
    return tot
def theorem1(n, e=F(1, 10**8), c=F(1, 10**16)):
    r = n.bit_length() - 1; N = n - 6; k1 = F(2**r) / e; k2 = F(n - 3) / e; k3 = F((n - 3) * (n - 4)) / (2 * e * e); k4 = F(2**r * 32 * (r + 2 * n), 3)
    return [(matrix(n, mK(n, e)), {2: k1 * (n - 4), 3: -k1, 'b': -k1, n - 2: -k1}),          # sum_{j=3}^{n-2} (W_2 - W_j)
            (matrix(n, mB(n, e)), {3: k2, 'b': k2, n - 2: -k2 * (n - 5)}),                     # sum_{j=3}^{n-3} (W_j - W_{n-2})
            (matrix(n, mE(n, e)), {n - 2: k3, n - 1: -k3}), (matrix(n, mD(n)), {1: k4, 2: -k4}),
            (matrix(n, mC(n, c)), {n - 1: k4 / c, n: -k4 / c})]
for n in (8, 16, 32, 64):
    r = n.bit_length() - 1; v = reduced(n, theorem1(n)); lim = F(9 - 3 * r) - F(12, n)
    chk(v < 0 and abs(v - lim) < F(1, 1000), "Theorem 1, n=%d, opponents of the three lowest fixed: largest value %.6f; the proof gives the upper bound %.4f as e -> 0" % (n, float(v), float(lim)))
t1 = [(co[i], p, j) for p, co in theorem1(8) for i in co for j in ((4, 5) if i == 'b' else (i,))]
fam1 = [CHALK] if not PLANT else fam                      # same combination, full 8-team evaluator, every team separate
def best_lin(terms, m):                                    # terms: (coefficient, matrix, team)
    tot = {}
    for wt, p, i in terms:
        for o, q, S in outcomes(p, m):
            for k in range(3): tot.setdefault(o, [0, 0, 0])[k] += wt * q * title4(p, S, k).get(i, 0)
    return sum(max(v) for v in tot.values())
v = max(best_lin(t1, m) for m in fam1)
chk(v < 0, "Theorem 1 again, n=8, all teams separate, %s: largest value %.6f" % ("first round 1-8,2-7,3-6,4-5" if not PLANT else "PLANTED: only the opponent of 8 fixed", float(v)))
# the block evaluator against a direct one (fold, then uniform draws)
def direct(n, p):
    @lru_cache(None)
    def w(S):
        if len(S) == 1: return {S[0]: F(1)}
        out = dict.fromkeys(S, F(0)); k = 0
        for A in combinations(S[1:], len(S) // 2 - 1):
            A = (S[0],) + A; B = tuple(x for x in S if x not in A); wa, wb = w(A), w(B); k += 1
            for a in A:
                for b in B: q = wa[a] * wb[b]; out[a] += q * p[a][b]; out[b] += q * p[b][a]
        return {x: y / k for x, y in out.items()}
    W = [F(0)] * (n + 1)
    for o in product((0, 1), repeat=n // 2):
        S = [i + 1 if z == 0 else n - i for i, z in enumerate(o)]; q = F(1)
        for x in S: q *= p[x][n + 1 - x]
        for x, y in w(tuple(sorted(S))).items(): W[x] += q * y
    return W
ok = True
for n in (8, 16):
    p = matrix(n, mE(n, F(1, 10))); W = direct(n, p)
    for i in ((1, 3, n - 2, n - 1) if n == 8 else (n - 1,)): ok &= reduced(n, [(p, {i: F(1)})], uniform=True) == W[i]
chk(ok, "block evaluator agrees exactly with a direct evaluation (8 and 16 teams, fixed first round then uniform draws)")
# ---- Theorem 3: 1-8 fixed, everything else drawn: test on random SST matrices (a test, the proof is in the paper)
def uniform8(p, fam):
    W = [0] * 9
    for m in fam:
        for o, q, S in outcomes(p, m):
            for k in range(3):
                for x, y in title4(p, S, k).items(): W[x] += q * y
    return [x / (3 * len(fam)) for x in W]
rng = random.Random(4)
def rsst(levels):
    p = [[0.5] * 9 for _ in range(9)]
    for i in range(7, 0, -1):
        for j in range(i + 1, 9):
            lo = max(p[i][j - 1] if j - 1 > i else .5, p[i + 1][j] if i + 1 < j else .5)
            p[i][j] = lo if rng.random() < .6 else rng.choice([x for x in levels if x >= lo] or [lo])
    for i in range(1, 9):
        for j in range(i + 1, 9): p[j][i] = 1 - p[i][j]
    return p
fam8 = [m for m in ALL if (1, 8) in m]; mn = 1
for _ in range(500):
    W = uniform8(rsst([.5, .6, .75, .9, .99, 1.]), fam8); mn = min(mn, min(W[i] - W[i + 1] for i in range(1, 8)))
chk(mn > -1e-12, "Theorem 3: 1-8 fixed, rest drawn: no reversal on 500 random matrices (smallest margin %.1e)" % mn)
# ---- Proposition 4: first round of 8 teams played game by game
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "game_by_game.json")))
MP = []
for u in D["matrices"]:
    it = iter(u); p = [[50] * 9 for _ in range(9)]
    for i in range(1, 9):
        for j in range(i + 1, 9): p[i][j] = next(it); p[j][i] = 100 - p[i][j]
    assert all(50 <= p[i][j] <= 100 for i in range(1, 8) for j in range(i + 1, 9)) and all(p[i][j] <= p[i][j + 1] for i in range(1, 9) for j in range(1, 8)); MP.append(p)
@lru_cache(None)
def leafrow(k, i, S):
    p = MP[k]; out = []
    for s in range(3): w = title4(p, S, s); out.append(w.get(i, 0) - w.get(i + 1, 0))
    return out
def game_max(forced, rows):
    memo = {}
    def val(st):
        if st in memo: return memo[st]
        if len(st) == 4:
            S = tuple(sorted(w for w, _ in st)); t = [0, 0, 0]
            for k, i, wt in rows:
                q = wt; p = MP[k]
                for w, l in st: q *= p[w][l]
                if q:
                    for s, x in enumerate(leafrow(k, i, S)): t[s] += q * x
            r = max(t)
        else:
            used = {x for g in st for x in g}; rem = [x for x in range(1, 9) if x not in used]
            r = max(val(st | {(a, b)}) + val(st | {(b, a)}) for a, b in ([forced[st]] if st in forced else combinations(rem, 2)))
        memo[st] = r; return r
    return val(frozenset())
CASES = {frozenset((frozenset(map(tuple, st)), tuple(g)) for st, g in f): rows for f, rows in D["cases"]}
used = [0]
def excluded(forced):
    """True if every completion of these pairing decisions is excluded by a stored case, branching on one undecided position at a time"""
    key = frozenset(forced.items())
    if key in CASES:
        used[0] += 1; assert all(wt > 0 for _, _, wt in CASES[key]); return game_max(forced, CASES[key]) < 0
    fr = [frozenset()]; cand = []
    while fr:
        nx = []
        for st in fr:
            if st not in forced: cand.append(st)
            elif len(st) < 2: a = forced[st]; nx += [st | {a}, st | {a[::-1]}]
        fr = nx
    if not cand: return False
    for st in sorted(cand, key=lambda s: (sum(w > l for w, l in s), len(s), sorted(s))):
        rem = [x for x in range(1, 9) if x not in {y for g in st for y in g}]
        op = [(rem[0], b) for b in rem[1:]] if len(rem) == 4 else list(combinations(rem, 2))   # with 4 teams left the order of the two games carries no information for later pairings beyond the results
        if all(any(key | {(st, a)} <= c for c in CASES) for a in op): return all(excluded({**forced, st: a}) for a in op)
    return False
ok = excluded({})
chk(ok and used[0] == len(CASES), "Proposition 4, n=8, first round game by game: all formats excluded, %d exact cases, %d matrices" % (used[0], len(MP)))
# ---- numbers quoted in the paper
EX3 = [32.44, 29.96, 19.8, 5.19, 5.19, 3.3, 3.3, 0.8]
def det(p, m, rule):
    W = [F(0)] * 9
    for o, q, S in outcomes(p, m):
        for x, y in title4(p, S, rule(o, S)).items(): W[x] += q * y
    return W
def bracket(o, S):
    a = CHALK[0][o[0]]; b = CHALK[3][o[3]]
    return [k for k in range(3) if any({S[x], S[y]} == {a, b} for x, y in SEMI[k])][0]
p = matrix(8, lambda i, j: F(4, 5) if (i <= 2 and j >= 4) or (i == 3 and j >= 6) or (4 <= i <= 7 and j == 8) else H)
W = det(p, CHALK, lambda o, S: 2)
chk([round(float(100 * x), 2) for x in W[1:]] == [34.92, 28.77, 21.63, 5.05, 5.05, 1.82, 1.95, 0.80], "worked example, highest-lowest reseeding: title chances in per cent " + str([round(float(100 * x), 2) for x in W[1:]]))
W = uniform8(p, fam8)
chk([round(float(100 * x), 2) for x in W[1:]] == EX3, "same matrix, 1-8 fixed and the rest drawn: " + str([round(float(100 * x), 2) for x in W[1:]]))
p = matrix(8, lambda i, j: 1 if (i <= 5 and j >= 7) or (i <= 2 and j == 6) else H); W = det(p, CHALK, bracket)
chk(W[1] == F(1, 4) and W[2] == F(3, 8), "fixed bracket, Vu's matrix: W_1 = 1/4, W_2 = 3/8")
print("ALL PASS" if not BAD else "FAILED: %d" % len(BAD)); sys.exit(bool(BAD))
