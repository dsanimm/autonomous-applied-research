"""Re-checks the theorem of proof.md. Exit code 0 = every check passes (about a minute).
A. All substitutions satisfying Definition 3.1 of arXiv:1707.02370 (built from G, D and conjugation, nothing else
   assumed), N <= NA: they equal the explicit list of proof.md Step 1, and generate F3 <=> listed as morphic in Prop 4.5.
B. Steps 1-4 of proof.md on every authentic substitution with N <= NB (built from the explicit list).
C. Listed rows: an explicit product of the paper's moves A_xy, P_xy, E_xy reproduces the row.
D. Test independent of folding, N <= 13: x -> sigma(x) on G^3, G = S3 or S4, is a bijection for morphic rows and fails
   to be one (for S3 or S4) for the others.
E. Random authentic substitutions with 101 to 1001 letters."""
import sys, random, itertools
from math import gcd
import numpy as np
from core import authentic, folds_to_rose
NA, NB = 33, 47
SW = str.maketrans('bc', 'cb')

def rot(w, m): return w[m:] + w[:m]
def cut(w, l): return w[:l], w[l:2*l], w[2*l:]
def explicit_class(N, q, l):
    """Step 1: non-a letters at E and E+l"""
    E = [j for j in range(N) if (2*q*j) % N < 2*q and (2*q*j) % N % 2 == 0]
    w = ['a']*N
    for j in E:
        assert w[j] == 'a'; w[j] = 'b'
    for j in E:
        assert w[(j+l) % N] == 'a'; w[(j+l) % N] = 'c'
    return ''.join(w)
def params(N):
    return [(q, pow(2*q, -1, N)) for q in range(1, (N+1)//2) if gcd(2*q, N) == 1 and 2*pow(2*q, -1, N) < N]
def good2(U, V, x):              # two-letter word pair is special Sturmian: determinant 1, UV balanced, as positions test
    w = U+V; N = len(w); q = sum(c in x for c in w)
    if (len(U)*q - sum(c in x for c in U)*N) != 1: return False
    res = [(q*j) % N for j in range(N) if w[j] in x]
    s = set(res); st = [h for h in s if (h-1) % N not in s]
    return len(st) == 1          # letters x sit on q consecutive residues
def is_auth(s):
    a, b, c = s
    return good2(a, b+c, 'bc') and good2(a+b, c, 'c') and good2(a+b, c, 'b')
def explicit(N):
    out = set()
    for q, l in params(N):
        w = explicit_class(N, q, l)
        for v in (w, w.translate(SW)):
            for m in range(N):
                s = cut(rot(v, m), l)
                if is_auth(s): out.add(s)
    return out
def vkn(k, n):
    A, B = 'a'*k+'ba', 'a'*k+'ca'
    return A+B+(A+B)*(n-1)+A+'a'*k+'c'
def table(N):                    # rows m = 0..N-k-4 are 'morphic' in Prop 4.5, m = N-k-2..N-2 are 'good'
    mor, good = {}, set()
    for k in range(N):
        for n in range(1, N):
            if (2*n+2)*(k+2)-1 == N:
                for sw in (0, 1):
                    for m in range(N):
                        s = cut(rot(vkn(k, n), m), k+2)
                        if sw: s = tuple(x.translate(SW) for x in s)
                        if m <= N-k-4: mor[s] = k
                        elif N-k-2 <= m <= N-2: good.add(s)
    return mor, good
def printed_rows_ok():           # rows as printed in the paper, against the rotation index used above
    for k in range(4):
        for n in range(1, 5):
            v = vkn(k, n); N = len(v); a = lambda i: 'a'*i; K = k+1
            f = lambda m: cut(rot(v, m), k+2)
            for l in range(K):
                X, Y = a(k-l)+'b'+a(l+1), a(k-l)+'c'+a(l+1)
                assert f(l) == (X, Y, (X+Y)*(n-1)+X+a(k-l)+'c'+a(l))
            P, Q = a(K)+'c', a(K)+'b'
            assert f(K) == (P, Q, (P+Q)*(n-1)+P+a(k)+'b')
            P, Q = 'c'+a(K), 'b'+a(K)
            assert f(2*K) == (P, Q, (P+Q)*(n-1)+'c'+a(k)+Q)
            P, Q = a(K)+'b', a(K)+'c'
            assert f(2*K+1) == (P, Q, (P+Q)*(n-1)+a(k)+'b'+Q)
            if k: assert f(N-k-4) == ('ab'+a(k), 'ac'+a(k), 'b'+a(k)+'ac'+a(k)+('ab'+a(k)+'ac'+a(k))*(n-1))
            assert f(N-k-3) == ('b'+a(K), 'c'+a(k)+'b', (a(K)+'c'+a(K)+'b')*(n-1)+a(K)+'c'+a(K))
            assert f(N-k-2) == (a(K)+'c', a(k)+'ba', (a(k)+'c'+a(K)+'ba')*(n-1)+a(k)+'c'+a(K)+'b')
            assert f(N-2) == ('ac'+a(k), 'b'+a(K), ('c'+a(K)+'b'+a(K))*(n-1)+'c'+a(K)+'b'+a(k))
            assert f(N-1) == ('c'+a(k)+'b', a(K)+'c', (a(K)+'b'+a(K)+'c')*(n-1)+a(K)+'b'+a(K))
def gaps(w):                     # cyclic list (letter, number of a's just before it)
    i = max(j for j, c in enumerate(w) if c != 'a'); w = rot(w, i+1); out, r = [], 0
    for c in w:
        if c == 'a': r += 1
        else: out.append((c, r)); r = 0
    return out
def compose(f, g):               # f after g
    return {x: ''.join(f[y] for y in g[x]) for x in 'abc'}
def A_(x, y): d = dict(zip('abc', 'abc')); d[x] = x+y; return d
def P_(x, y): d = dict(zip('abc', 'abc')); d[x] = y+x; return d
def certificate(s, k):           # Step 4 of proof.md
    U, V, W = s; i = U.index(U.strip('a')); y, z = U.strip('a'), V.strip('a')
    w = U+V+W; L = k+2
    pos = [j for j, c in enumerate(w) if c != 'a']
    t = next((t for t, j in enumerate(pos) if j != i+t*L), None)     # None = wrap
    left = i >= 1 and t is not None                                  # letters written aY, aZ ; else Ya, Za
    moves = []
    if left: moves += [P_(y, 'a')]*(i-1)+[P_(z, 'a')]*(i-1)+[A_(y, 'a')]*(k+1-i)+[A_(z, 'a')]*(k+1-i)
    else:    moves += [P_(y, 'a')]*i+[P_(z, 'a')]*i+[A_(y, 'a')]*(k-i)+[A_(z, 'a')]*(k-i)
    T = len(pos) if t is None else t
    e = T if left else T-1                                           # index of the defective block
    d, o = (y, z) if e % 2 == 0 else (z, y)                          # its letter and the other one
    mk = P_ if left else A_
    # triple (a, o, d) -> d-slot full block, o-slot full block, c-slot bare letter d, then pad c-slot by blocks
    first = {'a': ('a' if d == y else o), 'b': ('a' if d == z else o), 'c': d}
    # a_d -> a d  (left) or d a (right) via A_/P_ on letter a ; o -> a o or o a via P_/A_
    moves.append(mk(o, 'a')); moves.append((A_ if left else P_)('a', d))
    moves.append(first)
    dom = ['a' if j % 2 == 0 else 'b' for j in range(2, len(pos))]   # blocks of sigma(c) as a = sigma(a), b = sigma(b)
    for x in reversed(dom[:e-2]): moves.append(P_('c', x))  # last P applied ends up leftmost
    for x in dom[e-1:]: moves.append(A_('c', x))
    cur = dict(zip('abc', 'abc'))
    for mv in moves: cur = compose(cur, mv)
    return cur, moves
def whitehead_edges(w):
    return {(w[i], w[(i+1) % len(w)]) for i in range(len(w))}
HEX = {('b', 'c'), ('c', 'b'), ('b', 'a'), ('a', 'b'), ('c', 'a'), ('a', 'c')}

def steps(s, listed):
    w = ''.join(s); N = len(w); l = len(s[0]); q = w.count('b'); R = gaps(w); r = l-s[0].count('a')
    assert len(s[1]) == l and w.count('c') == q and (2*l*q-1) % N == 0 and r == (2*l*q-1)//N and q > r >= 1 and r % 2
    assert all(R[i][0] != R[i-1][0] for i in range(2*q))
    M = [[x.count(c) for x in s] for c in 'abc']
    det = sum(M[0][i]*(M[1][(i+1)%3]*M[2][(i+2)%3]-M[1][(i+2)%3]*M[2][(i+1)%3]) for i in range(3)); assert abs(det) == 1
    L = N//(2*q); assert {x for _, x in R} == {L-1, L}
    const = any(len({x for c, x in R if c == z}) == 1 for z in 'bc')
    m = N % (2*q); assert const == (m in (1, 2*q-1)) == (r == 1) and m != 1
    if r == 1:
        assert m == 2*q-1 and l == L+1 and sorted(x for _, x in R)[:2] == ([L-1, L])
        i, j = (x.index(x.strip('a')) for x in s[:2]); assert len(s[0].strip('a')) == len(s[1].strip('a')) == 1
        assert j in (i, i-1) and (s in listed) == (i == j)
    else:                        # after removing L-1 a's in front of every b and c the cyclic word has a hexagonal graph
        red = ''.join('a'*(x-L+1)+c for c, x in R); assert whitehead_edges(red) - {('a', 'a')} == HEX and ('a', 'a') not in whitehead_edges(red)
        assert s not in listed
    return r

def group(n):
    G = list(itertools.permutations(range(n))); ix = {g: i for i, g in enumerate(G)}
    return np.array([[ix[tuple(g[h[x]] for x in range(n))] for h in G] for g in G])
def bijective(s, T):
    n = len(T); g = np.indices((n, n, n)).reshape(3, -1); val = []
    for w in s:
        cur = g['abc'.index(w[0])]
        for c in w[1:]: cur = T[cur, g['abc'.index(c)]]
        val.append(cur)
    return len(np.unique(val[0]*n*n+val[1]*n+val[2])) == n**3

if __name__ == '__main__':
    printed_rows_ok()
    tot = mor = 0; S3, S4 = group(3), group(4); wit = [0, 0]
    for N in range(3, NB+1):
        X = explicit(N) if N % 2 else set()
        if N <= NA: assert set(authentic(N)) == X
        T, good = table(N); listed = set(T)
        assert listed <= X and good <= X and not listed & good
        for s in X:
            r = steps(s, listed); g = folds_to_rose(s); assert g == (s in listed); assert (r == 1) == (s in listed or s in good)
            if g:
                c, mv = certificate(s, T[s]); assert (c['a'], c['b'], c['c']) == s, (s, c)
            if N <= 13:
                if g: assert bijective(s, S3) and bijective(s, S4)
                elif not bijective(s, S3): wit[0] += 1
                else: assert not bijective(s, S4), s; wit[1] += 1
            tot += 1; mor += g
    print('A-D ok. N <= %d from the definition, N <= %d from the explicit list: authentic %d, generate F3 %d' % (NA, NB, tot, mor))
    print('   non-automorphisms with N <= 13 detected in S3: %d, only in S4: %d' % tuple(wit), flush=True)
    random.seed(1); cnt = {True: 0, False: 0}; one = 0
    while cnt[False] < 60 or cnt[True] < 60:
        N = random.randrange(101, 1002, 2); p = params(N); p1 = [x for x in p if (2*x[0]*x[1]-1) == N]
        if random.random() < .5: p = p1
        if not p: continue
        q, l = random.choice(p); w = rot(explicit_class(N, q, l), random.randrange(N))
        if random.random() < .5: w = w.translate(SW)
        s = cut(w, l)
        if not is_auth(s): continue
        listed = set(table(N)[0]) if len(s[0])-s[0].count('a') == 1 else set()
        r = steps(s, listed); g = folds_to_rose(s); assert g == (s in listed); cnt[g] += 1; one += (r == 1 and not g)
    print('E ok: random, 101..1001 letters: automorphisms %d, not %d (of these %d with one non-a letter in sigma(a))' % (cnt[True], cnt[False], one))
