"""Shared code: special Sturmian morphisms, authentic PWWF substitutions straight from Definition 3.1,
and a test for generating F3 by Stallings folding."""
from math import gcd

def sturmian(N):
    """{l: [words x of length N over '01']}: all special Sturmian morphisms (0->x[:l], 1->x[l:]), |x|=N.
    Standard ones are products of G:(0->0,1->01), D:(0->10,1->1); the rest are their conjugates."""
    out = {}
    stack = [('0', '1')]
    while stack:
        u, v = stack.pop()
        if len(u) + len(v) == N:
            L = set()
            U, V = u, v
            L.add((U, V))
            while U[0] == V[0]:
                x = U[0]; U = U[1:] + x; V = V[1:] + x; L.add((U, V))
            U, V = u, v
            while U[-1] == V[-1]:
                x = U[-1]; U = x + U[:-1]; V = x + V[:-1]; L.add((U, V))
            assert len(L) == N - 1
            out.setdefault(len(u), set()).update(a + b for a, b in L)
        elif len(u) + len(v) < N:
            stack.append((u, u + v)); stack.append((v + u, v))   # f∘G, f∘D
    return out

def authentic(N):
    """all (sigma(a),sigma(b),sigma(c)) with total length N satisfying Definition 3.1, no other assumption"""
    S = sturmian(N)
    M = {l: {int(x, 2) for x in xs} for l, xs in S.items()}
    res = []
    full = (1 << N) - 1
    for l, m in M.items():
        for C in m:            # letter c, from pi_{a->b}
            for B in m:        # letter b, from pi_{c->a}
                if B & C: continue
                for k in M:
                    if k < l and (B | C) in M[k]:
                        w = ''.join('b' if B >> (N-1-i) & 1 else 'c' if C >> (N-1-i) & 1 else 'a' for i in range(N))
                        res.append((w[:k], w[k:l], w[l:]))
    return res

def folds_to_rose(words, alphabet='abc'):
    """True iff the words generate the free group on alphabet (then three words are a basis of F3)."""
    par = [0]
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    edges = []
    for w in words:
        prev = 0
        for i, ch in enumerate(w):
            if i == len(w) - 1: nxt = 0
            else: par.append(len(par)); nxt = len(par) - 1
            edges.append((prev, ch, nxt)); prev = nxt
    while True:
        o, n, changed = {}, {}, False
        for p, ch, q in edges:
            p, q = find(p), find(q)
            r = o.setdefault((p, ch), q)
            if find(r) != find(q): par[find(r)] = find(q); changed = True
            r = n.setdefault((q, ch), p)
            if find(r) != find(p): par[find(r)] = find(p); changed = True
        edges = list({(find(p), ch, find(q)) for p, ch, q in edges})
        if not changed: break
    return len({find(x) for x in range(len(par))}) == 1 and {e[1] for e in edges} == set(alphabet)
