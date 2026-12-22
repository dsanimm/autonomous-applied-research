"""Exact (integer arithmetic) check of claim.md. Standard library only. Exit code 1 on any failure.
Model: t periods to go, inventory x, order 0<=q<=B at cost K*[q>0], then iid demand D, then cost h*(x+q-D)^+ + p*(x+q-D)^-;
V_0=0, V_t(x)=min(G_t(x), K+min_{x<y<=x+B}G_t(y)), G_t(y)=E[cost(y-D)+alpha*V_{t-1}(y-D)].
"""
import json, os, random, sys
from fractions import Fraction as F
from functools import lru_cache
HERE = os.path.dirname(os.path.abspath(__file__))
bad = 0
def check(name, ok, info=""):
    global bad
    bad += (not ok)
    print(("ok   " if ok else "FAIL ") + name, info)

def advantage(dem, B, K, p, T, lo, hi, h=1, alpha=F(1), cost=None):
    """exact dict x -> (G_T(x), K+min G_T(y)) for lo<=x<=hi; dem = one pmf {d:prob} or a list, dem[t-1] used with t to go"""
    dl = dem if isinstance(dem, list) else [dem] * T
    cost = cost or (lambda z: h * z if z > 0 else -p * z)
    mx = max(max(d) for d in dl)
    # integers: everything scaled by S_t
    base = 1
    for v in (F(K), F(p), F(h)): base = base * v.denominator // gcd(base, v.denominator)
    m = 1
    for d in dl:
        for v in d.values(): m = m * F(v).denominator // gcd(m, F(v).denominator)
    m *= F(alpha).denominator
    V, S = None, base
    for t in range(1, T + 1):
        a, b = lo - (T - t) * mx, hi + (T - t + 1) * B
        S2 = S * m
        w = [(d, int(F(q) * m)) for d, q in dl[t - 1].items()]
        al = F(alpha)
        wa = [(d, int(F(q) * al * m)) for d, q in dl[t - 1].items()]
        assert all(F(q) * al * m == x for (d, q), (_, x) in zip(dl[t - 1].items(), wa))
        G = []
        for y in range(a, b + 1):
            g = 0
            for (d, q), (_, qa) in zip(w, wa):
                c = F(cost(y - d)) * S
                assert c.denominator == 1
                g += q * c.numerator + (qa * V[y - d - Va] if V is not None else 0)
            G.append(g)
        KK = F(K) * S2
        assert KK.denominator == 1
        KK = KK.numerator
        n = len(G) - B
        O = [KK + min(G[i + 1:i + B + 1]) for i in range(n)]
        if t == T:
            return {a + i: (F(G[i], S2), F(O[i], S2)) for i in range(n) if lo <= a + i <= hi}
        V, Va, S = [min(G[i], O[i]) for i in range(n)], a, S2

def gcd(a, b):
    while b: a, b = b, a % b
    return a

def intervals(tab):
    """maximal runs of states where ordering is strictly better; None if some state is a tie"""
    r, runs = None, []
    for x in sorted(tab):
        o = tab[x][1] < tab[x][0]
        if o and (r is None): r = x
        if (not o) and r is not None: runs.append((r, x - 1)); r = None
    if r is not None: runs.append((r, max(tab)))
    return runs

def main():
    # 1. the small three-period instance, by two different programs
    dem = {2: F(19, 20), 8: F(1, 20)}; B, K, p, T = 3, 5, 7, 3
    tab = advantage(dem, B, K, p, T, -6, 12)
    for x in range(0, 6): print("   x=%d  no order %s  order %s" % (x, *tab[x]))
    check("T=3 instance: order at 3, do not order at 2, order at 1", tab[3][1] < tab[3][0] and tab[2][1] > tab[2][0] and tab[1][1] < tab[1][0])
    @lru_cache(None)
    def W(t, x, forced):  # plain recursion over order quantities
        if t == 0: return F(0)
        def J(q):
            return (K if q else 0) + sum(pr * (max(x + q - d, 0) + p * max(d - x - q, 0) + W(t - 1, x + q - d, None)) for d, pr in dem.items())
        if forced == 0: return J(0)
        if forced == 1: return min(J(q) for q in range(1, B + 1))
        return min(J(q) for q in range(B + 1))
    check("second program agrees on x=-6..12", all((W(3, x, 0), W(3, x, 1)) == tab[x] for x in tab))
    # 2. stored horizons
    inst = json.load(open(os.path.join(HERE, "instances.json")))
    done = []
    for r in inst:
        d = {int(k): F(v) for k, v in r["demand"].items()}
        assert sum(d.values()) == 1
        lo, mid, hi = r["order_low"], r["no_order"], r["order_high"]
        mean = sum(k * v for k, v in d.items())
        tb = advantage(d, r["B"], F(r["K"]), F(r["p"]), r["T"], lo, hi, alpha=F(r.get("alpha", "1")))
        ok = lo < mid < hi and mean < r["B"] and all(tb[z][1] < tb[z][0] for z in (lo, hi)) and tb[mid][1] > tb[mid][0]
        g = min(abs(tb[z][1] - tb[z][0]) for z in (lo, mid, hi))
        if not ok: check("T=%d" % r["T"], False)
        else: done.append(r["T"])
        print("   T=%2d alpha=%s order@%d no@%d order@%d  smallest strict margin %.5f" % (r["T"], r.get("alpha", "1"), lo, mid, hi, g))
    check("stored horizons", len(done) == len(inst), str(done))
    # 3. sanity test of the two-period theorem on random exact instances (independent, non-identical demands, convex costs)
    rnd = random.Random(5); n = 0; viol = 0
    for _ in range(4000):
        dl = []
        for _ in range(2):
            k = rnd.randint(1, 4); w = [rnd.choice([1, 1, 2, 5, 20, 60]) for _ in range(k)]
            q = {}
            for v in w:
                z = rnd.randint(0, 14); q[z] = q.get(z, 0) + F(v, sum(w))
            dl.append(q)
        p_, h_, e = rnd.randint(1, 25), rnd.randint(0, 4) , rnd.choice([0, 0, 1])
        cost = lambda z: (h_ * z if z > 0 else -p_ * z) + e * z * z
        tb = advantage(dl, rnd.randint(1, 10), rnd.randint(1, 60), p_, rnd.choice([1, 2]), -25, 32, alpha=rnd.choice([F(1), F(9, 10), F(1, 2)]), cost=cost)
        runs = intervals(tb); n += 1
        viol += (len(runs) > 1 or (len(runs) == 1 and runs[0][0] != -25))
    check("two-period theorem, %d random instances, violations" % n, viol == 0, viol)
    sys.exit(1 if bad else 0)
if __name__ == "__main__": main()
