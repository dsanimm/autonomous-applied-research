"""Checks for paper.tex (AI generated, unconfirmed).  python -B verify.py [--claim VALUE]
Exit 0 if every check passes, 1 otherwise.  --claim replaces the constant c = 1+2cos(2pi/7) in the
main statement; a value more than 0.002 away must make the script fail (it tests 0.02 and 0.15 on itself).

 1  identities, exactly, in Q[z]/(z^3+z^2-2z-1)
 2  epoch inequalities (a),(b),(c), unfinished phases, last epoch, on a grid
 3  value of the two-parameter family (Proposition 5): the supremum equals the claimed constant
 4  the adversary itself, with the parameters of the proof and exact rational arithmetic, against fixed,
    random and exhaustively enumerated policies.  Both costs are recomputed from the raw request list.
    Small games: the proof's offline schedule is compared with an exact dynamic program.
 5  the same with integer time, integer quantities, integer rates (Corollary 2)
 6  ordinary demand: three threshold rules against the exact optimum (illustration, no pass/fail on size)"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import sys, math, random, itertools
from bisect import bisect_right
from fractions import Fraction as Fr
import numpy as np

z = 2*math.cos(2*math.pi/7); TRUE_C = 1+z; x0 = 1/z; h0 = z-1/z
R = lambda v: Fr(v).limit_denominator(10**7)
X0 = R(x0); H0 = R(h0)

# ---------- 1. exact algebra ----------
def red(p):                                   # reduce coefficient list modulo z^3 = 1+2z-z^2
    p = list(p)
    while len(p) > 3:
        t = p.pop(); n = len(p); p[n-3] += t; p[n-2] += 2*t; p[n-1] -= t
    return p+[0]*(3-len(p))
def mul(p, q):
    r = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i+j] += a*b
    return red(r)
add = lambda *ps: [sum(t) for t in zip(*ps)]
def identities():
    one, Z, X, H = [1, 0, 0], [0, 1, 0], [-2, 1, 1], [2, 0, -1]     # x0 = z^2+z-2, h = 2-z^2
    C = add(one, Z)
    return (mul(Z, X) == one and add(X, H) == Z and add(one, X) == mul(C, X) and add(one, X, H) == C
            and mul(C, add(one, H)) == add(one, C) and abs(h0-2*math.cos(3*math.pi/7)) < 1e-14
            and abs(z**3+z*z-2*z-1) < 1e-13 and 0 < h0 < x0 < 1)
# ---------- 2. inequalities ----------
def inequalities(c):
    x = np.arange(0, 3.0001, .005); y = np.arange(0, 3.0001, .01); t = -1e-9
    below = x[x < x0]; above = np.append(x[x >= x0], x0); y = np.append(y, h0)
    th = np.linspace(0, 1, 41)[:, None]
    a = (1+above+h0-c).min()
    b = (2+above.min()+th*h0+(1-th)*y-c*(1+np.minimum(h0, y))).min()
    return ((1+below-c*below).min() >= t and a >= t and b >= t and 3+x0-c*(1+h0) >= t
            and 1-c*(1+h0) >= -c-1e-9)
# ---------- 3. family ----------
def family():
    p = np.arange(.3, 1.5, .001)[:, None]; h = np.arange(0, 2, .001)[None, :]; k = np.minimum(h, 1)
    return float(np.minimum(np.minimum((1+1/np.minimum(p, 1)), 1+p+h), (2+p+k)/(1+k)).max())
# ---------- 4, 5. the adversary ----------
class Broken(Exception): pass
def play(phase, wait, N, al, be, K=Fr(1), b=0, unit=None):
    """phase(left)->(x, share of the rest of F shipped); wait(left)->list of (time, share of what is left):
    time<0: before the due date, at fraction 1+time of the way; time>=0: when the whole F would have delay time*K.
    unit=1: integer time and quantities (K must be large).  Returns requests, ALG shipments, offline order times."""
    eps = Fr(1, 4*N); W = Fr(4496, 1000)*N+b+1; kap = eps/(8*W)               # 4.496 >= 2c
    q = max(Fr(2), 2*be/al)
    if unit is None:
        L = eps*K/al/2; tau = None
    else:
        q = Fr(math.ceil(q)); tau = Fr(1)
        need = max(4*W*N/eps*kap**-N, 4/(min(Fr(1), al/be)*eps)); L = Fr(math.ceil(need))*q**N
        assert al*L <= eps*K and be*L <= W*K
    grid = (lambda t: t) if unit is None else (lambda t: Fr(math.ceil(t)))
    size = (lambda v: v) if unit is None else (lambda v: Fr(math.ceil(v)))
    req = []; ship = []; off = []; now = Fr(0); played = 0
    while played < N:
        s = now; due = s+L; Q = size(H0*K/(al*L)); F = len(req); req.append((s, due, Q)); left = Fr(1); i = 0
        if not H0*K <= al*Q*L <= (H0+eps)*K: raise Broken("size of F")
        while True:
            i += 1; l = L*kap**i; D = size(W*K/(be*l)); d = len(req); req.append((now, now, D))
            if not W*K <= be*D*l <= 2*W*K: raise Broken("size of d")
            tt = tau or min(eps*l/(4*W*N), min(Fr(1), al/be)*eps*L/4)
            x, f = phase(left); T = grid(now+x*K/(be*D)); x = be*D*(T-now)/K
            ship.append((T, {d: Fr(1), F: left*f})); left *= 1-f; played += 1; a = now; now = T+tt
            if not T <= s+eps*L: raise Broken("T1")
            if x >= X0 or played == N: break
        off.append(a)
        if x < X0: return req, ship, off, [F] if left else []
        Tl = T
        if left:
            for when, f in wait(left):
                t = grid(s+(1+when)*L if when < 0 else due+when*K/(be*Q)); t = max(t, Tl); Tl = t
                ship.append((t, {F: left*f})); left *= 1-f
                if not left: break
            if left: raise Broken("policy left F unserved")
            now = max(due, Tl)+min(Fr(1), al/be)*eps*L/4 if unit is None else max(due, Tl)+1
        else: now = due
        L = L/q
    off.append(max(due, Tl))                                 # one more order for a last F left over
    return req, ship, off, []
def unit_cost(r, u, al, be):
    return al*(r[1]-u) if u <= r[1] else be*(u-r[1])
def alg_cost(req, ship, al, be, K, open_):
    got = [Fr(0)]*len(req); tot = K*len(ship)
    for T, m in ship:
        for j, f in m.items():
            if f:
                if T < req[j][0]: raise Broken("served before arrival")
                got[j] += f; tot += f*req[j][2]*unit_cost(req[j], T, al, be)
    for j, g in enumerate(got):
        if g != 1 and j not in open_: raise Broken("request not served once")
    return tot                                               # open requests are charged nothing
def sched_cost(req, times, al, be, K):
    times = sorted(set(times)); tot = K*len(times)
    for r in req:
        k = bisect_right(times, r[1]); c = []
        if k and times[k-1] >= r[0]: c.append(unit_cost(r, times[k-1], al, be))
        if k < len(times): c.append(unit_cost(r, times[k], al, be))
        tot += r[2]*min(c)
    return tot
def exact_opt(req, al, be, K):
    ts = sorted({t for r in req for t in r[:2]}); n = len(ts); best = []; ans = None
    def c(r, u): return None if u < r[0] else r[2]*unit_cost(r, u, al, be)
    for j in range(n):
        v = sum((c(r, ts[j]) for r in req if r[1] <= ts[j]), Fr(0))
        for i in range(j):
            s = best[i]
            for r in req:
                if ts[i] < r[1] <= ts[j]:
                    p, q = c(r, ts[i]), c(r, ts[j]); s += q if p is None else min(p, q)
                    if s >= v: break
            v = min(v, s)
        best.append(v+K); tail = [c(r, ts[j]) for r in req if r[1] > ts[j]]
        if None not in tail:
            s = best[j]+sum(tail); ans = s if ans is None else min(ans, s)
    return ans
fix = lambda x, f, y: ((lambda l: (R(x), Fr(f))), (lambda l: [(R(y), Fr(1))]))
def rnd(r):
    xs = [0, .2, .5, x0-.01, X0, X0, .9, 1, 1.3]; p = r.random()
    ws = [[(0, 1)], [(.1, 1)], [(h0, 1)], [(h0, 1)], [(.7, 1)], [(-.5, 1)], [(-.5, .5), (h0, 1)], [(0, .5), (h0, 1)]]
    return ((lambda l: (R(r.choice(xs)), Fr(1) if r.random() < p else r.choice([Fr(0), Fr(0), Fr(1, 2)]))),
            (lambda l: [(R(a), Fr(f)) for a, f in r.choice(ws)]))
def script(moves):
    it = iter(moves); cur = [None]
    def ph(l): cur[0] = next(it); return R(cur[0][0]), Fr(cur[0][1])
    return ph, (lambda l: [(R(cur[0][2]), Fr(1))])
def games(c, seed=3, full=True):
    r = random.Random(seed); ok = True; worst = 9e9; cnt = 0; gap = 0; best_ratio = {}
    def one(pol, N, a, b, K=Fr(1), unit=None, dp=False):
        nonlocal ok, worst, cnt, gap
        req, ship, off, open_ = play(*pol, N, Fr(a), Fr(b), K, unit=unit)
        A = alg_cost(req, ship, Fr(a), Fr(b), K, open_)/K; S = sched_cost(req, off, Fr(a), Fr(b), K)/K
        e = float(A)-c*float(S); worst = min(worst, e); cnt += 1
        ok &= e >= -c-2 and A >= N and S <= 2*N+1
        if dp:
            O = exact_opt(req, Fr(a), Fr(b), K)/K; ok &= O <= S; gap = max(gap, float(S-O))
        return float(A/S)
    for a, b in ((1, 1), (1, 1000), (50, 1)):
        for nm, p in (("x0, ship F early", fix(X0, 1, 0)), ("x0, leave F, y=h", fix(X0, 0, h0)),
                      ("x=1, ship F early", fix(1, 1, 0)), ("x=1, leave F, y=0", fix(1, 0, 0)),
                      ("x=1, leave F, y=1", fix(1, 0, 1)), ("x just below x0", fix(x0-1e-4, 1, 0))):
            best_ratio[nm, a, b] = round(one(p, 60 if nm[:3] != "x j" else 25, a, b), 3)
        for _ in range(60 if full else 5): one(rnd(r), 8, a, b, dp=full and _ < 12)
    if full:
        mv = list(itertools.product((0, .5, x0-.001, X0, 1), (0, .5, 1), (0, h0/2, h0, .8)))
        mv = [m for m in mv if not (m[0] < .8 and m[2] != 0)]
        for m in itertools.product(mv, repeat=2): one(script(m), 2, 1, 3)
        K = Fr(10)**45                                       # integer time, quantities and rates
        for N in (2, 3):
            for a, b in ((1, 1), (1, 5), (3, 1)):
                for p in (fix(X0, 1, 0), fix(X0, 0, h0), fix(.5, 0, .3), rnd(r), rnd(r)): one(p, N, a, b, K, 1)
    return ok, worst, cnt, gap, best_ratio
# ---------- 6. ordinary demand ----------
def ordinary(seed, rate, notice, al, be, K, T=360):
    """whole days; number of customer orders per day Poisson(rate), size 1..5, due 0..notice days later"""
    g = np.random.default_rng(seed); n = g.poisson(rate, T); a = np.repeat(np.arange(T), n)
    t = a+g.integers(0, notice+1, a.size); q = g.integers(1, 6, a.size).astype(float); E = T+notice+60
    def rule(theta, eta):
        open_ = np.ones(a.size, bool); cost = 0.
        for day in range(E):
            late = open_ & (t <= day); d = be*(q*(day-t))[late].sum()
            if late.any() and d >= theta*K:
                cost += K+d; open_ &= ~late; bud = eta*K
                for j in sorted(np.flatnonzero(open_ & (a <= day)), key=lambda j: t[j]):
                    w = al*q[j]*(t[j]-day)
                    if w > bud: break
                    bud -= w; cost += w; open_[j] = False
        if open_.any(): raise Broken("rule left demand")
        return cost
    INF = 1e18; best = np.full(E+1, INF); best[0] = 0; ans = INF      # index day+1; 0 = no order yet
    for j in range(E):
        for i in range(j, -1, -1):                            # previous order on day i-1; i = 0: none
            m = (t > i-1) & (t <= j); cj = be*(j-t[m]); ci = np.where(a[m] <= i-1, al*(t[m]-i+1), INF) if i else INF
            v = K+(q[m]*np.minimum(ci, cj)).sum()
            if v >= best[j+1]: break                          # v only grows as i falls, so no earlier i is better
            best[j+1] = min(best[j+1], best[i]+v)
        if j >= int(a.max()): ans = min(ans, best[j+1]+al*(q*(t-j))[t > j].sum())
    return [rule(1, 1)/ans, rule(1, .618)/ans, rule(x0, h0)/ans]

def main_ok(c, full=True, say=lambda *_: None):
    res = []
    def chk(n, v): res.append(bool(v)); say(("ok   " if v else "FAIL ")+n)
    chk("1 identities hold exactly", identities())
    chk("2 epoch inequalities with the claimed constant", inequalities(c))
    f = family(); chk("3 best value of the family %.5f equals the claimed constant %.5f" % (f, c), abs(f-c) < 2e-3)
    try:
        ok, w, n, gap, br = games(c, full=full)
        chk("4/5 %d games: ALG >= c*OPT - (c+2); smallest ALG - c*S = %.3f" % (n, w), ok)
        if full:
            say("     largest (proof schedule - exact optimum) in small games: %.3f" % gap)
            for k, v in br.items(): say("     %-20s rates %s:%s  ALG/S = %.3f" % (k[0], k[1], k[2], v))
    except Broken as e: chk("4/5 games: "+str(e), False)
    return all(res)
if __name__ == "__main__":
    c = float(sys.argv[sys.argv.index("--claim")+1]) if "--claim" in sys.argv else TRUE_C
    ok = main_ok(c, True, print)
    for wrong in (TRUE_C+.02, TRUE_C-.02):
        v = not main_ok(wrong, False); ok &= v
        print(("ok   " if v else "FAIL ")+"planted error: constant %.4f is rejected" % wrong)
    v = not games(TRUE_C+.15, full=False)[0]; ok &= v
    print(("ok   " if v else "FAIL ")+"planted error: constant %.4f is rejected by the games alone" % (TRUE_C+.15))
    print("6 ordinary demand, K=200, late 1.00/unit/day: mean (max) cost / optimum over 10 years of 360 days")
    print("  orders/day notice holding   rule(1,1)     rule(1,.618)  rule(.80,.45)")
    for rate, notice, al in ((3, 30, .1), (3, 10, .1), (.5, 30, .1), (3, 30, 1.)):
        r = np.array([ordinary(s, rate, notice, al, 1., 200.) for s in range(10)])
        print("  %8.1f %6d %6.2f   " % (rate, notice, al)+"  ".join("%.3f (%.3f)" % t for t in zip(r.mean(0), r.max(0))))
    print("ALL PASSED" if ok else "FAILED"); sys.exit(0 if ok else 1)
