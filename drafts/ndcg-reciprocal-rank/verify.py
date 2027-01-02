"""Checks for paper.tex. Standard library + NumPy/SciPy, one thread, about a minute.
  python -B verify.py                 exits 0 if every check passes
  python -B verify.py --plant log     Theorem 1 altered: "1/r" replaced by "1/log(1+r)"      -> must exit 1
  python -B verify.py --plant top     Theorem 1 altered: "equal top values" dropped (0.9, 0.5) -> must exit 1
Simulations illustrate the theorems; they do not prove them."""
import os, sys
from fractions import Fraction as F
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
import numpy as np
from scipy.integrate import quad
from scipy.stats import binom, norm
plant = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1] == "--plant" else None
if plant not in (None, "log", "top"): sys.exit("unknown plant")
rng = np.random.default_rng(20270102); bad = []
def check(name, ok, info=""):
    print("PASS" if ok else "FAIL", name, info, flush=True)
    if not ok: bad.append(name)
fmt = lambda v: [float(f"{x:.4g}") for x in np.atleast_1d(v)]
inv = lambda n: 1 / np.arange(1, n + 1.)
log = lambda n: 1 / np.log(1 + np.arange(1, n + 1.))
def sim(draw, n, reps, W):
    """reps values of sum_r D(r)(Y0_(r)-Y1_(r)) for each discount (row of W)"""
    W = np.atleast_2d(W); out = np.empty((reps, len(W)))
    for i in range(reps):
        t0, t1, eta = draw(n); y = (rng.random(n) < eta) * 1.
        out[i] = W @ (y[np.argsort(t0)] - y[np.argsort(t1)])
    return out
def limit_neg(m, q0, q1, b, R=3000, X=60., G=30001):
    """P(m+Z0-Z1<0), Z_i=sum r^-b (Bernoulli(q_i)-q_i); inversion, Gaussian tail beyond R"""
    x = np.linspace(1e-6, X, G); v = q0*(1-q0) + q1*(1-q1)
    lp = -.5*x*x*v*(R+.5)**(1-2*b)/(2*b-1) + 1j*x*m
    for r in range(1, R+1):
        w = x*r**-b
        lp += np.log(1-q0+q0*np.exp(1j*w)) - 1j*q0*w + np.log(1-q1+q1*np.exp(-1j*w)) + 1j*q1*w
    return .5 - np.trapezoid(np.imag(np.exp(lp))/x, x)/np.pi

# 1. rank facts (1), (2)
ok = True; e = 0
for n in (2, 5, 40, 300):
    for t in (.003, .01, .1, .5, .95):
        p = binom.pmf(np.arange(n), n-1, t); R = np.arange(1, n+1.)
        e = max(e, abs(p@(1/R) - (1-(1-t)**n)/(n*t)))
        for b in (.55, .75, 1.):
            gap = (n*t)**-b - p@R**-b; ok &= -1e-12 <= gap <= min((n*t)**-b, b*(n*t)**(-b-1)) + 1e-12
check("rank facts (1),(2)", e < 1e-12 and ok, e)

# 2. deterministic inequality inside Lemma 1, on random configurations
worst = 9.
for _ in range(3000):
    K = rng.integers(1, 9); m = rng.integers(1, 60)
    y = rng.integers(0, 2, m); o0, o1 = rng.permutation(m), rng.permutation(m)
    # list 0: K relevant first, K irrelevant items at random later places; list 1: the reverse
    def place(order, late):
        slots = np.sort(rng.choice(m+K, K, replace=False)); full = np.empty(m+K, int); mask = np.zeros(m+K, bool); mask[slots] = True
        full[mask] = -1; full[~mask] = y[order]; return np.where(full < 0, late, full)
    l0 = np.r_[np.ones(K), place(o0, 0)]; l1 = np.r_[np.zeros(K), place(o1, 1)]
    D = inv(m+2*K) @ (l0-l1); w = 1/(K+np.arange(1, m+1.)); H = inv(K).sum()
    worst = min(worst, D - (H - 2*np.log(2) + w@(y[o0]-y[o1])))
check("Lemma 1 inequality", worst >= -1e-12, worst)

# 3. THEOREM 1, tied pair: equal tops 0.7, disjoint top items, discount 1/r
h0 = lambda t: .5 + .2*(1-2*t); h1 = lambda t: .5 + (10*(1-t)**9-1)/45
mu = quad(lambda t: (h0(t)-h1(t))/t, 0, 1)[0]
check("mu closed form", abs(mu - .2*(-2 + 10/9*inv(9).sum())) < 1e-9, mu)
L = limit_neg(mu, .7, .7, 1.)
Z = np.zeros(200000)
for r in range(1, 301): Z += ((rng.random(Z.size) < .7)*1. - (rng.random(Z.size) < .7))/r
check("limit probability, two ways", abs(np.mean(mu+Z < 0)-L) < .006, fmt([L, np.mean(mu+Z < 0)]))
def tied(n):
    a, b = rng.random(n), rng.random(n); return a, b, h0(a)+h1(b)-.5
def untied(n):   # tops 0.9 and 0.5
    a, b = rng.random(n), rng.random(n); return a, b, .5+.4*(1-2*a)
main_draw = untied if plant == "top" else tied
main_disc = log if plant == "log" else inv
for n, reps in ((100, 12000), (1000, 6000), (10000, 2000)):
    d = sim(main_draw, n, reps, main_disc(n))[:, 0]; lo, hi = np.mean(d < 0), np.mean(d > 0)
    check(f"THEOREM 1 n={n}: both rankers win often", min(lo, hi) > .3 and abs(lo-L) < .02+3*(L*(1-L)/reps)**.5, fmt([lo, hi]))
logerr = [np.mean(sim(tied, n, k, log(n)) < 0) for n, k in ((100, 6000), (1000, 3000), (10000, 1000))]
check("same pair, logarithmic discount recovers", logerr[2] < .01 < logerr[1] < logerr[0], fmt(logerr))
def shared(n):   # T1 = T0 with probability 0.8, else independent; both tops are then .86 and the integral gap is .2*mu
    a = rng.random(n); b = np.where(rng.random(n) < .8, a, rng.random(n)); return a, b, h0(a)+h1(b)-.5
s = [np.mean(sim(shared, n, k, inv(n)) < 0) for n, k in ((100, 6000), (1000, 4000), (10000, 1000))]
check("shared scores (probability 0.8): both still win often", min(s) > .3 and max(s) < .7, fmt(s))

# 4. near-equal tops 0.70 and 0.65, linear profiles; normal approximation with exact mean
def lin(s0, s1):
    def f(n):
        a, b = rng.random(n), rng.random(n); return a, b, .5+s0*(.5-a)+s1*(.5-b)
    return f
v = lambda q: q*(1-q)*np.pi**2/6
def approx(s0, s1, n): m = (s0-s1)*((np.log(n)+.5772)/2-1); return norm.cdf(-m/(v(.5+s0/2)+v(.5+s1/2))**.5)
res = []
for n, k in ((100, 6000), (1000, 4000), (10000, 1500)):
    d = sim(lin(.4, .3), n, k, [inv(n), log(n)])
    m = [.1*(w @ (.5-np.arange(1, n+1)/(n+1))) for w in (inv(n), log(n))]      # exact means
    res.append([np.mean(d[:, 0] < 0), approx(.4, .3, n), np.mean(d[:, 1] < 0), m[0]/d[:, 0].std(), m[1]/d[:, 1].std()])
    print("   tops .70/.65 n=%d: wrong 1/r %.3f (normal approx %.3f), wrong log %.3f; lists for 95%%: 1/r %.1f, log %.1f"
          % (n, *res[-1][:3], (1.645/res[-1][3])**2, (1.645/res[-1][4])**2))
check("near-equal tops: 1/r slow, log fast", res[2][0] > .25 and res[2][2] < .03 and all(abs(x[0]-x[1]) < .05 for x in res))
for s0, s1 in ((.4, .3), (.4, .2), (.5, .1)):
    dlt = (s0-s1)/2; ln = (1.645*(v(.5+s0/2)+v(.5+s1/2))**.5+(s0-s1))/dlt-.5772
    print("   top gap %.2f: list length for 5%% error about %.2g" % (dlt, np.exp(ln)))

# 5. THEOREM 2, discount r^-3/4, balanced pair with tops .55 and .50 (condition 2 of Wang et al. Thm 4)
b = .75; A = lambda t: (1-20*t+27*t*t)/20
I0 = quad(A, 0, 1)[0]; Ib = quad(lambda u: 4*A(u**4), 0, 1)[0]; N = 10**6
for u in (F(1, 4), F(1, 10), F(3, 10), F(33, 100)):    # u = 1-b: P(t) = 1-4(1+1/u)t+3(1+2/u)t^2 has both integrals 0
    P = (F(1), -4*(1+1/u), 3*(1+2/u))
    check(f"balanced polynomial for b = {1-u}, exactly", sum(c/(i+1) for i, c in enumerate(P)) == 0 == sum(c/(i+u) for i, c in enumerate(P)))
zeta = np.sum(np.arange(1, N+1.)**-b) - N**(1-b)/(1-b) - .5*N**-b
g = A(np.linspace(0, 1, 10001))+.5
check("balanced pair: integrals, range", abs(I0) < 1e-12 and abs(Ib) < 1e-9 and .36 < g.min() and g.max() < .91, fmt([zeta, g.min(), g.max()]))
Lb = limit_neg(.05*zeta, .55, .5, b)
def bal(n):
    a, c = rng.random(n), rng.random(n); return a, c, .5+A(a)
for n, k in ((100, 8000), (1000, 4000), (10000, 1500)):
    d = sim(bal, n, k, inv(n)**b)[:, 0]
    check(f"THEOREM 2 r^-3/4 n={n}: no reliable winner", abs(np.mean(d < 0)-Lb) < .02+3*.5/k**.5, fmt([np.mean(d < 0), Lb]))

# 6. THEOREM 3, logarithmic discount cut at k, tied pair, threshold n^(2/3)
for n, k in ((1000, 4000), (10000, 1500)):
    ks = [int(n**.4), int(n**(2/3)), int(n**.85)]
    W = np.array([np.where(np.arange(n) < c, log(n), 0) for c in ks]); p = np.mean(sim(tied, n, k, W) < 0, 0)
    check(f"THEOREM 3 n={n}, k={ks}", p[0] > .4 and p[0] > p[1] > p[2] and p[2] < .03, fmt(p))

# 7. THEOREM 4: same top half, mu != 0 (consistent) and mu = 0 (not)
sn = lambda t, k: np.sin(2*np.pi*k*(t-.5))*(t > .5)
I = lambda f: quad(f, .5, 1, epsabs=1e-13)[0]
M = np.array([[I(lambda t: sn(t, k)) for k in (1, 2, 3)], [I(lambda t: sn(t, k)/t) for k in (1, 2, 3)]])
c = np.linalg.svd(M)[2][-1]; gb = lambda t: sum(c[k-1]*sn(t, k) for k in (1, 2, 3)); mx = np.abs(gb(np.linspace(.5, 1, 2001))).max()
def half(G):
    def f(n):
        a = rng.random(n); return a, np.where(a < .5, a, .5+.5*rng.random(n)), .5+G(a)
    return f
p = [np.mean(sim(half(lambda t: .4*sn(t, 2)), n, k, inv(n)) <= 0) for n, k in ((100, 3000), (1000, 1500), (10000, 800))]
check("THEOREM 4 integral nonzero: errors vanish", p[0] >= p[1] >= p[2] and p[2] < .004, fmt(p))
p = [np.mean(sim(half(lambda t: .4*gb(t)/mx), n, k, inv(n)) < 0) for n, k in ((1000, 1500), (10000, 800))]
check("THEOREM 4 integral zero: no winner", min(p) > .3 and max(p) < .7, fmt(p))
print("failures:", bad); sys.exit(bool(bad))
