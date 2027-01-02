"""Checks for paper.tex. Needs NumPy and SciPy; one thread; about a minute. Exit code 1 if any check fails.
   python -B verify.py            all checks
   python -B verify.py --plant    replaces the published vertical exponent 1.25 by 1: the main statement is then false and the run must fail
"""
import os, sys
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
import numpy as np
from decimal import Decimal as D, getcontext
from scipy.linalg import eigh, lapack
from scipy.integrate import quad
VEXP = 1.0 if "--plant" in sys.argv else 1.25
bad = []
def chk(ok, msg, info=""):
    print("PASS" if ok else "FAIL", msg, info, flush=True)
    if not ok: bad.append(msg)
near = lambda x, t, d: abs(x - t) <= d
diff = lambda v: np.abs(np.subtract.outer(v, v))
low = lambda K: eigh(K, eigvals_only=True, subset_by_index=[0, 0])[0]
posdef = lambda K: lapack.dpotrf(K, lower=1)[1] == 0
def pts(n, side, lo):
    t = np.linspace(0, side, n); return np.tile(t, n) - side / 2, np.repeat(lo + t, n)
def coh(y, z, f, U):
    g = np.sqrt(np.outer(z, z)) / 10
    return np.exp(-np.hypot(45 * f**.92 * diff(y) * g**-.4, 13 * f**.85 * diff(z)**VEXP * g**-.5) / U)
def repl(y, z, f, U):
    l = U * (z / 10)**.4 / 45 / f**.92; G = (13 * f**.85 / U)**.8 * 50 / 3 * (z / 10)**.6; Q = (l[:, None]**2 + l**2) / 2
    return np.sqrt(np.outer(l, l) / Q) * np.exp(-((diff(y) / np.sqrt(Q))**1.6 + diff(G)**2)**.625)
def clip(K):
    w, V = eigh(K); P = (V * np.maximum(w, 0)) @ V.T; d = np.sqrt(np.diag(P)); return P / np.outer(d, d)
def agm(a, b):
    for _ in range(40): a, b = (a + b) / 2, np.sqrt(a * b)
    return a

# 1. Theorem 1: psi=(|y|^(ps)+|z|^(qs))^(1/s) is CND iff s*max(p,q)<=2
def cndmax(s, p, q):          # largest value of c'psi c/c'c over sum c=0, several lattices
    m = -1.
    for h in np.geomspace(.1, 2, 12):
        for a, b in ((5, 40), (40, 5)):
            y = np.tile(np.arange(a) * (1. if a == 5 else h), b); z = np.repeat(np.arange(b) * (h if a == 5 else 1.), a)
            P = (diff(y)**(p * s) + diff(z)**(q * s))**(1 / s); J = np.eye(len(y)) - 1 / len(y)
            m = max(m, eigh(J @ P @ J, eigvals_only=True)[-1])
    return m
for s, p, q in ((2, 1, VEXP), (1.6, 1, 1.35), (2, .6, 1.3), (2, 1.2, 1.4), (1.5, 1.5, 1.1)):
    chk(cndmax(s, p, q) > 1e-6, f"not CND: s={s} p={p} q={q}")
for s, p, q in ((2, 1, 1), (1.6, 1, 1.25), (2, .6, .9), (1, 1.5, 2)):
    chk(cndmax(s, p, q) < 1e-8, f"no violation found: s={s} p={p} q={q}")
F = lambda t: 6 * t - 8 * np.sqrt(t * t + 1) + 2 * np.sqrt(t * t + 4**VEXP)
chk(near(1e3 * F(1e3), 2**2.5 - 4, 1e-3), "tail t F(t) -> 2^2.5-4", 1e3 * F(1e3))

# 2. Theorem 2: explicit failing patches, and one 40-digit certificate with integer weights
for U, f, z0 in ((10, 1e-3, 50), (20, .01, 100), (50, .1, 30), (10, 1., 150)):
    g = z0 / 10; a = 45 * f**.92 * g**-.4 / U; b = 13 * f**.85 * g**-.5 / U; e = 1e-3; n = 40
    y = np.tile(np.arange(n) * 1.1 * e / a, 3); z = z0 + np.repeat((e / b)**.8 * np.arange(3.), n)
    K = coh(y, z, f, U); w, V = eigh(K)
    chk(w[0] < -1e-6, f"failing patch {y.max():.3g} m by {z.max()-z0:.3g} m at U={U} f={f} z={z0}", w[0])
    t = np.random.default_rng(1).normal(size=K.shape); t -= t.T
    chk(all(eigh(K * np.exp(1j * h * t), eigvals_only=True)[0] < 0 for h in (1e-4, 1e-2, 1)), "   still negative with trial phases")
y = np.tile(2. * np.arange(31), 3); z = np.repeat([85., 90., 95.], 31)
w, V = eigh(coh(y, z, .005, 20)); c = np.rint(1000 * V[:, 0]).astype(int).reshape(3, 31)
getcontext().prec = 40; f = D("0.005"); tot = D(0)
for i in range(3):
    for j in range(3):
        g = (D(85 + 5 * i) * D(85 + 5 * j)).sqrt() / 10
        A = 45 * f**D("0.92") * g**D("-0.4"); B = 13 * f**D("0.85") * (D(5 * abs(i - j))**D(str(VEXP)) if i != j else D(0)) * g**D("-0.5")
        x = np.correlate(c[i], c[j], "full")
        for k, v in enumerate(x): tot += int(v) * (-((A * 2 * abs(k - 30))**2 + B * B).sqrt() / 20).exp()
r = float(tot) / float((c**2).sum())
chk(near(r, -.0030, .0001), "3 x 31 points, 2 m by 5 m, 90 m height, 20 m/s, 0.005 Hz: quotient in 40 digits", r)

# 3. Two heights never fail with a constant height factor; Theorem 3 (height factor)
y = np.tile(np.arange(60) * .3, 2); z = np.repeat([0., 1.], 60); J = np.eye(120) - 1 / 120
chk(eigh(J @ np.hypot(diff(y), diff(z)) @ J, eigvals_only=True)[-1] < 1e-9, "two heights: constant height factor is CND")
for a, b in ((1, 2.), (1, 4.4)):
    I = 2 * quad(lambda x: np.sqrt(a * b) / np.pi / np.sqrt((a * a + x * x) * (b * b + x * x)), 0, np.inf)[0]
    chk(near(I, np.sqrt(a * b) / agm(a, b), 1e-8), "AGM integral", I)
bound = lambda z1, z2: 1 / agm((z2 / z1)**.2, (z1 / z2)**.2)
f0 = lambda z1, z2, U: (-np.log(bound(z1, z2)) * U * (z1 * z2)**.25 / 10**.5 / 13 / (z2 - z1)**1.25)**(1 / .85)
chk(near(bound(30, 270), .954, .001) and near(bound(10, 100), .949, .001), "bounds 0.954 (30,270 m), 0.949 (10,100 m)")
m = max(f0(10., 10 * r, 10) for r in np.geomspace(1.1, 40, 4000))
chk(near(m, 7.04e-5, 2e-7), "best upper height for lower height 10 m at 10 m/s", m)
chk(near(f0(1., 10., 10), 4.539e-4, 1e-7), "pair 1 and 10 m at 10 m/s", f0(1., 10., 10))
chk(near(2**(-1 / .85), .4425, 1e-4), "factor on f0 for the any-phase form")
chk(near(f0(30., 123.6, 20) / (m * 2**(1 / .85) * 3**(-.75 / .85)), 1, 1e-3), "scaling law of f0")
ft = f0(10., 41.2, 20); a = 45 * ft**.92 / 20; y = np.linspace(0, 20 / a, 120)
chk(low(coh(np.r_[y, y], np.repeat([10., 41.2], 120), ft, 20)) < -.1, "two heights 10 and 41.2 m fail at f0 on a finite set")
q = lambda a, b: np.sqrt(abs(a - b)**1.25 / (a * b)**.25)
chk(q(2, 320) > q(2, 15) + q(15, 320), "three points on one mast: 2, 15, 320 m")
z = np.array([2., 15., 320.]); chk(low(coh(0 * z, z, 1e-6, 10)) < 0, "   matrix negative at 1e-6 Hz")

# 4. grids used in practice: eigenvalues, clipping, replacement
G = ((32, 250., 6.38, 17.94, 3800), (41, 138., 21., 16.86, 3600), (25, 240., 30., 20., 3600), (25, 240., 30., 10., 3600))
for (n, s, lo, U, T), k, t in zip(G[:3], (1, 16, 8), (-.4034, -.0413, -.0105)):
    y, z = pts(n, s, lo); f = k / T; K = coh(y, z, f, U); C = clip(K); x = low(K)
    chk(near(x, t, 1e-4), f"{n} x {n} over {s:g} m, {k}/{T} Hz: smallest eigenvalue {t}", x)
    chk(np.abs(C - K).max() < .0125, "   clipping changes entries by at most", np.abs(C - K).max())
    w, V = eigh(K); A = V * np.sqrt(np.maximum(w, 0)); nr = np.sqrt((A**2).sum(1)); A /= nr[:, None]   # factor to use instead of Cholesky
    chk(nr.min() > 1 - 1e-12 and np.abs(A @ A.T - C).max() < 1e-12, "   eigenvalue factor: row norms at least 1, reproduces the clipped matrix", nr.min())
    print("      ordinary Cholesky on the clipped matrix succeeds:", posdef(C)); chk(posdef((1 - 1e-8) * C + 1e-8 * np.eye(len(C))), "   it succeeds after mixing in 1e-8 of the identity")
    R = repl(y, z, f, U); chk(low(R) > -1e-12, "   replacement positive; largest change", np.abs(R - K).max())
y = np.linspace(-80, 80, 9); chk(np.abs(repl(y, 0 * y + 70, .01, 12) - coh(y, 0 * y + 70, .01, 12)).max() < 1e-12, "replacement exact at equal heights")
y, z = pts(11, 140., 20.); chk(all(posdef(coh(y, z, f, U)) for f in np.geomspace(1 / 3600, .3, 25) for U in (5, 10, 15, 25, 50)), "11 x 11 over 140 m passes")

# 5. rotor quantities: clipping against the lowest-usable-frequency workaround
def S(f, z, U):
    x = 172 * f * (z / 10)**(2 / 3) * (U / 10)**-.75; return 320 * (U / 10)**2 * (z / 10)**.45 / (1 + x**.468)**(5 / (3 * .468))
for (n, s, lo, U, T), ref in ((G[3], (15, .4329, .3189)), (G[0], (43, 1.0618, .6567))):
    y, z = pts(n, s, lo); d = (y**2 + (z - lo - s / 2)**2 <= (s / 2)**2 * 1.0001) * 1.; d /= d.sum(); zc = (z - lo - s / 2) / (s / 2)
    W = np.array([d, d * zc, d * y / (s / 2)]); k0 = next(k for k in range(1, 300) if posdef(coh(y, z, k / T, U))); K0 = coh(y, z, k0 / T, U)
    Q = []
    for k in range(1, k0 + 1):
        K = coh(y, z, k / T, U); C = clip(K); X = W * np.sqrt(S(k / T, z, U)); Q.append([[x @ M @ x for M in (K, C, K0)] for x in X])
    v = np.array(Q).sum(axis=0) / T; sd = np.sqrt(v)
    chk(k0 == ref[0] and near(sd[0, 0], ref[1], .001) and near(sd[0, 2], ref[2], .001), f"n={n} U={U}: rotor-mean std below {k0}/{T} Hz: formula, clipped, workaround", np.round(sd[0], 3))
    chk(np.abs(v[:, 1] / v[:, 0] - 1).max() < 1e-3, "   clipping changes mean, tilt, yaw variance by less than 0.1 %", np.abs(v[:, 1] / v[:, 0] - 1).max())
    print("      workaround, variance change below that frequency (mean, tilt, yaw) %", np.round(100 * (v[:, 2] / v[:, 0] - 1), 1))
print("FAILED:" if bad else "all checks passed", bad or ""); sys.exit(1 if bad else 0)
