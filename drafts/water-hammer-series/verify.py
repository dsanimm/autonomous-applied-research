"""Checks the statements of paper.tex numerically. NumPy only, one thread, about a minute.
  python -B verify.py               exit 0 if every check passes
  python -B verify.py --plant NAME  same checks with one statement altered (NAME in energy, sup, slope, coef); must exit 1
A numerical check is not a proof; the proofs are in paper.tex."""
import os, sys, math, cmath
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np

plant = sys.argv[sys.argv.index("--plant") + 1] if "--plant" in sys.argv else None
assert plant in (None, "energy", "sup", "slope", "coef")
# ---- the statements under test -------------------------------------------------------------------
ENERGY = 2.0 * (0.8 if plant == "energy" else 1)        # Theorem 1: B^2 = ENERGY * m * Z_i * sum Z_j T_j Q_j^2
SUP = 0.9 if plant == "sup" else 1.0                    # Theorem 4: supremum is SUP * J * S(Tc)
SLOPE = 2 / math.pi * (0.9 if plant == "slope" else 1)  # Theorem 3: S = SLOPE*ln(1/Tc) + C + o(1)
COEF = +1 if plant == "coef" else -1                    # Lemma 5: sign of the Taylor coefficients of G and G^2
bad = []
def check(name, ok, info=""):
    print("PASS" if ok else "FAIL", name, info, flush=True)
    if not ok: bad.append(name)
rng = np.random.default_rng(7)

# ---- Theorem 1: random networks with loops, dead ends, reservoirs -------------------------------------
def network_run(edges, Z, n, Q, kind, steps):
    """edges (u,v), cells n of unit travel time, steady flow Q along u->v; h=0 at reservoirs, no outflow elsewhere after t=0.
    f moves u->v, g moves v->u. Returns step-solution head on both ends and at one interior cell wall, per unit time."""
    f = [np.full(k, z * q / 2) for k, z, q in zip(n, Z, Q)]; g = [-a for a in f]
    ends = np.zeros((steps, len(edges), 2)); mid = np.zeros((steps, len(edges)))
    inc = {k: [] for k in range(len(kind))}
    for e, (u, v) in enumerate(edges): inc[u].append((e, 0)); inc[v].append((e, 1))
    for s in range(steps):
        H = np.zeros(len(kind))
        for k, L in inc.items():
            if kind[k] == "R": continue
            H[k] = 2 * sum((g[e][0] if side == 0 else f[e][-1]) / Z[e] for e, side in L) / sum(1 / Z[e] for e, side in L)
        for e, (u, v) in enumerate(edges):
            c = n[e] // 2
            mid[s, e] = f[e][c - 1] + g[e][c] if n[e] > 1 else 0
            a0, b0 = H[u] - g[e][0], H[v] - f[e][-1]; ends[s, e] = H[u], H[v]
            f[e] = np.concatenate([[a0], f[e][:-1]]); g[e] = np.concatenate([g[e][1:], [b0]])
    return ends, mid
worst = 0.; cases = 0
for trial in range(150):
    N = int(rng.integers(3, 7)); edges = [(int(rng.integers(0, k)), k) for k in range(1, N)]
    for _ in range(int(rng.integers(0, 3))):
        u, v = rng.choice(N, 2, replace=False); edges.append((int(u), int(v)))
    kind = ["J"] * N; kind[0] = "R"
    if rng.random() < .3: kind[1] = "R"
    E = len(edges); Z = np.exp(rng.normal(0, 1, E)); n = rng.integers(2, 9, E); Q = rng.normal(0, 1, E)   # outlets at the nodes take the imbalance
    if trial % 3 == 0: Q = np.where(rng.random(E) < .4, 0, Q)
    if not Q.any(): continue
    ends, mid = network_run(edges, Z, n, Q, kind, 400); W = float((Z * n * Q * Q).sum())
    deg = np.bincount(np.array(edges).ravel(), minlength=N)
    def test(h, d, z):
        """closing laws lasting d: linear, and the density proportional to |h| that the proof makes extreme"""
        global worst, cases
        h = np.abs(np.concatenate([np.zeros(d), h])); c = np.convolve(h, np.ones(d)) / d
        worst = max(worst, c.max() / math.sqrt(ENERGY * W * z / d)); cases += 1
        k = int(np.convolve(h * h, np.ones(d), "valid").argmax()); w = h[k:k + d]
        if w.sum() > 0: p = w / w.sum(); worst = max(worst, float(p @ w) / math.sqrt(ENERGY * p.max() * W * z))
    for e, (u, v) in enumerate(edges):
        for side, k in ((0, u), (1, v)):
            if kind[k] == "R": continue
            for d in {1, int(n[e]), 2 * int(n[e])} if deg[k] == 1 else {1, int(n[e])}: test(ends[:, e, side], d, Z[e])
        for d in {1, int(n[e])}: test(mid[:, e], d, Z[e])
check("Theorem 1: bound holds on random networks", worst <= 1 + 1e-9, f"{cases} point/window cases, largest head/bound {worst:.4f}")

# ---- two pipes, exact lattice solution ------------------------------------------------------------
def step_head(z, p, q, N):
    """valve head / J on cells of length 2*delta; T1 = p*delta, T2 = q*delta; instant closure"""
    r = (z - 1) / (z + 1); o = p + q; g = np.zeros(N + o)
    for k, v in ((0, 1.), (q, -r), (p, r), (o, -1.)):
        if k < N: g[o + k] += v
    i = 0
    while i < N:
        e = min(N, i + min(p, q)); g[o + i:o + e] += r * (g[o + i - q:o + e - q] + g[o + i - p:o + e - p]) - g[i:e]; i = e
    return np.cumsum(g[o:])
def ramp(h, m):
    c = np.concatenate([[0.], np.cumsum(h)]); return (c[m:] - c[:-m]) / m       # closure over m cells, t >= Tc, cell ends
ok = True; near = 0
for z in (.25, .3, 1 / 3, 1., 2., 4.):
    for p, q in ((1, 1), (1, 2), (2, 1), (7, 5), (5, 7), (13, 8)):
        m = abs(step_head(z, p, q, 60000)).max(); B = math.sqrt(ENERGY / 2 * (p + z * q)); ok &= m <= B + 1e-6; near = max(near, m / B)
check("Corollary 2: commensurate pipes stay below J sqrt(p+zq) after instant closure", ok, f"largest ratio {near:.5f}")
sh = [(z, abs(ramp(step_head(z, 1, 1, 60000), 1)).max(), math.sqrt(ENERGY / 2 * (1 + z))) for z in (.25, .3, 2., 4., 5.)]
check("Theorem 1 sharp: equal times, Tc = 2T", all(abs(a - b) < 1e-3 for _, a, b in sh), str([(z, round(a, 4), round(b, 4)) for z, a, b in sh]))
m = abs(step_head(1 / 3, 1, 1, 6000)).max(); check("exception z = 1/3 stays at J", abs(m - 1) < 1e-9, f"{m:.6f}, bound 1.1547")

# ---- Theorem 3: mode series and logarithm, any number of pipes in series --------------------------------
def theta(w, Z, T):
    """phase of U = y1 R1 on the axis, U(iw) = exp(-i theta), theta(0) = pi, continuous and increasing in w; and its derivative"""
    th = np.pi + 2 * w * T[-1]; d = np.full_like(w, 2 * T[-1])
    for k in range(len(Z) - 2, -1, -1):
        r = (Z[k + 1] - Z[k]) / (Z[k + 1] + Z[k])
        # R = (r+u)/(1+ru), u = exp(-i th): phase th - 2 atan2(r sin th, 1 + r cos th) after sign bookkeeping
        d = d * (1 - r * r) / (1 + r * r + 2 * r * np.cos(th)) + 2 * T[k]
        th = th - 2 * np.arctan2(r * np.sin(th), 1 + r * np.cos(th)) + 2 * w * T[k]
    return th, d
def modes(Z, T, n):
    goal = 2 * np.pi * np.arange(1, n + 1); K = sum(T); lo = np.zeros(n); hi = (goal + 2 * np.pi * len(Z)) / (2 * K)
    for _ in range(58):
        w = (lo + hi) / 2; b = theta(w, Z, T)[0] < goal; lo = np.where(b, w, lo); hi = np.where(b, hi, w)
    return w, 4 / theta(w, Z, T)[1]
def S(w, rho, Tc): return float((rho / w * abs(np.sinc(w * Tc / 2 / np.pi))).sum())
def series_lattice(Z, n, steps):
    """independent wave code for pipes in series; valve head / J per unit time, pipe k has n[k] cells"""
    zc = np.repeat(np.asarray(Z, float), n); f = np.full(len(zc), 0.) ; g = f.copy(); out = np.empty(steps)   # deviation after the flow step
    a, b = zc[:-1], zc[1:]
    for s in range(steps):
        nf = np.empty_like(f); ng = np.empty_like(g); nf[0] = g[0] + Z[0]; out[s] = nf[0] + g[0]; ng[-1] = -f[-1]
        hj = 2 * (f[:-1] / a + g[1:] / b) / (1 / a + 1 / b); nf[1:] = hj - g[1:]; ng[:-1] = hj - f[:-1]; f, g = nf, ng
    return out / Z[0]
for Z, n in (((1., .25), (29, 21)), ((1., 3., .4), (19, 12, 9)), ((1., .5, 2., .7), (11, 7, 13, 5))):
    w, rho = modes(Z, n, 200000); h = series_lattice(Z, n, 3000); m = 12; R = ramp(h, m)
    k = rng.integers(0, len(R), 40); t = k + m
    s = np.array([(rho / w * np.sinc(w * m / 2 / np.pi) * np.sin(w * (x - m / 2))).sum() for x in t])
    check(f"Theorem 3: mode series equals wave code, {len(Z)} pipes", abs(s - R[k]).max() < 2e-5, f"largest difference {abs(s-R[k]).max():.1e}")
table = {}
for Z, T in (((1., .25), (2 ** .5, 1.)), ((1., 4.), (2 ** .5, 1.)), ((1., .4, 2.), (1., 2 ** .5, 3 ** .5))):
    P = 2 * sum(T); w, rho = modes(Z, T, 400000); D = np.cumsum(rho) - 2 / math.pi * w
    v = [S(w, rho, x * P) for x in (.1, .01, .001)]; c = [a - SLOPE * math.log(1 / x) for a, x in zip(v, (.1, .01, .001))]; table[Z] = v
    check(f"Theorem 3: S = (2/pi) ln(1/Tc) + C, Z={Z}", abs(c[2] - c[1]) < .01 and np.ptp(D[::1000]) < 2, f"S {np.round(v,3)} C {np.round(c,3)} spread of D {np.ptp(D):.2f}")

# ---- Theorem 4: long runs approach S and never pass it; ratio 1393/985 = sqrt(2) to 4e-7 --------------------
p, q = 1393, 985; L = p + q
for z in (.25, 4.):
    R = ramp(step_head(z, p, q, 4000 * L), round(.1 * L)); s = SUP * S(*modes((1., z), (p, q), 400000), round(.1 * L) * 2.)
    check(f"Theorem 4: linear closure over 0.1 period, z={z}", .9 * s < max(R.max(), -R.min()) <= s, f"4000 periods: rise {R.max():.3f}, drop {-R.min():.3f}, supremum {s:.3f}")

# ---- Lemma 5: signs of Taylor coefficients, and span of the polynomials ----------------------------------
def G_series(rho, N):
    """Taylor coefficients in W = w^2 of G = arcosh(cos w / rho) and of G^2"""
    c = np.array([(-1) ** k / math.factorial(2 * k) for k in range(N + 1)]) / rho; c2 = np.convolve(c, c)[:N + 1]; c2[0] -= 1
    s = np.zeros(N + 1); s[0] = math.sqrt(c2[0])
    for n in range(1, N + 1): s[n] = (c2[n] - s[1:n] @ s[n - 1:0:-1]) / (2 * s[0])
    dc = np.append(c[1:] * np.arange(1, N + 1), 0); u = np.zeros(N + 1)
    for n in range(N + 1): u[n] = (dc[n] - sum(s[j] * u[n - j] for j in range(1, n + 1))) / s[0]
    G = np.append(math.acosh(1 / rho), u[:-1] / np.arange(1, N + 1)); return G, np.convolve(G, G)[:N + 1]
ok = all((COEF * G_series(r, 7)[k][1:] > 0).all() for r in (.02, .1, .3, .5, .7, .9) for k in (0, 1))
check("Lemma 5: coefficients of G and G^2 beyond the constant are negative", ok)

# ---- Lemma 6: follow the first roots from equal travel times along mu = i tau to large tau -------------------
def follow(r, J, tend=150.):
    b = math.acos(r); start = sorted([b + 2 * math.pi * k for k in range(J)] + [2 * math.pi * k - b for k in range(1, J)])[:J]; end = []
    for s in start:
        s = complex(s); t = 0.; h = 1e-3; tau = lambda t: t + 1e-3j * min(t, 1)
        while t < tend:
            x, y = tau(t), tau(t + h); X = s - r * s * cmath.sinh(x * s) / (cmath.sin(s) + r * x * cmath.sinh(x * s)) * (y - x); X0 = X
            for _ in range(8):
                e = (cmath.cos(X) - r * cmath.cosh(y * X)) / (-cmath.sin(X) - r * y * cmath.sinh(y * X)); X -= e
            if abs(e) < 1e-12 * (1 + abs(X)) and abs(X - X0) < 1e-3 * min(1, abs(s)): s = X; t += h; h = min(1.3 * h, .01 * (1 + t))
            else: h /= 2
            if h < 1e-12: return None
        end.append(1j * tau(t) * s)
    return end
ok = True
for z in (.25, math.sqrt(2 / 3), 1.5, 4.):
    r = (z - 1) / (z + 1); T = follow(r, 5); G0 = math.acosh(1 / abs(r)); a = [round(x.real / math.pi) for x in T] if T else []
    ok &= bool(T) and len(set(a)) == 5 and all(abs(x - (k * math.pi + 1j * G0)) < .05 and (k % 2 == 0) == (r > 0) for x, k in zip(T, a))
check("Lemma 6: roots end at a + i arcosh(1/|r|) with distinct a", ok, "z = 0.25, sqrt(2/3), 1.5, 4")
print("failed:", bad) if bad else print("all checks passed")
sys.exit(1 if bad else 0)
