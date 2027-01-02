"""Checks for paper.tex. NumPy only, one thread, under a minute. Exit code 0 if every check passes, 1 otherwise.
    python -B verify.py                 all checks
    python -B verify.py --plant peak    planted error: bound stated as the peak itself, feed heat not subtracted  (must fail)
    python -B verify.py --plant high    planted error: bound raised by 1 percent                                 (must fail)
    python -B verify.py --plant low     planted error: bound lowered by 1 percent                                (must fail)
Streams are pairs (w,h): component flows w and heat content h (0 = boiling liquid, |w| = saturated vapour), latent heat = 1."""
import os, sys
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import numpy as np
PLANT = sys.argv[sys.argv.index("--plant") + 1] if "--plant" in sys.argv else None
bad = 0
def chk(name, ok, info=""):
    global bad; bad += not ok; print("PASS" if ok else "FAIL", name, info, flush=True)

# ---------------------------------------------------------------- the statement
def roots(al, f, h):
    """root of sum al f/(al-t) = h in each gap (al[j+1], al[j])"""
    r = []
    for hi, lo in zip(al[:-1], al[1:]):
        for _ in range(100):
            t = (lo + hi)/2
            if (al*f/(al - t)).sum() > h: hi = t
            else: lo = t
        r.append((lo + hi)/2)
    return np.array(r)
def peaks(al, f, h): return np.array([(al*f/(al - t))[:j+1].sum() for j, t in enumerate(roots(al, f, h))])
def claimed(al, f, h):
    """Theorem 2/3: least heat input for pure products"""
    b = peaks(al, f, h).max() - h
    return b + h if PLANT == "peak" else 1.01*b if PLANT == "high" else 0.99*b if PLANT == "low" else b
def phi(k, w, h): return max(k @ w - h, 0.)
def thm1(al, prods, feeds, th):
    """Theorem 1: lower bound on heat input, best over the angles th"""
    best = -np.inf
    for t in th:
        k = al/(al - t); best = max(best, sum(phi(k, *p) for p in prods) - sum(phi(k, *q) for q in feeds))
    return best + sum(h for _, h in prods) - sum(h for _, h in feeds)
def grid(al, m=150): return np.concatenate([b + (a - b)*np.linspace(.003, .997, m) for a, b in zip(al[:-1], al[1:])])
rng = np.random.default_rng(5)
def ralpha(n):
    while True:
        al = np.sort(np.exp(rng.uniform(0, 2.3, n)))[::-1]
        if (al[:-1]/al[1:]).min() > 1.1: return al/al[-1]

# ---------------------------------------------------------------- 1. unit inequalities
def flash(al, w, h):
    """split (w,h), 0<h<|w|, into boiling liquid and saturated vapour in equilibrium"""
    lo, hi = 1e-12, 1e12; L = w.sum() - h                      # S: liquid_i = w_i/(1 + h al_i/(L S))
    for _ in range(200):
        S = np.sqrt(lo*hi); l = w/(1 + h*al/(L*S))
        if l.sum() < L: lo = S
        else: hi = S
    return l, w - l
w1 = w2 = w3 = -9.
for _ in range(4000):
    n = rng.integers(2, 7); al = ralpha(n); g = rng.integers(0, n-1); t = al[g+1] + (al[g] - al[g+1])*rng.uniform(.01, .99); k = al/(al - t)
    ins = [(rng.dirichlet(np.ones(n)*.5)*rng.uniform(.1, 3), rng.uniform(-.5, 1.5)) for _ in range(rng.integers(1, 4))]
    ins = [(w, h*w.sum()) for w, h in ins]; W = sum(w for w, _ in ins); H = sum(h for _, h in ins)
    if .01*W.sum() < H < .99*W.sum():
        l, v = flash(al, W, H); w1 = max(w1, phi(k, l, 0) + phi(k, v, v.sum()) - sum(phi(k, *s) for s in ins))
    w, h = ins[0]; Q = rng.uniform(0, 2)
    w2 = max(w2, phi(k, w, h - Q) - phi(k, w, h) - Q, phi(k, w, h + Q) - phi(k, w, h))
    c = rng.integers(0, n); s = np.where(np.arange(n) >= c, rng.random(n), 0); u = np.where(np.arange(n) <= c, rng.random(n), 0)   # s has no component lighter than any in u
    Q = rng.uniform(0, min(s.sum(), u.sum())); hs = rng.uniform(Q, s.sum()); hu = rng.uniform(0, u.sum() - Q)
    w3 = max(w3, phi(k, s, hs - Q) + phi(k, u, hu + Q) - phi(k, s, hs) - phi(k, u, hu))
chk("stage: potential never rises (subcooled and superheated inlets included)", w1 < 1e-9, f"largest rise {w1:.1e}")
chk("heater and cooler inequalities", w2 < 1e-9, f"{w2:.1e}")
chk("ordered internal heat exchange: potential never rises", w3 < 1e-9, f"{w3:.1e}")

# ---------------------------------------------------------------- 2. Theorem 1 on simulated finite networks
def steady(al, L, V, RL, RV, F, x0=None, pre=40, tol=1e-11):
    """N equilibrium stages; RL[d,s], RV[d,s]: flow from stage s (liquid / vapour) to stage d, phase changes included. Newton in log S."""
    N, n = F.shape; x = np.tile(F.sum(0)/F.sum(), (N, 1)) if x0 is None else x0; S = x @ al; e = np.inf
    def comp(S, jac):
        X = np.zeros((N, n)); J = np.zeros((N, N))
        for i in range(n):
            K = al[i]/S; A = np.diag(L + V*K) - RL - RV*K
            if jac:
                Z = np.linalg.solve(A, np.column_stack([F[:, i], np.diag(V) - RV])); X[:, i] = Z[:, 0]; J += Z[:, 1:]*(K*X[:, i])
            else: X[:, i] = np.linalg.solve(A, F[:, i])
        return X, J
    for _ in range(pre): X, _j = comp(S, 0); S = (X/X.sum(1)[:, None]) @ al
    X, J = comp(S, 1); e = abs(X.sum(1) - 1).max()
    for _ in range(60):
        if e < tol: break
        d = np.linalg.solve(J, 1 - X.sum(1)); s = min(1, .7/abs(d).max())
        while s > 1e-5:
            S2 = np.clip(S*np.exp(s*d), al[-1], al[0]); X2, J2 = comp(S2, 1); e2 = abs(X2.sum(1) - 1).max()
            if e2 < e: break
            s /= 2
        if s <= 1e-5: return None
        S, X, J, e = S2, X2, J2, e2
    return X if e < 1e-9 else None
cnt = 0; worst = np.inf; wbal = 0
for _ in range(400):
    n = rng.integers(2, 6); al = ralpha(n); N = int(rng.integers(3, 13))
    PL = np.zeros((N, N)); PLb = PL.copy(); PV = PL.copy(); PVc = PL.copy(); dl = np.zeros(N); dv = np.zeros(N)
    for m in range(N):                                         # random split of each outlet; chain bias so that real countercurrent sections occur
        q = rng.dirichlet([6, 1, 1, .6]); dl[m] = q[3]; PL[min(m+1, N-1), m] += q[0]; PL[rng.integers(N), m] += q[1]; PLb[rng.integers(N), m] += q[2]
        q = rng.dirichlet([6, 1, 1, .6]); dv[m] = q[3]; PV[max(m-1, 0), m] += q[0]; PV[rng.integers(N), m] += q[1]; PVc[rng.integers(N), m] += q[2]
    F = np.zeros((N, n)); H = np.zeros(N); feeds = []
    for _ in range(rng.integers(1, 4)):
        m = rng.integers(N); f = rng.dirichlet(np.ones(n))*rng.uniform(.3, 1); h = f.sum()*rng.uniform(-.3, 1.3); F[m] += f; H[m] += h; feeds.append((f, h))
    T = np.linalg.solve(np.eye(2*N) - np.block([[PL, PVc], [PLb, PV]]), np.concatenate([F.sum(1) - H, H])); L, V = T[:N], T[N:]
    if min(L.min(), V.min()) < .02: continue
    X = steady(al, L, V, (PL + PLb)*L, (PV + PVc)*V, F)
    if X is None: continue
    Y = X*al/(X @ al)[:, None]
    prods = [(dl[m]*L[m]*X[m], 0.) for m in range(N)] + [(dv[m]*V[m]*Y[m], dv[m]*V[m]) for m in range(N)]
    B = (PLb*L).sum(); C = (PVc*V).sum(); wbal = max(wbal, abs(B - C - sum(h for _, h in prods) + sum(h for _, h in feeds)), abs(sum(w for w, _ in prods) - F.sum(0)).max())
    worst = min(worst, B - thm1(al, prods, feeds, grid(al, 60))); cnt += 1
chk("Theorem 1 on random finite networks with recycles", cnt > 150 and worst > -1e-8 and wbal < 1e-7, f"{cnt} networks, smallest margin {worst:.3g}, balance error {wbal:.0e}")

# ---------------------------------------------------------------- 3. the attaining network of Section 5, for given eps
def X_of(al, r):                                               # composition with roots r, scaled to sum al*X = 1
    P = np.array([np.prod(a - r) for a in al]); Q = np.array([np.prod(np.delete(a - al, i)) for i, a in enumerate(al)]); return P/(al*Q)
def network(al, f, h, eps):
    """returns heat input, products, and the largest relative error found in any balance; asserts every flow is positive"""
    n = len(al); th = roots(al, f, h); s = al[:-1] - eps; t = al[1:] + eps
    node = lambda a, b: np.array([s[k] if k < a else t[k] if k >= b else th[k] for k in range(n-1)])   # node [a,b], components 0..n-1
    V0 = {(a, b): 0. for a in range(n) for b in range(a, n)}; L0 = dict(V0); net = {(a, b): np.zeros(n) for a in range(n) for b in range(a, n)}
    err = 0; pos = np.inf
    V0[0, n-1] = h; L0[0, n-1] = f.sum() - h; net[0, n-1] = f.copy(); R = X_of(al, th); err = max(err, abs(L0[0, n-1]*R/R.sum() + h*al*R - f).max())
    def section(P, tau, Q, rho, V):                            # bottom pinch P (root rho), top pinch Q (root tau), vapour V; stage equations checked on the profile
        nonlocal err, pos
        L = V*tau*P.sum(); w = V*al*P - L*P/P.sum(); err = max(err, abs(L - V*rho*Q.sum())/V, abs(w - V*al*Q + L*Q/Q.sum()).max()/V); pos = min(pos, V, L)
        for c in np.exp(np.linspace(-8, 8, 7)):
            x = P + c*Q; y = al*x/(al @ x); up = (V*y - w)/L; z = P + c*rho/tau*Q; err = max(err, abs(up - z/z.sum()).max())
        return L, w
    for size in range(n-1, 0, -1):
        for a in range(n - size):
            b = a + size; X = X_of(al, node(a, b)); pos = min(pos, X.min()); A = L0[a, b]/X.sum(); sa, tb = s[a], t[b-1]
            VT = (A + sa*V0[a, b])/(sa - tb); VB = (A + tb*V0[a, b])/(sa - tb)
            LT, w = section(X, tb, X_of(al, node(a, b-1)), th[b-1], VT); V0[a, b-1] += VT; L0[a, b-1] -= LT; net[a, b-1] += w
            LB, u = section(X_of(al, node(a+1, b)), th[a], X, sa, VB); V0[a+1, b] -= VB; L0[a+1, b] += LB; net[a+1, b] -= u
            err = max(err, abs(net[a, b] - w + u).max(), abs(VT - VB - V0[a, b]), abs(LB - LT - L0[a, b]))
    Xp = [X_of(al, node(i, i)) for i in range(n)]; W = np.cumsum([V0[i, i] for i in range(n)]); M = W[:-1].max()
    for j in range(n-1):                                       # levelling sections between pool j+1 (bottom) and pool j (top)
        E = M - W[j]
        if E > 1e-13: L, w = section(Xp[j+1], t[j], Xp[j], s[j], E); V0[j, j] += E; L0[j, j] -= L; V0[j+1, j+1] -= E; L0[j+1, j+1] += L; net[j, j] += w; net[j+1, j+1] -= w
    for i in range(n): err = max(err, abs(V0[i, i]*al*Xp[i] + L0[i, i]*Xp[i]/Xp[i].sum() - net[i, i]).max(), abs(V0[i, i]) if 0 < i < n-1 else 0)
    B = M - h; x1, xn = Xp[0]/Xp[0].sum(), Xp[-1]/Xp[-1].sum(); y1, yn = al*Xp[0], al*Xp[-1]; Rf = -L0[0, 0]; kap = 2*max((1/al[1:]).sum(), (1/al[:-1]).sum())
    c1 = Rf*(x1 - (1 - kap*eps)*y1); cn = B*(yn - (1 - kap*eps)*xn)
    prod = [(M - (1 - kap*eps)*Rf)*y1] + [L0[i, i]*Xp[i]/Xp[i].sum() for i in range(1, n-1)] + [(L0[n-1, n-1] - (1 - kap*eps)*B)*xn]
    d = np.linalg.solve(np.array([p/p.sum() for p in prod]).T, np.column_stack([c1, cn])); pos = min(pos, Rf, c1.min(), cn.min(), d.min())
    prod = [p*(1 - d[i].sum()/p.sum()) for i, p in enumerate(prod)]; pos = min(pos, min(p.min() for p in prod)); err = max(err, abs(sum(prod) - f).max())
    return B, prod, err, pos
we = wg = 0; wp = np.inf; wl = np.inf; wi = 0; cnt = 0; wt = 0
for c in range(120):
    n = int(rng.integers(2, 7)); al = ralpha(n); f = rng.dirichlet(2*np.ones(n)) + .02; h = f.sum()*[1., 0., rng.uniform(), rng.uniform(-.6, 0), rng.uniform(1, 1.6)][c % 5]
    b = claimed(al, f, h); gap = (al[:-1] - al[1:]).min(); g = []
    for eps in (1e-5*gap, 1e-7*gap):
        r = roots(al, f, h)                                    # eps must be small against the distance of the roots from the volatilities
        eps = eps*min((al[:-1] - r).min(), (r - al[1:]).min())/gap
        B, prod, err, pos = network(al, f, h, eps); we = max(we, err); wp = min(wp, pos); g.append(B/b - 1)
        wl = min(wl, B - thm1(al, [(p, 0.) for p in prod], [(f, h)], r)); wi = max(wi, max(1 - p[i]/p.sum() for i, p in enumerate(prod)))
    wg = max(wg, abs(g[1])); cnt += 1
    pure = [(f[i]*np.eye(n)[i], 0.) for i in range(n)]; wt = max(wt, abs(thm1(al, pure, [(f, h)], np.concatenate([grid(al, 40), r]))/b - 1))
chk("Section 5 network: stage equations, balances, positive flows and make-up", we < 1e-7 and wp > 0, f"{cnt} feeds from superheated to subcooled, 2-6 components, error {we:.0e}, smallest flow {wp:.0e}")
chk("Section 5 network: its heat input obeys Theorem 1 for its own products", wl > -1e-8, f"margin {wl:.1e}, largest impurity {wi:.0e}")
chk("Theorem 3: its heat input tends to the stated minimum", wg < 2e-3, f"largest relative gap {wg:.1e}")
chk("Theorem 2: best Theorem 1 value for pure products equals the stated minimum", wt < 1e-9, f"{wt:.1e}")

# a feed in two streams that are not in equilibrium, yet lose nothing at the controlling split (text after Theorem 2)
al = np.array([4., 2., 1.]); k = al/(al - 3); liq = .1*np.array([1, 0, 8])/9; vap = np.array([.5, .5, 0]); b = peaks(al, liq + vap, 1.) - 1
chk("separate feed streams out of equilibrium, no loss at the controlling split", max(abs(k @ liq), abs(k @ vap - 1), abs(b[0] - 47/45)) < 1e-12 and b[0] > b[1], f"{b[0]:.5f} and {b[1]:.5f}")

# ---------------------------------------------------------------- 4. finite ternary network simulated from scratch
def petlyuk(al, f, h, N, over):
    """six sections of N stages (columns ABC, AB, BC), one condenser, one reboiler, product B drawn as liquid between the columns"""
    eps = 1e-9; th = roots(al, f, h); s = al[:-1]; t = al[1:]; M = claimed_true(al, f, h); F0 = f.sum()
    X = X_of(al, th); A = (F0 - h)/X.sum(); VT = (A + s[0]*h)/(s[0] - t[1]); VB = VT - h; LT = VT*t[1]*X.sum(); LB = LT + F0 - h
    B = over*M; Vt = B + h; D, W = f[0], f[2]                  # reboiler vapour, condenser vapour, distillate, bottoms
    nst = 6*N + 2; RL = np.zeros((nst, nst)); RV = np.zeros((nst, nst)); L = np.zeros(nst); V = np.zeros(nst)
    a = lambda i: i                                            # prefractionator 0..2N (top to bottom), feed stage N; main column 2N+1..6N+1
    m = lambda i: 2*N + 1 + i; nm = 4*N + 1; up, mid, lo = N, 2*N, 3*N
    def liq(i, j, q): RL[j, i] += q; L[i] += q
    def vap(i, j, q): RV[j, i] += q; V[i] += q
    for i in range(2*N): liq(a(i), a(i+1), LT if i < N else LB); vap(a(i+1), a(i), VT if i+1 <= N else VB)
    vap(a(0), m(up-1), VT); liq(m(up-1), a(0), LT); liq(a(2*N), m(lo), LB); vap(m(lo), a(2*N), VB)
    Lm = Vt - D; Vm = Vt; vap(m(0), m(0), Vt - D); V[m(0)] += D
    for i in range(nm-1):
        if i == up-1: Lm -= LT; Vm -= VT
        if i == mid: Lm -= f[1]; L[m(i)] += f[1]
        if i == lo-1: Lnext = Lm; Vm = B - VB
        if i == lo: Lm += LB; Vm = B
        liq(m(i), m(i+1), Lm); vap(m(i+1), m(i), Vm)
    liq(m(nm-1), m(nm-1), B); L[m(nm-1)] += W
    FF = np.zeros((nst, 3)); FF[a(N)] = f; Vin = RV.sum(1); Lin = RL.sum(1)
    return L, V, RL, RV, FF, B, (m(0), m(mid), m(nm-1))
def claimed_true(al, f, h): return peaks(al, f, h).max() - h
al = np.array([4., 2., 1.]); f = np.ones(3)/3; h = 0.
def stretch(X, N, N2):                                         # profile for N2 stages a section from one for N, as a starting guess
    out = []
    for Z, c in ((X[:2*N+1], 2), (X[2*N+1:], 4)):
        out.append(np.column_stack([np.exp(np.interp(np.linspace(0, 1, c*N2+1), np.linspace(0, 1, c*N+1), np.log(Z[:, i]))) for i in range(3)]))
    X = np.vstack(out); return X/X.sum(1)[:, None]
X = None; No = 8
for N, over, show in ((8, 1.1, 1), (12, 1.1, 0), (16, 1.1, 0), (20, 1.1, 0), (20, 1.05, 1), (25, 1.05, 0), (30, 1.05, 0), (35, 1.05, 0), (40, 1.05, 0), (40, 1.03, 0), (40, 1.02, 1)):
    L, V, RL, RV, FF, B, (i1, i2, i3) = petlyuk(al, f, h, N, over)
    X = steady(al, L, V, RL, RV, FF, None if X is None else stretch(X, No, N), pre=300 if X is None else 3); No = N
    if X is None: chk(f"finite ternary network, {N} stages a section", False, "no steady state found"); break
    if not show: continue
    Y = X*al/(X @ al)[:, None]; prods = [(f[0]*Y[i1], 0.), (f[1]*X[i2], 0.), (f[2]*X[i3], 0.)]; lb = thm1(al, prods, [(f, h)], np.concatenate([grid(al), roots(al, f, h)]))
    pur = min(Y[i1][0], X[i2][1], X[i3][2]); chk(f"finite ternary network, {N} stages a section", B >= lb and abs(X.sum(1) - 1).max() < 1e-9 and (N < 40 or pur > .999 and B < 1.021*claimed(al, f, h) and B > 1.019*claimed(al, f, h)),
        f"heat input {B:.4f}, bound for its own products {lb:.4f}, bound for pure products {claimed(al, f, h):.4f}, lowest purity {pur:.4%}")

# ---------------------------------------------------------------- 5. published numbers
b = claimed(np.array([14.02, 8.16, 4.15, 2, 1]), np.array([10, 20, 15, 40, 15.]), 0.)
chk("five alcohols (Mathew et al. 2021): published 144 kmol/h", abs(b - 144) < .6, f"bound {b:.1f}")
b = claimed(np.array([45.3, 14.4, 4.7, 2, 1]), 100*np.array([.144, .093, .101, .039, .623]), 100*(.377 + .0623))
chk("crude oil (Tumbalam Gooty et al. 2019): published 69.96 kmol/h", abs(b - 69.96) < .02, f"bound {b:.2f}")
b = claimed(np.array([6.41, 5, 2.54, 2.1, 1]), np.array([10, 20, 10, 30, 30.]), 0.)
chk("five paraffins (Mathew et al. 2021): published 232 kmol/h", abs(b - 232) < 1.6, f"bound {b:.1f}")
b = claimed(np.array([6.24, 2.55, 1.17, 1]), np.array([55, 15, 15, 15.]), 0.)
chk("four aromatics (Mathew et al. 2021): published 248 kmol/h", abs(b - 248) < 3.8, f"bound {b:.1f}; 1.17 read as 1.165 or 1.175: " + ", ".join(f"{claimed(np.array([6.24, 2.55, c, 1]), np.array([55, 15, 15, 15.]), 0.):.1f}" for c in (1.165, 1.175)))

# ---------------------------------------------------------------- 6. size of the effect: best sequence of simple sharp-split columns, boiling-liquid feeds
def best_sequence(al, f):
    n = len(f); C = {(a, a): 0. for a in range(n)}
    for s in range(1, n):
        for a in range(n - s):
            p = peaks(al[a:a+s+1], f[a:a+s+1], 0.); C[a, a+s] = min(p[j] + C[a, a+j] + C[a+j+1, a+s] for j in range(s))
    return C[0, n-1]
LIT = [([55, 15, 15, 15], [6.24, 2.55, 1.17, 1]), ([10, 20, 15, 40, 15], [14.02, 8.16, 4.15, 2, 1]), ([10, 20, 10, 30, 30], [6.41, 5, 2.54, 2.1, 1]),      # Mathew et al. 2021
       ([17.8, 40.4, 27.7, 14.1], [3.413, 2.146, 1.398, 1]), ([30, 40, 25, 5], [29.07, 12.81, 2.35, 1]), ([5, 25, 40, 30], [24.19, 4.599, 2.19, 1]),       # Tumbalam Gooty et al. 2019, Table 5
       ([3, 55, 12, 30], [27.88, 12.28, 4.76, 1]), ([20]*5, [39.0625, 15.625, 6.25, 2.5, 1]), ([10, 10, 40, 30, 10], [8.9, 5.7, 3.2, 1.55, 1]),
       ([10, 20, 30, 20, 20], [8.9, 5.7, 3.2, 1.55, 1]), ([10, 10, 40, 30, 10], [4.1, 3.6, 2.1, 1.42, 1]), ([20, 30, 20, 20, 10], [4.1, 3.6, 2.1, 1.42, 1]),
       ([15, 15, 40, 20, 10], [10.5, 4.04, 1.76, 1.31, 1]), ([4, 6, 50, 35, 5], [10.5, 4.04, 1.76, 1.31, 1]), ([5, 15, 25, 20, 35], [7.98, 3.99, 3, 1.25, 1]),
       ([25, 15, 25, 20, 20], [13.72, 3.92, 3.267, 1.21, 1]), ([20, 20, 20, 15, 15, 15], [53.39, 30.51, 14.44, 4.24, 2.16, 1])]
R = sorted(best_sequence(np.array(a, float), np.array(f, float))/claimed_true(np.array(a, float), np.array(f, float), 0.) for f, a in LIT)
chk("17 literature feeds: best simple sharp sequence is never below the minimum", R[0] >= 1, f"ratio lowest {R[0]:.2f}, median {np.median(R):.2f}, highest {R[-1]:.2f}")
al = np.array([6.24, 2.55, 1.17, 1]); f = np.array([55, 15, 15, 15.]); lam = np.array([30.72, 33.18, 35.67, 36.24])
k = al/(al - roots(al, f, 0.)[2]); print(f"     aromatics, 100 kmol/h: minimum {claimed_true(al, f, 0.):.1f} kmol/h, best simple sequence {best_sequence(al, f):.1f} kmol/h; with own latent heats {claimed_true(al, lam*f, 0.)/3600:.2f} and {best_sequence(al, lam*f)/3600:.2f} MW; k of p- and o-xylene {k[2]:.1f}, {k[3]:.1f}")
print("ALL CHECKS PASS" if not bad else f"{bad} CHECK(S) FAILED"); sys.exit(bad > 0)
