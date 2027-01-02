"""Checks for paper.tex. Exit 0 = all passed, 1 = a check failed. About 20 seconds, one thread; needs Python and NumPy only, and cert.json beside it.
   python -B verify.py            all checks
   python -B verify.py --plant    multiplies one weight of the 7-cycle example by 1.001; the run must then FAIL"""
import os, sys, json, itertools, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
from fractions import Fraction as Fr
PLANT = '--plant' in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); bad = []
def T(name, ok, info=''):
    print('PASS' if ok else 'FAIL', name, '|', info, flush=True)
    if not ok: bad.append(name)

# ---------- exact linear algebra ----------
def solve(M, b):
    n = len(M); A = [list(r) + [x] for r, x in zip(M, b)]
    for p in range(n):
        q = next(i for i in range(p, n) if A[i][p] != 0); A[p], A[q] = A[q], A[p]; A[p] = [x / A[p][p] for x in A[p]]
        for i in range(n):
            if i != p and A[i][p] != 0: f = A[i][p]; A[i] = [x - f*y for x, y in zip(A[i], A[p])]
    return [r[-1] for r in A]
def posdef(G):
    """exact, fraction-free (Bareiss): all leading minors positive"""
    G = [[Fr(x) for x in r] for r in G]; D = math.lcm(*[x.denominator for r in G for x in r]); G = [[int(x*D) for x in r] for r in G]
    prev = 1; n = len(G)
    for p in range(n):
        if G[p][p] <= 0: return False
        for i in range(p+1, n):
            for j in range(p+1, n): G[i][j] = (G[i][j]*G[p][p] - G[i][p]*G[p][j]) // prev
        prev = G[p][p]
    return True
dot = lambda u, v: sum(x*y for x, y in zip(u, v))

# ---------- the cyclic construction: minimise sum_s r_s sum_rotations |p.x|^(n+1) over sum(x)=1 ----------
Q4 = [[25,12,2,-38,-18,-1,50],[26,22,9,1,50,38,28],[50,36,27,24,20,13,2],[-36,-18,0,50,30,14,0],[50,36,27,25,19,14,1],[2,-22,-1,50,31,20,14],[50,34,27,22,17,8,0]]
R4 = [0.033341, 0.129588, 0.408631, 0.284445, 0.249144, 0.028430, 1]                       # as printed in the paper (6 decimals)
Q3 = [[20,3,1,-17,0,0],[0,-20,-11,-4,0,4],[0,20,9,0,-20,-9],[6,0,-20,-10,-5,0],[-20,-11,-7,-7,-4,0],[-3,0,-20,-10,-6,-4]]
def moments(q, n):
    k = len(q); t = [abs(q[j])**(n-1)*(q[j] + n*(q[(j+1) % k] - q[j])) for j in range(k)]
    return [sum(q[(j+i) % k]*t[j] for j in range(k)) for i in range(k)]
def weights(Q, n):
    k = len(Q[0]); F = [moments([Fr(x) for x in q], n) for q in Q]
    r = solve([[F[s][i+1] - F[s][i] for s in range(k)] for i in range(k-1)] + [[Fr(1)]*k], [Fr(0)]*(k-1) + [Fr(1)])
    return [x/max(r) for x in r]
def rows(Q, r):
    P = []; w = []
    for q, ri in zip(Q, r):
        for s in range(len(q)): P.append([Fr(x) for x in q[s:] + q[:s]]); w.append(ri)
    return P, w
def newton(P, w, x, n):
    """one exact full Newton step in the coordinates x_1..x_{k-1}, x_0 = 1 - sum"""
    d = len(x) - 1; A = [[p[i+1] - p[0] for i in range(d)] for p in P]; q = [dot(p, x) for p in P]
    W = [wi*abs(t)**(n-1) for wi, t in zip(w, q)]
    H = [[n*sum(u*a[i]*a[j] for u, a in zip(W, A)) for j in range(d)] for i in range(d)]; g = [sum(u*t*a[i] for u, t, a in zip(W, q, A)) for i in range(d)]
    s = solve(H, g); y = [xi - si for xi, si in zip(x[1:], s)]
    return [1 - sum(y)] + y, H, s, A, q
unit = lambda k, j: [Fr(int(i == j)) for i in range(k)]
def cycle(Q, n, r):
    k = len(Q); P, w = rows(Q, r); ok = True
    for j in range(k):
        y, H, *_ = newton(P, w, unit(k, j), n); ok &= posdef(H) and y == unit(k, (j+1) % k)
    return ok
r4 = weights(Q4, 3); r3 = weights(Q3, 2)
if PLANT: r4[2] *= Fr(1001, 1000); print('planted error: weight 3 of the 7-cycle example multiplied by 1.001')
T('Th 1: weights positive and equal to the printed ones', min(r4) > 0 and max(abs(float(a) - b) for a, b in zip(r4, R4)) < 6e-7, [round(float(x), 6) for x in r4])
T('Th 1: exact 7-cycle e_0 -> e_1 -> ... -> e_0, fourth powers, 6 unknowns, 49 terms, Hessians positive definite', cycle(Q4, 3, r4))
T('Th 3: exact 6-cycle, cubes, 5 unknowns, 36 terms, Hessians positive definite', min(r3) > 0 and cycle(Q3, 2, r3), [round(float(x), 6) for x in r3])
# attraction: S = (shift back) o N has the fixed point e_0 and N^7 = S^7. Lyapunov matrix X: X - J'XJ > 0 exactly, J = DS(e_0)
P, w = rows(Q4, r4); y, H, s, A, q = newton(P, w, unit(7, 0), 3)
K = [[6*sum(wi*t*dot(a, s)*a[i]*a[j] for wi, t, a in zip(w, q, A)) for j in range(6)] for i in range(6)]
DN = [list(c) for c in zip(*[solve(H, list(col)) for col in zip(*K)])]                     # DN = H^{-1}K in x_1..x_6
# S(x)_i = N(x)_{i+1}; coordinates 1..6 of S are N_2..N_6, N_0 = 1 - sum N_i
J = DN[1:] + [[-sum(DN[i][j] for i in range(6)) for j in range(6)]]
Jf = np.array(J, float); rho = abs(np.linalg.eigvals(Jf)).max(); X = np.eye(6); M = np.eye(6)
for _ in range(400): M = Jf@M; X = X + M.T@M
Xr = [[Fr(round(float((X[i, j] + X[j, i])/2)*10**4), 10**4) for j in range(6)] for i in range(6)]
Ja = [[Fr(round(float(v)*10**9), 10**9) for v in r] for r in J]; err = max(abs(a - b) for u, v in zip(J, Ja) for a, b in zip(u, v))
XJ = [[dot(r, c) for c in zip(*Ja)] for r in Xr]; JXJ = [[dot(c, d) for d in zip(*XJ)] for c in zip(*Ja)]
mx = sum(abs(v) for r in Xr for v in r); mj = max(abs(v) for r in Ja for v in r)
slack = 6*(2*mx*6*mj*err + mx*36*err*err)                                                   # crude bound for replacing J by its rounding Ja
L = [[Xr[i][j] - JXJ[i][j] - (slack if i == j else 0) for j in range(6)] for i in range(6)]
T('Th 1: the cycle attracts (exact Lyapunov inequality for the one-step map modulo rotation)', posdef(Xr) and posdef(L), f'spectral radius {rho:.4f} per step, {rho**7:.4f} per turn')

# ---------- Th 3: certificates, fourth powers, lengths 3..6 ----------
def padd(a, b, s=1):
    for m, c in b.items(): a[m] = a.get(m, 0) + s*c
    return a
def pmul(a, b):
    o = {}
    for m, c in a.items():
        for l, d in b.items(): t = tuple(x+y for x, y in zip(m, l)); o[t] = o.get(t, 0) + c*d
    return o
cert = json.load(open(os.path.join(HERE, 'cert.json')))
def sos_ok(k, C):
    c = C['c']; mult = C['mult']; e = lambda i: tuple(int(j == i) for j in range(k))
    if len(c) != k or sum(c) != 0: return False
    q = [{e(0): 1}] + [{e(0): 1, e(j): 1} for j in range(1, k)]; Pc = {}                    # q_0 = m, q_j = m + p_j
    for j in range(k):
        yj = {}
        for i in range(k): padd(yj, q[(j+i) % k], c[i])
        padd(Pc, pmul(yj, pmul(pmul(q[j], q[j]), padd(padd({}, q[(j+1) % k], 3), q[j], -2))))
    if mult:
        sg = {}
        for f in q: padd(sg, pmul(f, f))
        Pc = pmul(Pc, sg)
    Mo = [m for m in itertools.product(range(4), repeat=k) if sum(m) == 2 + mult and m[0] < 2 + mult]; N = len(Mo); D = {m: 2*v for m, v in Pc.items()}
    if [len(r) for r in C['G']] != list(range(N, 0, -1)): return False
    G = [[C['G'][min(a, b)][abs(a-b)] for b in range(N)] for a in range(N)]
    for a in range(N):
        for b in range(N): m = tuple(x+y for x, y in zip(Mo[a], Mo[b])); D[m] = D.get(m, 0) - G[a][b]
    return all(v == 0 for v in D.values()) and posdef(G)
for k in (3, 4, 5, 6): T(f'Th 3: fourth powers, no {k}-cycle (exact sum-of-squares identity, positive definite Gram matrix)', sos_ok(k, cert[str(k)]), f"c = {cert[str(k)]['c']}")
# ---------- Th 3: certificates, cubes, lengths 3..5: cubic Bernstein coefficients on integer simplices ----------
def simplex_positive(V, sg, c):
    k = len(c); m = len(V); tr = list(itertools.combinations_with_replacement(range(m), 3)); pr = list(itertools.combinations(range(m), 2))
    W = np.array(V, np.int64)[None]*2**12; n = 0
    while len(W):
        n += len(W); keep = []
        if n > 200000: return False, n
        for w in np.array_split(W, len(W)//5000 + 1):
            Y = sum(c[i]*np.roll(w, -i, 2) for i in range(k)); Z = 2*np.roll(w, -1, 2) - w; U = w*sg
            B = np.stack([sum((Y[:, a]*U[:, b]*Z[:, d]).sum(1) for a, b, d in itertools.permutations(t)) for t in tr], 1); keep.append(w[(B <= 0).any(1)])
        W = np.concatenate(keep)
        if not len(W): return True, n
        D = np.stack([abs(W[:, a] - W[:, b]).max(1) for a, b in pr], 1).argmax(1); i = np.arange(len(W)); pa = np.array(pr)[D]; s = W[i, pa[:, 0]] + W[i, pa[:, 1]]
        if (s % 2).any(): return False, n
        A_ = W.copy(); B_ = W.copy(); A_[i, pa[:, 0]] = s//2; B_[i, pa[:, 1]] = s//2; W = np.concatenate([A_, B_])
def cubes_ok(c):
    k = len(c); I = np.eye(k, dtype=int); M = [[0]*k for _ in range(k)]; tot = 0
    for j in range(k):
        for i in range(k): M[(j+i) % k][(j+1) % k] += c[i]; M[(j+1) % k][(j+i) % k] += c[i]
    if sum(c) or not posdef([r[1:] for r in M[1:]]): return False, 0
    jobs = [(I[1:], np.ones(k, int))]; seen = set()
    for s in itertools.product((1, -1), repeat=k):
        if abs(sum(s)) == k or s in seen: continue
        seen |= {tuple(g*x for x in s[i:] + s[:i]) for i in range(k) for g in (1, -1)}; jobs.append((I*np.array(s)[:, None], np.array(s)))
    for V, sg in jobs:
        ok, n = simplex_positive(V, sg, c); tot += n
        if not ok: return False, tot
    return True, tot
for c in ([-809, 1000, -191], [-523, 1000, -284, -193], [-466, 1000, -203, -216, -115]):
    ok, n = cubes_ok(c); T(f'Th 3: cubes, no {len(c)}-cycle (exact integers)', ok, f'c = {c}, {n} simplices')

# ---------- floating-point illustrations and sanity checks of the general lemmas ----------
rng = np.random.default_rng(1)
def fstep(A, b, n, x, m=1.):
    q = A@x - b; z = abs(q).max() or 1.; u = (m**.5)*abs(q/z)**((n-1)/2)
    return np.linalg.lstsq(A*u[:, None], u*q, rcond=None)[0]/n
w2 = np.inf; w1 = 0; wh = 0
for _ in range(1500):                                                                       # Lemma (no 2-cycle), Th 5 (hull contraction)
    d = int(rng.integers(1, 4)); m = d + int(rng.integers(1, 5)); A_ = rng.normal(size=(m, d)); b_ = rng.normal(size=m); n = rng.choice([1.2, 2, 3, 5, 9]); x, y_ = rng.normal(size=(2, d))*10**rng.uniform(-1, 1)
    g = lambda x: A_.T@(abs(A_@x-b_)**(n-1)*(A_@x-b_)); H_ = lambda x: n*(A_.T*abs(A_@x-b_)**(n-1))@A_; D_ = y_ - x; R_ = D_@(H_(x) + H_(y_))@D_; w2 = min(w2, 1 - D_@(g(y_) - g(x))/R_)
    W_ = abs(A_@x-b_)**(n-1); av = np.zeros(d); tt = 0
    for S in itertools.combinations(range(m), d):
        S = list(S); de = np.linalg.det(A_[S])**2*W_[S].prod(); av += de*np.linalg.solve(A_[S], b_[S]); tt += de
    wh = max(wh, abs(x - fstep(A_, b_, n, x) - (1-1/n)*x - av/tt/n).max()/(1 + abs(x).max() + abs(av/tt).max()))
T('Lemma 1 margin positive, averaging formula of Th 5 (1500 random problems)', w2 > 0 and wh < 1e-6, f'margin {w2:.1e}, error {wh:.1e}')
for _ in range(1000):                                                                       # Th 6 (one unknown)
    m = int(rng.integers(2, 9)); A_ = rng.normal(size=(m, 1))*10**rng.uniform(-2, 0, (m, 1)); b_ = rng.normal(size=m); n = rng.choice([1.2, 2, 3, 5, 9]); x = rng.normal(size=1)*10**rng.uniform(-1, 3)
    for t in range(600):
        s_ = fstep(A_, b_, n, x); x = x - s_
        if abs(s_[0]) < 1e-9*(1 + abs(x[0])): break
    w1 = max(w1, abs(s_[0])/(1 + abs(x[0])))
T('Th 6: one unknown, 1000 random problems and starts converge', w1 < 1e-9, f'{w1:.1e}')
Pf = np.array(P, float); wf = np.array(w, float); Bm = np.vstack([-np.ones(6), np.eye(6)]); e0 = np.eye(7)[0]; A_ = (Pf@Bm)*wf[:, None]**.25; b_ = -(Pf@e0)*wf**.25
val = lambda y: (abs(A_@y - b_)**4).sum(); cen = np.ones(6)/7; T('Objective on the cycle against the minimum', abs(val(np.zeros(6))/val(cen) - 4.8426) < 1e-3, f'ratio {val(np.zeros(6))/val(cen):.4f}, 4-norm ratio {(val(np.zeros(6))/val(cen))**.25:.4f}')
def oncycle(A, b, n, y, m=1., it=400):
    for t in range(it):
        s = fstep(A, b, n, y, m); y = y - s
        if abs(s).max() < 1e-10: return False, y
    z = y
    for _ in range(7): z = z - fstep(A, b, n, z, m)
    return abs(z - y).max() < 1e-7, y
print('   share of 100 starts that end on the 7-cycle, by start distance (one standard deviation per coordinate):', {e: sum(oncycle(A_, b_, 3, e*rng.normal(size=6))[0] for _ in range(100))/100 for e in (1e-3, 3e-3, 1e-2, 3e-2)})
print('   1000 starts centre + standard normal: on the cycle', sum(oncycle(A_, b_, 3, cen + rng.normal(size=6))[0] for _ in range(1000)))
g2 = -A_.T@b_; Mc = 3e6; ep = np.sqrt(abs(g2)/Mc); A2 = np.vstack([A_, np.diag(ep)]); b2 = np.r_[b_, np.sign(g2)*ep]; mu = np.r_[np.ones(49), np.full(6, Mc)]  # Th 2b
yls = np.linalg.solve((A2.T*mu)@A2, A2.T@(mu*b2)); ok, y_ = oncycle(A2, b2, 3, yls, mu); T('Th 2b, numerical instance: start at ordinary least squares, 3 million copies of six small rows, ends on a 7-cycle', ok and abs(yls).max() < 1e-9)
y = 1e-4*rng.normal(size=6); full = oncycle(A_, b_, 3, y)[0]                                # Th 7: step halving from a start that the full step leaves cycling
for t in range(200):
    s = fstep(A_, b_, 3, y); a = 1.; de = 4*((A_@y-b_)**3)@(A_@s)
    while val(y - a*s) > val(y) - 1e-4*a*de and a > 1e-9: a /= 2
    y = y - a*s
    if abs(a*s).max() < 1e-9: break
T('Th 7, instance: a start from which the full step cycles converges with step halving', full and abs(y - cen).max() < 1e-7, f'{t+1} steps')
# ---------- ordinary case: low-pass filter, 61 taps ----------
def design(p, safe, L=61, it=400):
    f = np.r_[np.linspace(0, .20, 100), np.linspace(.25, .5, 125)]; A = np.cos(2*np.pi*np.outer(f, np.arange(L//2 + 1))); b = (f <= .2)*1.; x = np.linalg.lstsq(A, b, rcond=None)[0]; nr = lambda x: np.linalg.norm(A@x - b, p); f0 = nr(x); pk = abs(A@x - b).max(); up = 1
    for t in range(it):
        s = fstep(A, b, p-1, x); a = 1.; q = A@x - b; z = abs(q).max(); dec = (abs(q/z)**(p-2)*(q/z)*(A@s/z)).sum()*p
        while safe and ((abs((q - a*(A@s))/z)**p).sum() > (abs(q/z)**p).sum() - 1e-4*a*dec) and a > 1e-9: a /= 2
        x = x - a*s; up = max(up, nr(x)/f0)
        if abs(a*(A@s)).max() < 1e-7: break
    return t+1, up, pk, abs(A@x - b).max()
its = []; upn = 0; ww = 1.; nc = 0                                                                # ordinary case: random regressions, p=4
for _ in range(2000):
    d = int(rng.integers(2, 9)); m = d + int(rng.integers(1, 40)); A = rng.normal(size=(m, d)) if rng.random() < .5 else rng.standard_t(2, size=(m, d)); b = rng.normal(size=m) if rng.random() < .5 else rng.standard_t(2, size=m)
    x = np.linalg.lstsq(A, b, rcond=None)[0] if rng.random() < .5 else 3*rng.normal(size=d); f = np.linalg.norm(A@x-b, 4); u = False
    for t in range(200):
        s = fstep(A, b, 3, x); x = x - s; f1 = np.linalg.norm(A@x-b, 4); u |= f1 > f*(1+1e-9); ww = max(ww, f1/f); f = f1
        if abs(A@s).max() < 1e-9*abs(b).max(): break
    else: nc += 1
    its.append(t+1); upn += u
print(f'   2000 random regressions, p=4, 2-8 unknowns, half started at least squares: not converged {nc}, steps median {np.median(its):.0f} max {max(its)}, runs in which the 4-norm error rose at some step {upn}, largest one-step rise x{ww:.1f}')
print('   61-tap low-pass filter, start least squares: p, full step (steps, largest p-norm error / starting one, peak error before, after), same with step halving')
for p in (4, 6, 10, 20):
    a_, b1 = design(p, False), design(p, True); print('   ', p, '%d %.3g %.5f %.5f' % a_, '| %d %.3g %.5f %.5f' % b1)
    if p == 4: T('ordinary case p=4: full step never raises the error', a_[1] <= 1 + 1e-9)
print('FAILED: ' + '; '.join(bad) if bad else 'all checks passed'); sys.exit(1 if bad else 0)
