"""Re-checks the claim: E[excess]/sqrt(M) -> c(N,r). NumPy/SciPy only, about a minute. Exit 1 on failure."""
import sys, base64
import numpy as np
from math import sqrt, pi
from scipy.integrate import quad

def g(w, N, n):
    return max(0.0, (1/w - 1)/N - (w**(-n/N) - 1)/n)
def c(N, r):
    n = N - r
    return n*(n-1)/(N*sqrt(pi)) * quad(lambda y: sqrt(g(y*y, N, n))*2*y, 0, 1, limit=800)[0]
def c_inf():
    f = lambda y: sqrt(max(0.0, 1 + (-2*np.log(y) - 1)/(y*y)))*2*y
    return quad(f, 0, 1, limit=800)[0]/sqrt(pi)

def fill(lists, M):
    """round-robin fill; lists[i](k) yields i's preferences"""
    own = [-1]*M; its = [iter(l) for l in lists]; left = M
    while True:
        for i, it in enumerate(its):
            for s in it:
                if own[s] < 0:
                    own[s] = i; break
            left -= 1
            if left == 0: return np.array(own)
def ap(off, skip, M):
    x = off
    while True:
        yield x
        x += skip
        if x >= M: x -= M
def excess(full, red, removed, N):
    """slots owned by a survivor before and by a different survivor after; also slots of removed backends"""
    names = np.array([i for i in range(N) if i not in removed]); new = names[red]
    lost = np.isin(full, list(removed))
    return int(((full != new) & ~lost).sum()), int(lost.sum())

M64 = (1 << 64) - 1
def murmur128(data, seed):               # murmur3 x64 128, as pkg/murmur3 in Cilium
    c1, c2 = 0x87c37b91114253d5, 0x4cf5ad432745937f
    rot = lambda x, k: ((x << k) | (x >> (64-k))) & M64
    def fmix(k):
        k ^= k >> 33; k = k*0xff51afd7ed558ccd & M64; k ^= k >> 33
        k = k*0xc4ceb9fe1a85ec53 & M64; return k ^ (k >> 33)
    h1 = h2 = seed; nb = len(data)//16
    for b in range(nb):
        k1 = int.from_bytes(data[16*b:16*b+8], 'little'); k2 = int.from_bytes(data[16*b+8:16*b+16], 'little')
        h1 ^= rot(k1*c1 & M64, 31)*c2 & M64; h1 = ((rot(h1, 27)+h2)*5 + 0x52dce729) & M64
        h2 ^= rot(k2*c2 & M64, 33)*c1 & M64; h2 = ((rot(h2, 31)+h1)*5 + 0x38495ab5) & M64
    t = data[16*nb:]
    k1 = int.from_bytes(t[:8], 'little'); k2 = int.from_bytes(t[8:], 'little')
    h2 ^= rot(k2*c2 & M64, 33)*c1 & M64; h1 ^= rot(k1*c1 & M64, 31)*c2 & M64
    h1 ^= len(data); h2 ^= len(data); h1 = (h1+h2) & M64; h2 = (h2+h1) & M64
    h1, h2 = fmix(h1), fmix(h2); h1 = (h1+h2) & M64; return h1, (h2+h1) & M64
SEED = int.from_bytes(base64.b64decode("JLfvgnHc2kaSUFaI")[:4], 'big')   # Cilium DefaultHashSeed
def cilium_pair(name, M):
    h1, h2 = murmur128(name.encode(), SEED); return h1 % M, h2 % (M-1) + 1

def sim_uniform(M, N, r, reps, rng):
    e = []
    for _ in range(reps):
        L = [rng.permutation(M).tolist() for _ in range(N)]
        rem = set(rng.choice(N, r, replace=False).tolist())
        e.append(excess(fill(L, M), fill([L[i] for i in range(N) if i not in rem], M), rem, N)[0])
    return np.mean(e), np.std(e, ddof=1)/sqrt(reps)
def sim_cilium(M, N, r, reps, rng):
    e = []
    for _ in range(reps):
        ids = rng.choice(65536, N, replace=False)
        names = sorted(f"10.244.{a >> 8}.{a & 255}:8080" for a in ids)       # Cilium sorts by name
        P = [cilium_pair(x, M) for x in names]
        rem = set(rng.choice(N, r, replace=False).tolist())
        e.append(excess(fill([ap(*p, M) for p in P], M),
                        fill([ap(*P[i], M) for i in range(N) if i not in rem], M), rem, N)[0])
    return np.mean(e), np.std(e, ddof=1)/sqrt(reps)

if __name__ == "__main__":
    ok = True
    def chk(name, cond):
        global ok; ok &= bool(cond); print("PASS" if cond else "FAIL", name)
    chk("murmur3 test vector", murmur128(b"hello", 0) == (0xcbd8a7b341bd9b02, 0x5b1e906a48ae1d19))
    print("c_inf =", c_inf()); chk("c_inf = 1.0477", abs(c_inf()-1.04765) < 1e-4)
    chk("c(N,1) -> c_inf", abs(c(20000, 1)-c_inf()) < 2e-3)
    rng = np.random.default_rng(20261222)
    # positive control: rendezvous owner (argmin of rank) must show zero excess
    R = rng.random((2000, 8)); a = R.argmin(1); b = R[:, 1:].argmin(1)+1
    chk("rendezvous control has zero excess", ((a != b) & (a != 0)).sum() == 0)
    # Variance formula behind c: direct quadrature of the integrand against the closed form
    N, n, P = 9, 7, 0.6
    num = quad(lambda u: (lambda q: q**(-2*N)*q**(N-1)*(1-q**(N-1)) + q**(-2*n)*q**(n-1)*(1-q**(n-1))
               - 2*q**(-N-n)*q**(N-1)*(1-q**(n-1)))(1-u), 0, P)[0]
    chk("variance identity", abs(num - g((1-P)**N, N, n)) < 1e-8*num)
    for M, N, r, reps in [(40009, 6, 1, 60), (40009, 10, 1, 40), (40009, 10, 4, 40)]:
        m, se = sim_uniform(M, N, r, reps, rng); t = c(N, r)*sqrt(M)
        print(f"uniform lists M={M} N={N} r={r}: excess {m:.1f} +- {se:.1f}, limit formula {t:.1f}")
        chk("  within 10% + 3 s.e.", abs(m-t) < .10*t + 3*se)
    v = [sim_cilium(M, 30, 1, k, rng) for M, k in ((16381, 40), (131071, 8))]
    print("Cilium hash, N=30:", v, "formula", c(30, 1)*sqrt(16381), c(30, 1)*sqrt(131071))
    ex = np.log(v[1][0]/v[0][0])/np.log(131071/16381)
    print("growth exponent in M:", ex); chk("exponent near 1/2 (0.38..0.55)", .38 < ex < .55)
    sys.exit(0 if ok else 1)
