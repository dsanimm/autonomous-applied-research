"""Estimator. Times are seconds from the scheduled hour; w0/w1 = last edit before / first edit after the stop."""
import numpy as np, os, events as E
PRE = (-4200, -1800)                 # level is fixed before the 30-minute warning banner
def load(w, d, h):
    p = f"data/{w}_{d}_{h}.npz"
    if not os.path.exists(p): return None
    z = np.load(p); return z["t"], z["bot"], z["u"]
HEAVY = 10                           # non-bot account with >= HEAVY edits in the 40 pre-banner minutes
def sel(x, cls):
    t, b, u = x
    if cls in ("light", "heavy"):    # classified only on activity before the banner, same rule on control days
        m = (t >= PRE[0]) & (t < PRE[1]); hv = (np.bincount(u[m], minlength=u.max()+1) >= HEAVY)[u]
        return np.sort(t[~b & (hv if cls == "heavy" else ~hv)])
    return np.sort(t if cls == "all" else t[b] if cls == "bot" else t[~b])
def window(w, e, h):
    t = np.sort(load(w, e, h)[0]); t = t[(t > -120) & (t < 3600)]
    i = np.diff(t).argmax(); return t[i], t[i+1]
def cnt(t, a, b): return int(np.searchsorted(t, b) - np.searchsorted(t, a))
def one(t, ctrls, w0, w1, bins, pre=PRE):
    """missing edits in the window, and excess over baseline in each (a,b) seconds-after-w1 bin ('ant' = banner to w0)."""
    c = lambda lo, hi: sum(cnt(x, lo, hi) for x in ctrls)
    k = cnt(t, *pre) / c(*pre)
    f = lambda lo, hi: cnt(t, lo, hi) - k * c(lo, hi)
    return -f(w0 + .5, w1), np.array([f(-1800, w0 + .5)] + [f(w1 + a, w1 + b) for a, b in bins])
def event(w, e, h, cls, win, bins, pre=PRE):
    ev = load(w, e, h); cs = [load(w, d, h) for k, d in E.days(e) if k]
    cs = [sel(c, cls) for c in cs if c is not None]
    if ev is None or len(cs) < 3: return None
    M, R = one(sel(ev, cls), cs, *win, bins, pre)
    P = np.array([np.r_[one(cs[i], cs[:i] + cs[i+1:], *win, bins, pre)] for i in range(len(cs))])
    return M, R, P                     # P: placebo rows (missing, ant, bins...) from control days
def pool(S, j):
    """pooled share for column j of R, with placebo SE: ratio-of-sums; placebo day = (R + share*M)."""
    M = sum(s[0] for s in S); R = sum(s[1][j] for s in S); r = R / M
    # n/(n+1) factor: leave-one-out placebo uses n-1 controls, the event uses n
    v = sum(np.mean((s[2][:, 1+j] + r * s[2][:, 0])**2) * (1+1/len(s[2])) / (1+1/(len(s[2])-1)) for s in S)
    return r, np.sqrt(v) / M, M, R
