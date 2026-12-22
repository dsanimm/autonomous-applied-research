"""Same scoring as final.py, but each account counts at most once per minute (minutes aligned to the reopening), on event and control days alike.
python final2.py <wikis,comma> <tags...>"""
import sys, numpy as np, est, events as E, final as F
def dedup(x, w1):
    t, b, u = x; o = np.lexsort((t, u)); t, b, u = t[o], b[o], u[o]
    q = np.floor((t - w1) / 60); k = np.r_[True, (np.diff(u) != 0) | (np.diff(q) != 0)]
    return t[k], b[k], u[k]
def event(W, e, h, g, raw=est.load, rawwin=est.window):
    w = rawwin("enwiki", e, h)
    def ld(a, d, hh):
        x = raw(a, d, hh); return None if x is None or not len(x[0]) else dedup(x, w[1])
    est.load, est.window = ld, lambda *a: w
    try: return F.event(W, e, h, g)
    finally: est.load, est.window = raw, rawwin
def table(W, evs, gs=("human", "inc", "arr", "bot")):
    out = {}
    for g in gs:
        S = [event(W, e, E.ALL[e], g) for e in evs]; S = [s for s in S if s and s[2] >= 60]
        if S: out[g] = F.pooled(S)
    return out
def show(name, T):
    for g, P in T.items():
        for o in P: print("%s %-5s H=%4d n=%2d M=%5.0f share %+.2f se %.2f (jack %.2f) | activity %+.1f%% se %.1f | below %d/%d" % (name, g, o["H"], o["n"], o["M"], o["share"], o["se"], o["jse"], o["pct"], o["pse"], o["neg"], o["n"]))
if __name__ == "__main__":
    for tag in sys.argv[2:]: show(sys.argv[1] + " " + tag, table(sys.argv[1].split(","), F.pick(tag)))
