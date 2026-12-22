"""Frozen scoring. python final.py <wikis,comma> <dev|held|all2017|short|long>
Baseline: same clock minutes on control weeks, scaled by human (or bot) edits 70-30 min before the scheduled hour.
SE: each control day is scored as if it were the event (leave-one-out), summed over wikis within the day."""
import sys, numpy as np, est, events as E
HZ = [300, 600, 1800, 3600]
def groups(x, w0):
    t, b, u = x; m = (t >= w0 - 1800) & (t <= w0) & ~b
    k = np.zeros(u.max() + 1, bool); k[u[m]] = 1; k = k[u]
    s = np.sort
    return dict(human=s(t[~b]), bot=s(t[b]), inc=s(t[~b & k]), arr=s(t[~b & ~k]))
def score(ev, cs, w0, w1, g):
    lv = "bot" if g == "bot" else "human"; c = est.cnt
    k = c(ev[lv], *est.PRE) / max(sum(c(x[lv], *est.PRE) for x in cs), 1)
    B = lambda a, b: k * sum(c(x[g], a, b) for x in cs)
    miss = B(w0 + .5, w1) - c(ev[g], w0 + .5, w1)
    return np.array([[miss, 0]] + [[c(ev[g], w1, w1 + h), B(w1, w1 + h)] for h in HZ])     # rows: (obs, base)
def event(wikis, e, h, g):
    w0, w1 = est.window("enwiki", e, h); tot = 0; plc = {}
    for w in wikis:
        ev = est.load(w, e, h)
        cs = {k: est.load(w, d, h) for k, d in E.days(e) if k}
        cs = {k: groups(x, w0) for k, x in cs.items() if x is not None}
        if ev is None or len(cs) < 3: continue
        tot = tot + score(groups(ev, w0), list(cs.values()), w0, w1, g)
        for k in cs: plc[k] = plc.get(k, 0) + score(cs[k], [v for j, v in cs.items() if j != k], w0, w1, g)
    return None if not plc else (tot, np.array(list(plc.values())), w1 - w0)
def pooled(S):
    """per horizon: share recovered (R/M) +- se, and % change of activity +- se, + event signs, + jackknife se of share"""
    out = []; T = sum(s[0] for s in S); M = T[0, 0]
    for j in range(1, len(HZ) + 1):
        R = T[j, 0] - T[j, 1]; r = R / M
        v = sum(np.mean((s[1][:, j, 0] - s[1][:, j, 1] + r * s[1][:, 0, 0]) ** 2) for s in S)
        v0 = sum(np.mean((s[1][:, j, 0] - s[1][:, j, 1]) ** 2) for s in S)
        n = len(S); jk = np.array([(R - s[0][j, 0] + s[0][j, 1]) / (M - s[0][0, 0]) for s in S]) if n > 1 else np.array([r])
        out.append(dict(H=HZ[j-1], M=M, R=R, share=r, se=v**.5 / M, jse=((n-1)/n*((jk-jk.mean())**2).sum())**.5,
                        pct=100*R/T[j, 1], pse=100*v0**.5/T[j, 1], neg=sum(s[0][j, 0] < s[0][j, 1] for s in S), n=n))
    return out
def pick(tag):
    a = {"dev": E.DEV, "held": E.HELD}.get(tag, E.ALL)
    return [e for e in a if est.load("enwiki", e, E.ALL[e]) is not None and (tag != "all2017" or e > "2017") and (tag != "short" or e > "2018") and (tag != "long" or e < "2018")]
if __name__ == "__main__":
    W = sys.argv[1].split(",")
    for tag in sys.argv[2:]:
        for g in ("human", "inc", "arr", "bot"):
            S = [event(W, e, E.ALL[e], g) for e in pick(tag)]; S = [s for s in S if s and s[2] >= 60]
            if S:
                for o in pooled(S):
                    print("%s %-7s %-5s H=%4d n=%2d M=%6.0f share %+.2f se %.2f (jack %.2f) | activity %+.1f%% se %.1f | below in %d/%d" % (sys.argv[1], tag, g, o["H"], o["n"], o["M"], o["share"], o["se"], o["jse"], o["pct"], o["pse"], o["neg"], o["n"]))
