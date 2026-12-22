"""Apparatus check on control days only: delete the edits inside the stop window and re-insert a fraction f within 5 min after it.
The scorer should return share ~ f at 10 min."""
import numpy as np, est, events as E, final as F
def fake(x, w0, w1, f, rng):
    t, b, u = (np.array(a) for a in x); m = (t > w0) & (t < w1); mv = m & (rng.random(len(t)) < f)
    t[mv] = w1 + rng.random(mv.sum()) * 300
    keep = ~m | mv
    return t[keep], b[keep], u[keep]
def run(evs, f, wikis=("enwiki",), H=E.ALL, seed=0):
    rng = np.random.default_rng(seed); r = []
    for wk in range(6):
        M = R = 0
        for e in evs:
            w0, w1 = est.window("enwiki", e, H[e])
            for w in wikis:
                cs = [est.load(w, d, H[e]) for k, d in E.days(e) if k]; cs = [c for c in cs if c is not None]
                if len(cs) <= wk: continue
                ev = fake(cs[wk], w0, w1, f, rng)
                s = F.score(F.groups(ev, w0), [F.groups(c, w0) for i, c in enumerate(cs) if i != wk], w0, w1, "human")
                M += s[0, 0]; R += s[2, 0] - s[2, 1]
        r.append(R / M)
    return np.array(r)
if __name__ == "__main__":
    ev = [e for e in E.DEV if e > "2018"]
    for f in (0, .25, .63, 1): x = run(ev, f); print("injected %.2f -> recovered mean %.2f, by control week" % (f, x.mean()), x.round(2))
