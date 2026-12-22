"""Benchmark: if each blocked editor re-saved exactly one pending edit, share = distinct editors / edits in same clock window on control days."""
import numpy as np, sys, est, events as E
def bench(w, evs, cls="human", H=E.ALL):
    D = M = 0
    for e in evs:
        if est.load("enwiki", e, H[e]) is None: continue
        w0, w1 = est.window("enwiki", e, H[e])
        for k, d in E.days(e):
            x = est.load(w, d, H[e]) if k else None
            if x is None: continue
            t, b, u = x; m = (t > w0) & (t < w1) & (~b if cls == "human" else b)
            M += m.sum(); D += len(np.unique(u[m]))
    return D / M
if __name__ == "__main__":
    for e in E.DEV:
        if est.load("enwiki", e, E.DEV[e]) is not None: print(e, "%.2f" % bench("enwiki", [e]))
