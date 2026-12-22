"""python fetch.py dev|held wiki... : store per-second edit times + bot flag (no names) for event and control days."""
import sys, os, time, calendar, numpy as np
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
import bzrange as z, events as E
MONTHLY = {"enwiki", "wikidatawiki", "commonswiki"}
def job(a):
    wiki, e, day, hour = a
    out = f"data/{wiki}_{day}_{hour}.npz"
    if os.path.exists(out): return
    y, m = int(day[:4]), int(day[5:7])
    ep = lambda *q: calendar.timegm(datetime(*q).timetuple())
    if wiki in MONTHLY: part, span = day[:7], (ep(y, m, 1), ep(y + m // 12, m % 12 + 1, 1))
    else: part, span = str(y), (ep(y, 1, 1), min(ep(y + 1, 1, 1), ep(2026, 12, 1)))
    c = ep(y, m, int(day[8:10]), hour)
    t0 = time.time()
    R = z.Remote(wiki, part)
    T, B, U, ids = [], [], [], {}
    for t, f in z.read(R, c - 60 * E.PRE, c + 60 * E.POST, span):
        if f[2] != b"revision" or f[3] != b"create": continue
        T.append(t - c); B.append(bool(f[14] or f[15])); U.append(ids.setdefault(f[8] or f[6], len(ids)))
    np.savez_compressed(out, t=np.array(T, float), bot=np.array(B, bool), u=np.array(U, int))
    print(wiki, day, len(T), "bot", sum(B), "%.1fMB %.0fs" % (R.nbytes / 1e6, time.time() - t0), flush=True)
def safe(a):
    try: job(a)
    except Exception as x: print("FAIL", a, repr(x), flush=True)
if __name__ == "__main__":
    ev = {"dev": E.DEV, "held": E.HELD, "all": E.ALL}[sys.argv[1]]
    if sys.argv[1] != "dev": assert os.path.exists("prereg.md"), "write prereg.md first"
    J = [(w, e, d, h) for w in sys.argv[2:] for e, h in ev.items() for k, d in E.days(e) if (w == "enwiki" or abs(k) < 3) and (w == "enwiki" or e > "2017")]
    with ThreadPoolExecutor(2) as p: list(p.map(safe, J))
    print("done")
