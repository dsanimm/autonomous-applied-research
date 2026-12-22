"""Re-checks the claim from the stored per-edit times (data/*.npz: seconds, bot flag, slice-local account number; no names)
and re-downloads one slice from the public dump to check the stored data. Exit code 1 on any failure."""
import sys, os, calendar, numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))
import bzrange as z, est, events as E, final as F, final2 as F2, inject, pend
bad = []
def check(name, ok, info=""):
    print("ok  " if ok else "FAIL", name, info)
    if not ok: bad.append(name)
if "--offline" not in sys.argv:
    c = calendar.timegm((2024, 3, 20, 14, 0, 0)); R = z.Remote("enwiki", "2024-03")
    t = [x - c for x, f in z.read(R, c + 600, c + 1500, (calendar.timegm((2024, 3, 1, 0, 0, 0)), calendar.timegm((2024, 4, 1, 0, 0, 0)))) if f[2] == b"revision" and f[3] == b"create"]
    s = est.load("enwiki", "2024-03-20", 14)[0]; s = s[(s >= 600) & (s < 1500)]
    check("stored slice equals fresh download", len(t) == len(s) and np.allclose(np.sort(t), np.sort(s)), "%d edits" % len(t))
B = "dewiki,frwiki,eswiki,ruwiki,itwiki".split(",")
short = [e for e in E.ALL if e > "2018"]
for f in (0, .63, 1):
    m = inject.run([e for e in E.DEV if e > "2018"], f).mean()
    check("injected rebound %.2f recovered" % f, abs(m - f) < .1, "%.2f" % m)
def line(n, o): return "%s share %+.2f se %.2f, activity %+.1f%% se %.1f, below in %d/%d" % (n, o["share"], o["se"], o["pct"], o["pse"], o["neg"], o["n"])
en = F2.table(["enwiki"], short); sb = F2.table(B, F.pick("all2017")); lg = F.pooled([F.event(["enwiki"], e, E.ALL[e], "human") for e in E.DEV if e < "2018"])
o = en["human"][1]; check("enwiki short stops, 10 min, below baseline", o["share"] + 1.96 * o["se"] < 0, line("", o))
o = sb["human"][1]; check("set B, 10 min, upper limit below 0.25", o["share"] + 1.96 * o["se"] < .25, line("", o))
o = lg[1]; check("enwiki 13-46 min stops, 10 min, upper limit below 0.25", o["share"] + 1.96 * o["se"] < .25, line("", o))
b = pend.bench("enwiki", short); check("resubmission benchmark above every upper limit", b > .4, "%.2f" % b)
sys.exit(bool(bad))
