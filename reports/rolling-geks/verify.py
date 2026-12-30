"""Offline identities, exact shape bounds and published summary reconstruction."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--panels", type=Path, help="also replay the 19 fresh monthly NPZ files")
args = parser.parse_args()
src = Path(__file__).resolve().parent
sys.path.insert(0, str(src))
import practice
import stockup

if not __debug__:
    raise SystemExit("Run without -O so the recurrence and fixture checks execute.")
subprocess.run([sys.executable, "-B", "-E", "examples.py"], cwd=src, check=True)
stock = json.loads((src/"stockup.json").read_text())
for W, target in [(13, (F(2,65), F(2,65), F(1,195))), (25, (F(1,75), F(1,75), F(1,700)))]:
    assert json.loads(json.dumps(stockup.evaluate(W))) == stock[str(W)]
    rows = []
    for L in range(3,13):
        for k in range(1,min(3,L-1)+1):
            def u(j):
                return (0 < j % L <= k) - (0 < -j % L <= k)
            def lag(j):
                return F(u(j)+u(W-j),W*L)
            mean = F(2*sum(u(j) for j in range(1,W)),W*(W-1)*L)
            rows.append((lag(1),lag((W-1)//2),mean))
            if (W,L,k)==(13,7,2):
                assert u(1)==1 and lag(1)==0 and mean*L==F(1,78)
    assert tuple(max(map(abs,col)) for col in zip(*rows))==target
    assert sum(h<0 for _,h,_ in rows)==(11 if W==13 else 4)
    assert all(m>=0 and a>=0 for m,_,a in rows)
    print("PASS", W, "sharp factors", target, "and stock-up grid")

practice.fixture()
p = json.loads((src/"practice.json").read_text())
# See protocol.md for the public description of the prespecified test.
assert practice.summarize(p["old"])==p["old_summary"]
fresh = {k:v for k,v in p["fresh"].items() if "excluded" not in v}
assert len(fresh)==18 and set(p["fresh"])-set(fresh)=={"wsha"}
assert p["fresh"]["wsha"]["T"]==37 and min(r["min_overlap"] for r in fresh.values())>=1
bal = {k:v["balanced"] for k,v in fresh.items()}
for group, key, counts in [(fresh,"summary",[15,12,12]),(bal,"balanced",[15,9,12])]:
    for r in group.values():
        x = r["13"]["levels"]
        g = r["13"]["gap"]
        b = [x[n] for n in practice.B]
        np.testing.assert_allclose(g, (x["move"]+x["window"])/2-np.mean(b), atol=1e-12)
        assert r["passed"]==[np.ptp(b)<abs(g),g*r["chain_full"]>0,abs(x["move"]-x["window"])<abs(g)]
    summary = practice.summarize(group)
    assert not summary["joint"] and [a[0] for a in summary["P123"]]==counts
    assert (summary["gap_difference"][0]<0)==(key=="summary")
    for w in practice.WINDOWS:
        if key=="balanced":
            delta = np.array([v[w]["range7"]-v["balanced"][w]["range7"] for v in fresh.values()])
            ix = np.random.default_rng(4204).integers(len(delta),size=(10000,len(delta)))
            summary[w]["all_minus_balanced"] = [np.median(delta),*np.quantile(np.median(delta[ix],1),[.025,.975])]
        else:
            assert summary[w]["range7"][1]>.10
            lo,hi = summary[w]["move_mean"][1:]
            assert lo<.10<hi
    if key=="balanced":
        summary["coverage_median"]=np.median([v["coverage"] for v in fresh.values()])
    assert summary==p[key]
    print("PASS", key, counts, "joint test failed as reported, intervals reproduced")
if args.panels:
    for name, saved in p["fresh"].items():
        assert practice.load_panel(args.panels/(name+".npz"))==saved, name
    print("PASS fresh monthly panels reproduced all 19 category records")
else:
    print("Offline summary replay only. Use --panels for monthly data.")
