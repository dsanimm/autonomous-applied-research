"""Repeat the primary arithmetic from saved evaluation outputs."""
import json
import math
from pathlib import Path
from statistics import mean

if not __debug__:
    raise SystemExit("Run without -O.")
data = json.loads(Path(__file__).with_name("scores.json").read_bytes())
def avg(arm, clean=False):
    return mean(row["rmse"][arm] for row in data if (row["scenario"] == "clean") == clean)
assert len(data) == 150
a, b = avg("LCO_noD"), avg("GNC_LOO")
print(a,b)
assert round(100*(1-a/b),2) == 26.76
assert round(100*(avg("LCO_noD",True)/avg("GP_L2",True)-1),2) == 18.33
gains = {}
for scenario in sorted({r["scenario"] for r in data}):
    rows = [r["rmse"] for r in data if r["scenario"] == scenario]
    assert len(rows) == 25
    print(scenario, {k:mean(v[k] for v in rows) for k in rows[0]})
    if scenario != "clean":
        gains[scenario] = sum(v["GNC_LOO"]-v["LCO_noD"] for v in rows)
share = sum(v for k,v in gains.items() if "cluster" in k)/sum(gains.values())
assert abs(share - .98735) < .0001
print("Cluster share", share)
print("Saved-score calculation passed.")
