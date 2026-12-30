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
assert len(data) == 210
a, b = avg("EP_Lag1_RTS"), avg("Huber_Lag1")
print(a,b)
assert round(100*(1-a/b),4) == 34.3501
assert round(100*(avg("EP_Lag1_RTS",True)/avg("KF_Lag1",True)-1),2) == 4.86
for scenario in sorted({r["scenario"] for r in data}):
    rows = [r["rmse"] for r in data if r["scenario"] == scenario]
    assert len(rows) == 30
    print(scenario, {k:mean(v[k] for v in rows) for k in rows[0]})
    if scenario == "sp10":
        assert mean(v["EP_Lag1_RTS"]-v["Huber_Lag1"] for v in rows) > 0
print("Saved-score calculation passed.")
