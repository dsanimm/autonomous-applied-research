"""Repeat the primary arithmetic from saved evaluation outputs."""
import json
import math
from pathlib import Path
from statistics import mean

if not __debug__:
    raise SystemExit("Run without -O.")
data = json.loads(Path(__file__).with_name("scores.json").read_bytes())
ppl = {}
for method, series in data.items():
    assert len(series["loss"]) == 32 and len(series["prefix"]) == 64
    ppl[method] = math.exp(mean(series["loss"]))
    print(method, ppl[method], sum(series["prefix"]))
assert sum(data["kv_geoprod"]["prefix"]) == 35
assert sum(data["plain_age_norm_vh2o"]["prefix"]) == 0
assert round(ppl["kv_geoprod"],5) == 15.85509
assert ppl["plain_age_norm_vh2o"] < ppl["kv_geoprod"] < ppl["kd_pre_x_vnorm"]
print("Saved-score calculation passed.")
