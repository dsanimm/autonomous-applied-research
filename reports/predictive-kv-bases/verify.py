"""Repeat the primary arithmetic from saved evaluation outputs."""
import json
import math
from pathlib import Path
from statistics import mean

if not __debug__:
    raise SystemExit("Run without -O.")
data = json.loads(Path(__file__).with_name("scores.json").read_bytes())
for panel, methods in data.items():
    ppl = {k: math.exp(mean(v)) for k, v in methods.items()}
    candidate = methods["predict_select_sink"]
    print(panel, ppl)
    assert all(len(v) == (32 if panel == "locked_32" else 16) for v in methods.values())
    for rival in (("pre_anchor_kivi_sink", "predict_fixed_2scale_sink") if panel == "locked_32" else set(methods) - {"fp16","predict_select_sink"}):
        wins = sum(a < b for a, b in zip(candidate, methods[rival]))
        gain = 100 * (1 - (ppl["predict_select_sink"]-ppl["fp16"])/(ppl[rival]-ppl["fp16"]))
        print(rival, wins, round(gain, 2))
        if panel == "locked_32":
            assert (wins, round(gain, 2)) == ((30,34.47) if rival.startswith("pre_") else (31,47.09))
        else:
            assert wins == 16
assert 8192 + 130048 + 8128 + 16256 + 8128 == 170752
print("Bits per scalar", 170752 / (512*64*2))
print("Saved-score calculation passed.")
