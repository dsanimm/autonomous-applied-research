"""Repeat the primary arithmetic from saved evaluation outputs."""
import json
import math
from pathlib import Path
from statistics import mean

if not __debug__:
    raise SystemExit("Run without -O.")
data = json.loads(Path(__file__).with_name("scores.json").read_bytes())
assert len(data) == 4 and all(len(rows) == 10 for rows in data.values())
for metric in ("AP","AUC"):
    results = {method: mean(mean(row[method][metric] for row in rows) for rows in data.values())
               for method in next(iter(data.values()))[0]}
    print(metric, results)
    external = max(v for k, v in results.items() if not k.endswith("_transport"))
    assert round(external,6) == (0.163020 if metric == "AP" else 0.780877)
    assert round(results["deletion_transport"],6) == (0.196954 if metric == "AP" else 0.901363)
    if metric == "AUC":
        assert results["scalar_transport"] > results["deletion_transport"]
print("Saved-score calculation passed.")
