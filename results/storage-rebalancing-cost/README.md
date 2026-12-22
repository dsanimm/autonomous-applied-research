[← All results](../../README.md#all-results) · Data systems and networks

# Rebalancing storage after a failure

**Restoring a proportional load after a node fails can need more copying than replacing what was lost.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.0 / 10** (GPT-6.3 Astra 4, Gemini Neon 4) | Gemini Neon: the main result holds | Passes, but needs public data not copied here |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Restoring balance can cost more than replacing what was lost. Least data to move on average after one of the small nodes fails, as a multiple of the lost data"></picture>

## The question

With k copies of each item on different nodes, is re-creating the lost copies always enough to restore a load proportional to capacity?

## The result

No. For some sets of node sizes extra movement cannot be avoided by any placement. With a placement chosen before the failure, the unavoidable cost, averaged over which small node fails, can approach 2 − 1/k times the lost volume.

## Why it matters

A published evaluation treats the lost volume as the best possible cost. That target cannot always be reached.

## Evidence

Proof, with exact constructions and linear programs that agree on small cases.

## Limits

In the smallest case, allowing 5.3% overload removes the effect. None of six held-out public Ceph clusters met the condition. Two directly relevant papers were not available in full.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [maps.py](maps.py) | Helper scripts and stored numbers used by the check |

To run the check: `python verify.py` in this folder. The full run also needs the public Ceph cluster maps, in `data/maps/`, which we do not republish. The script passed on 22 December 2026 with that data in place.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [How many entries Maglev load balancers move](../maglev-load-balancer-moves/README.md) · [A conjecture about Count-Min sketches is false](../count-min-sketch-conjecture/README.md) →
