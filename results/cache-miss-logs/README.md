[← All results](../../README.md#all-results) · Data systems and networks

# What a cache's miss log can say about a larger cache

**The benefit of a larger cache is fixed only up to an exact interval, but simple replay does well in practice.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **3.0 / 10** (GPT-6.3 Astra 3, Gemini Neon 3) | GPT-6.2 Sol: the main result holds | Passes, but needs public data not copied here |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="A miss log says little in theory and a fair amount in practice. How uncertain the estimate for a cache of twice the size is, in points of repeat misses (median over seven public traces)"></picture>

## The question

A cache logs only its misses. From that log alone, how many of them would a larger cache have avoided?

## The result

The number is fixed only up to an exact interval, and both ends can really occur. The upper end is new.

## Why it matters

It shows how far a miss log can be trusted when sizing a cache.

## Evidence

On seven public traces the median width was 77 points in the worst case, but 12.6 under realistic conditions. Simply replaying the log at the larger size was off by a median of 3.3 points, and at most 33.6.

## Limits

Exact least-recently-used caches only. The realistic range comes from a search and could be wider. A 1970 paper by Coffman and Randell was not opened.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [budget.py](budget.py), [core.py](core.py), [explore1.py](explore1.py), [heldout.py](heldout.py), [heldout_real.py](heldout_real.py), [ho_corda_10.json](ho_corda_10.json), [ho_corda_20.json](ho_corda_20.json), [ho_corda_5.json](ho_corda_5.json) and 46 more | Helper scripts and stored numbers used by the check |

To run the check: `python verify.py` in this folder. The full run also needs public cache traces, which we do not republish. The script passed on 22 December 2026 with that data in place.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [A conjecture about Count-Min sketches is false](../count-min-sketch-conjecture/README.md) · [Making task graphs series-parallel](../series-parallel-task-graphs/README.md) →
