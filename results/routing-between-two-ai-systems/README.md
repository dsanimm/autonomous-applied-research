[← All results](../../README.md#all-results) · Statistics and AI evaluation

# What one run says about routing between two AI systems

**One run of each system fixes the possible gain from routing only up to an interval, and often that interval starts at zero.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **5.0 / 10** (GPT-6.3 Astra 5, Gemini Neon 5) | GPT-6.2 Sol: the main result holds | Passes, but needs public data not copied here |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="One run certified no routing gain. Rerunning disagreements often did. Picking the right AI system for each item, tested from public benchmark results"></picture>

## The question

Two AI systems are each run once on the same test items. How much could you gain by picking the right one for each item?

## The result

Let a and d be the expected shares of items both solve and both fail, and b the smaller expected share that only one solves. If the runs are independent given the item, the possible gain is anywhere from `max(0, b − √(a·d))` to `b`, and nothing narrower can be concluded from these shares alone. Counts from a finite test set also need a statistical test.

## Why it matters

Apparent gains from combining systems may be luck. Rerunning both systems only on the items that one alone solved can settle it cheaply.

## Evidence

On SWE-bench Verified, 6 of 9,045 system pairs have a lower limit above zero, and an exact test certifies none. In archives with repeated runs, rerunning 19–34% of items certified a gain in 60% (GSM8K), 21% (MATH-500) and 81% (GPQA) of trials. This last part is exploratory.

## Limits

Runs must be independent given the item. The gain is a ceiling, not what a real router achieves. The rerun rule holds for expected results.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [core.py](core.py), [exact.py](exact.py), [multirun.py](multirun.py), [rerun.py](rerun.py) | Helper scripts and stored numbers used by the check |

The short proof is worked through in [outside_check.md](outside_check.md), and `verify.py` checks it numerically.

To run the check: `python verify.py` in this folder. The full run also needs results of repeated benchmark runs (SWE-bench, GSM8K, MATH-500, GPQA), which we do not republish. The script passed on 22 December 2026 with that data in place.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [A gap in optimal inventory ordering](../inventory-ordering-gaps/README.md) · [Finite prediction intervals under a shifted input mix](../prediction-intervals-under-shift/README.md) →
