[← All results](../../README.md#all-results) · Scheduling and operations

# A sharp overload point for rate-monotonic scheduling

**When processor shares are random, one number separates the loads that fit from those that do not.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.5 / 10** (GPT-6.3 Astra 5, Gemini Neon 4) | Gemini Helium: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="With many tasks, one number decides whether the schedule holds. Average distance between the overload point and the threshold u*, for random processor shares"></picture>

## The question

Real-time systems often give shorter-period tasks higher priority. If the processor shares are random, at what total load do the tasks stop fitting?

## The result

For any fixed periods and uniformly random processor shares, the change happens around one point u*, given by an explicit formula. With n tasks, a random task set's own limit differs from u* by at most 96/√n on average. The width of the transition is at most of order 1/√n. Some periods reach that order, and for harmonic periods the width is zero.

## Why it matters

This answers questions posed by Gopalakrishnan, who argued that such a threshold exists and asked for its value.

## Evidence

Full proof. The exact limits of 400 small random sets matched a standard analysis. In simulations with 12 period families the average limit was within 0.3/√n of u*, with a standard deviation of at most 0.15/√n.

## Limits

The constant 96 is crude, so the proof says little below about 100,000 tasks. A 1989 paper by Lehoczky, Sha and Ding was read only through a restatement.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [sim.py](sim.py) | Helper scripts and stored numbers used by the check |

To run the check: `python verify.py` in this folder. It passed on 22 December 2026 on exactly these files.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [Queue length and response-time variation](../queue-length-and-response-time/README.md) · [A gap in optimal inventory ordering](../inventory-ordering-gaps/README.md) →
