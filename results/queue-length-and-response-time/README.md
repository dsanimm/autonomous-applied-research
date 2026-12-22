[← All results](../../README.md#all-results) · Scheduling and operations

# Queue length and response-time variation

**Counting how many jobs are present gives a floor on how unsteady response times must be.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **5.5 / 10** (GPT-6.3 Astra 5, Gemini Neon 6) | GPT-6.3 Astra: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Occupancy data alone show how unsteady response times must be. A guaranteed floor on the variation of response times, for a given variation of the number of jobs present"></picture>

## The question

Can you bound how variable response times are by looking only at how many jobs are present?

## The result

In a stationary system with random (Poisson) arrivals and any scheduling policy that cannot see the future, `sd(N) ≤ λ·sd(W) + √L`. Here N is the number present, L its average, λ the arrival rate and W the time in the system.

A sharp result for rare, very long delays is also proved.

## Why it matters

Occupancy data alone give a lower limit on response-time variation, whatever the scheduling policy.

## Evidence

Full proof. Exact solutions of 400 random policies agree.

## Limits

The first formula is a guaranteed floor, and it is not claimed to be reachable in every case. Poisson arrivals are essential, and batch arrivals can break it. The case where jobs leave in arrival order was already known. Brumelle (1972) could not be read, so priority is not settled.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |

To run the check: `python verify.py` in this folder. It passed on 22 December 2026 on exactly these files.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [Average waiting time in a general queue](../average-wait-in-a-queue/README.md) · [A sharp overload point for rate-monotonic scheduling](../rate-monotonic-threshold/README.md) →
