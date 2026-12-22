[← All results](../../README.md#all-results) · Scheduling and operations

# Average waiting time in a general queue

**A smaller guaranteed limit on the average wait when only the load and the variability are known.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **5.5 / 10** (GPT-6.3 Astra 6, Gemini Neon 5) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="The guaranteed limit on average waiting moves close to the best possible. Average wait at 90% load when arrivals and service both vary strongly (squared variation 4), in average gaps between arrivals"></picture>

## The question

In a stable first-come-first-served queue with one server, independent arrival gaps and independent service times, how large can the average wait be if you know only the load ρ and the variability of arrivals (c_a²) and service (c_s²)?

## The result

For every load ρ below 1, in units of the average time between arrivals: `E[W] ≤ [(1 − β(1−ρ))·c_a² + ρ²·c_s²] / (2(1−ρ))`, where β = 2(1 − ln 2), about 0.6137.

A sharper version, from one scalar equation, is strictly below Daley's 1977 bound whenever arrivals vary at all. The result also proves a formula conjectured by Chen and Whitt in 2020, for loads of at least 1/2 and c_a² ≤ 2.

## Why it matters

Whenever arrival gaps vary, anyone who uses a guaranteed limit based on these few numbers can replace Daley's with a smaller one.

## Evidence

Proved by hand, except the Chen–Whitt part, which also uses an exact computer check over 695 boxes. None of 300 pre-registered random queues broke the bounds.

## Limits

The gain is modest, and the leading term under heavy traffic is unchanged. The simple formula is below Daley's only for loads above 0.387. The best possible bound is still open, and bounds that use more information can be smaller.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [heldout.json](heldout.json), [verify_region.py](verify_region.py) | Helper scripts and stored numbers used by the check |

To run the check: `python verify.py` in this folder. It passed on 22 December 2026 on exactly these files.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [Making task graphs series-parallel](../series-parallel-task-graphs/README.md) · [Queue length and response-time variation](../queue-length-and-response-time/README.md) →
