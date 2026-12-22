[← All results](../../README.md#all-results) · Scheduling and operations

# Making task graphs series-parallel

**Forcing a task graph into series-parallel form never needs to slow it by a factor of 4, but can need more than 2.2.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **5.5 / 10** (GPT-6.3 Astra 6, Gemini Neon 5) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="The cost of a series-parallel schedule is between 2.22 and 4. How many times longer the critical path may have to become, in the worst case"></picture>

## The question

Series-parallel task graphs are easier to schedule. If you add ordering constraints to make any graph series-parallel, how much longer must its critical path get when task durations are known?

## The result

A factor below 4 always suffices, by a polynomial-time method. No factor below 20/9 ≈ 2.22 suffices for all graphs.

## Why it matters

The upper bound also makes the shortest such extension approximable within a factor of 4. Earlier authors had speculated that it might be extremely hard to approximate.

## Evidence

Full proofs of both bounds. On 402 test graphs the worst ratio was 2.5. One explicit graph forces more than 2.11.

## Limits

The exact constant is open. The older conjecture that 4/3 suffices had been refuted elsewhere one day earlier (21 December 2026), and that is credited. Only the abstract of a related 2004 report by Pan and Hsu could be read.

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

← [What a cache's miss log can say about a larger cache](../cache-miss-logs/README.md) · [Average waiting time in a general queue](../average-wait-in-a-queue/README.md) →
