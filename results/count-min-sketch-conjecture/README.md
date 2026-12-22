[← All results](../../README.md#all-results) · Data systems and networks

# A conjecture about Count-Min sketches is false

**Streams of all-different items are not always the worst case.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **3.5 / 10** (GPT-6.3 Astra 4, Gemini Neon 3) | Gemini Neon: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Repeating items can beat the supposed worst case. Extra average error of a repeating stream over an all-distinct stream, which was conjectured to be the worst"></picture>

## The question

Count-Min sketches estimate how often items occur in a stream. A 2024 paper conjectured that, with conservative updates, a stream of all-different items gives the largest expected error. Is that right?

## The result

No. There are exact counterexamples. For 20 counters and 18 hashes, a repeating stream has a long-run error 4.3% above the supposed worst case.

## Why it matters

The all-different stream cannot be used as a guaranteed worst case for this sketch.

## Evidence

Exact counterexamples with a proof, and simulations with separate code.

## Limits

The proofs need almost as many hash functions as counters, which is unusual. Simulated violations elsewhere are under 1%, and none was found with few hashes per counter.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [data/](data) | Data used by the check |

To run the check: `python verify.py` in this folder. It passed on 22 December 2026 on exactly these files.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [Rebalancing storage after a failure](../storage-rebalancing-cost/README.md) · [What a cache's miss log can say about a larger cache](../cache-miss-logs/README.md) →
