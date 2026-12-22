[← All results](../../README.md#all-results) · Engineering and imaging

# A greedy rule for bounding-box hierarchies

**Read literally, a well-known splitting rule can be far from optimal.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **2.5 / 10** (GPT-6.3 Astra 3, Gemini Neon 2) | Gemini Neon: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="The literal greedy rule can build a very poor box hierarchy. Total box volume compared with the best hierarchy, on the 3D example with 101 pieces"></picture>

## The question

Graphics and geometry software groups shapes into nested boxes. Does the rule "minimise the children's total volume" always give a result close to the best?

## The result

No. Read literally, it can cost arbitrarily close to n/2 times the best hierarchy for n pieces, in two and three dimensions.

## Why it matters

It rules out the literal rule as an approximation method for an open problem posed by Abrahamsen and Halperin.

## Evidence

Complete proof, with exact checks including 1,001 pieces.

## Limits

The rule actually used in the 1998 paper that made it known is **not** broken by this example. The construction needs a very thin piece. On random triangulations the median ratio was 1.37.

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

← [How wrong the two-span beam rule can be](../beam-loading-rule-error/README.md) · [Simplifying lines piece by piece or as a whole](../line-simplification-gap/README.md) →
