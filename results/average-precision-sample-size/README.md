[← All results](../../README.md#all-results) · Statistics and AI evaluation

# Sample size for average precision

**If precision never rises with recall, fewer labelled positives are enough.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **3.0 / 10** (GPT-6.3 Astra 3, Gemini Neon 3) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Fewer labelled positives are enough to estimate average precision. Positives needed for a margin of ±0.05 with 95% confidence, in the worst case"></picture>

## The question

Average precision (AP) summarises how well a classifier ranks. How many labelled positives are needed to estimate it to a given margin, whatever the classifier?

## The result

If precision never rises as recall grows, the worst-case constant is exactly 3/8 instead of about 0.3874. For AP of at least 1/4 there is also a formula that depends on AP, exact up to 5/6.

## Why it matters

For a margin of ±0.05 this means 577 expected positives instead of 596, or 263 instead of 367 when AP is at least 0.9.

## Evidence

Proof by hand with the identities checked exactly. Twelve classifiers on four public datasets stayed below the bound.

## Limits

Large samples only, and the assumption cannot be confirmed before data exist. The variance formula is Jiang's, and the general constant was proved by Bushko a few days earlier.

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

← [K-fold prediction intervals](../k-fold-prediction-intervals/README.md) · [Selfish routing with human and self-driving cars](../selfish-routing-with-self-driving-cars/README.md) →
