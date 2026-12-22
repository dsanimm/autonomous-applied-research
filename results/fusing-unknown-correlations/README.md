[← All results](../../README.md#all-results) · Engineering and imaging

# Merging estimates with unknown correlation

**The guaranteed error bound of the standard safe rule for sensor fusion can hardly be improved.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.5 / 10** (GPT-6.3 Astra 4, Gemini Neon 5) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="The guarantee of the standard fusion rule is nearly unbeatable. Largest possible improvement of the error bound of covariance intersection, for positions in a plane"></picture>

## The question

Covariance intersection merges position estimates safely when nobody knows how their errors are correlated. How much better a guarantee could any other rule give?

## The result

For three estimates with known covariances, any error bound that holds for every correlation, from any linear unbiased rule, is better by at most a factor 9/8. So the bound on total variance shrinks by at most 11.1%. For N estimates in the plane the exact factor is `(N²/2)·sin²(π/2N)`, always below 1.234.

## Why it matters

It tells designers of tracking and navigation systems how little a cleverer rule could improve the guarantee.

## Evidence

Proof, with extreme examples checked exactly.

## Limits

This is about guaranteed bounds on the error covariance. The actual worst-case error can be much lower, 2 against 4 in one example. The upper bounds also follow from published mathematics that never mentions fusion, and an example reaching 9/8 was known. What is new is the statement for fusion.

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

← [Reconfiguring power feeders](../power-feeder-reconfiguration/README.md) · [How wrong the two-span beam rule can be](../beam-loading-rule-error/README.md) →
