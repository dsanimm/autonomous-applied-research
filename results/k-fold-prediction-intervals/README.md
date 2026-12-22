[← All results](../../README.md#all-results) · Statistics and AI evaluation

# K-fold prediction intervals

**For any fixed number of folds, the worst miss rate is strictly below the long-known limit of twice the target.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.5 / 10** (GPT-6.3 Astra 5, Gemini Neon 4) | Gemini Neon: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="K-fold prediction intervals miss less than twice the target in large samples. Worst miss rate for large samples, as a multiple of the chosen level α"></picture>

## The question

CV+ and cross-conformal prediction intervals were known to miss at most about 2α of the time. Is the true limit strictly smaller for a fixed number of folds?

## The result

Yes. For independent data from one source, K ≥ 3 equal folds, a fitting method that ignores the order of the data, and α below 1/2, the large-sample limit is at most `(2 − 1/(18K²))·α`. For 3 and 5 folds the factor is at most 1.8747 and 1.9742.

## Why it matters

It answers a question posed in October 2026 by Athikam and co-authors.

## Evidence

A short hand proof for the general bound, and integer-checked certificates for the two constants.

## Limits

The gain is small, only 1.9995α for 10 folds. At α = 0.1 and 3 folds, the finite-sample bound helps only beyond about 114,000 points per fold. The exact limit is unknown.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [cv_certificates.json](cv_certificates.json) | Helper scripts and stored numbers used by the check |

To run the check: `python verify.py` in this folder. It passed on 22 December 2026 on exactly these files.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [Better weights for switchback experiments](../switchback-experiment-weights/README.md) · [Sample size for average precision](../average-precision-sample-size/README.md) →
