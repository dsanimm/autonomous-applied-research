[← All results](../../README.md#all-results) · Statistics and AI evaluation

# Many quantile curves at once

**Hundreds of exact quantile curves computed together, 17 times faster than one by one in our test.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **5.0 / 10** (GPT-6.3 Astra 5, Gemini Neon 5) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="999 quantile curves in under a second. Time to fit all curves exactly on 100,000 observations"></picture>

## The question

A quantile curve shows, for example, the 90th percentile of an outcome as one variable rises. If the curves may never fall, how cheaply can you compute many of them exactly?

## The result

All K curves on N observations take O(N log N log² K) time, instead of K separate fits. They are returned as a compact list of rectangles. The obvious shortcut, skipping points where two curves agree, can save nothing.

## Why it matters

Full predictive distributions of this kind become practical on large data.

## Evidence

Full proof, and exact agreement on 5,000 small cases. With 100,000 observations and 999 curves it took 0.72 seconds, against 12.5 for separate fits and 5.6 for a sweep over thresholds. Predictions written down beforehand for six held-out datasets all held.

## Limits

There is no speed gain at 9 curves, and only 1.5 to 2 times at 31. Known techniques already answer single queries quickly, though they do not list the curves. The search for earlier versions was limited.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [files_matplotlib.csv](files_matplotlib.csv), [files_numpy.csv](files_numpy.csv), [files_pandas.csv](files_pandas.csv), [files_scipy.csv](files_scipy.csv), [files_sklearn.csv](files_sklearn.csv), [files_statsmodels.csv](files_statsmodels.csv), [files_sympy.csv](files_sympy.csv), [qpath.py](qpath.py) | Helper scripts and stored numbers used by the check |

To run the check: `python verify.py` in this folder. It passed on 22 December 2026 on exactly these files.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [Finite prediction intervals under a shifted input mix](../prediction-intervals-under-shift/README.md) · [Better weights for switchback experiments](../switchback-experiment-weights/README.md) →
