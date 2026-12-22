[← All results](../../README.md#all-results) · Statistics and AI evaluation

# Finite prediction intervals under a shifted input mix

**When prediction intervals must be infinite, and an assumption that avoids it.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **5.0 / 10** (GPT-6.3 Astra 5, Gemini Neon 5) | GPT-6.3 Astra: the main result holds | Passes, but needs public data not copied here |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="A limit on how error sizes differ cuts the data needed from thousands to 9 or 19. Fewest labelled rows for which finite prediction intervals are possible"></picture>

## The question

Prediction intervals calibrated on n labelled rows are often used on data with a different mix of inputs. The standard method then sometimes returns infinite intervals. When is that avoidable?

## The result

Let w be the known ratio of target to source density. With no known limit on the scale of the labels, finite intervals with miss rate α are possible exactly when V ≤ α. Here V = E[largest w among n+1 source rows]/(n+1), plus any target mass the source never covers.

Suppose the error sizes at every input lie, in distribution, between one common law and k times that law, with k known. Then V drops to 1/(n+1) under any shift.

## Why it matters

It tells practitioners whether more labels, or an assumption about error sizes, is the way out.

## Evidence

On five public datasets with 30 imposed shifts, the minimum number of labelled rows was 43 to 5,122 without a scale limit, and 9 or 19 with one. With an estimated factor, the target coverage was reached in 25 of 30 settings.

## Limits

The first part is a worst case and does not matter if label limits are known. The factor cannot be checked where labels are missing. One possibly overlapping paper (SSRN 6868419) could not be opened.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [ho_natural.json](ho_natural.json), [ho_nstar_a.json](ho_nstar_a.json), [ho_nstar_b.json](ho_nstar_b.json), [ho_tilt.json](ho_tilt.json), [lib.py](lib.py), [realism.json](realism.json), [realism.py](realism.py), [recheck.py](recheck.py) and 2 more | Helper scripts and stored numbers used by the check |

To run the check: `python verify.py` in this folder. The full run also needs five public datasets, which we do not republish. The script passed on 22 December 2026 with that data in place.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [What one run says about routing between two AI systems](../routing-between-two-ai-systems/README.md) · [Many quantile curves at once](../many-quantile-curves/README.md) →
