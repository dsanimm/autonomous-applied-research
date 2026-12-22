[← All results](../../README.md#all-results) · Data systems and networks

# Newest-first merging in log-structured databases

**When data shrink, the best newest-first merge schedule costs at most twice the best schedule overall, and sometimes that much.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.5 / 10** (GPT-6.3 Astra 5, Gemini Neon 4) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Newest-first merging can cost twice the best schedule, and need not cost more. Cost of the best newest-first schedule divided by the best possible cost, in the worst family for two files"></picture>

## The question

Many databases store data in sorted files and merge them over time. Merging only the newest files is optimal when data never shrink. Is it still optimal with overwrites, deletes and expiry?

## The result

No. The best newest-first schedule can cost up to twice the best schedule overall, and never more. For a limit of K ≥ 2 files, 2 is the exact worst case. For the other common cost measure, with no empty batches, the constant lies between 4/3 and 2.

## Why it matters

It answers a question left open by the authors who proved the original optimality.

## Evidence

Full proof. In 1,326 small random cases the largest ratio was 1.5.

## Limits

This is a worst case in a model where the whole workload is known in advance, not a measurement of real databases.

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

← [Merging quantile summaries](../merging-quantile-summaries/README.md) · [How many entries Maglev load balancers move](../maglev-load-balancer-moves/README.md) →
