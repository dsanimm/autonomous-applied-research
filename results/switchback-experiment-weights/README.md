[← All results](../../README.md#all-results) · Statistics and AI evaluation

# Better weights for switchback experiments

**A 28% smaller worst-case squared error from the same experiment and the same data.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.5 / 10** (GPT-6.3 Astra 5, Gemini Neon 4) | GPT-6.3 Astra: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Same experiment, same data, 28% lower worst-case squared error. Leading constant of the worst-case mean squared error in a standard switchback experiment"></picture>

## The question

Switchback experiments switch one system between treatment and control over time. Can the standard estimate be improved without running a new experiment?

## The result

Yes. Reweighting by whether neighbouring blocks share the same arm keeps the estimate unbiased. For the standard randomised design and bounded outcomes, it cuts the leading constant of the worst-case mean squared error from 16 to 11.56.

## Why it matters

Only the analysis changes, so it can be applied to experiments that have already run.

## Evidence

Full proof. In hypothetical experiments without a treatment effect on three public time series, variance changed by −3% to −28% when effects carry over for 1–3 hours.

## Limits

With 6–8 hours of carryover the change ranged from −27% to +36%, so it can also make things worse in particular cases. A new design by Hu reaches about 10.84 but needs a new experiment. The general idea is credited to Karwa and Airoldi (2026). Standard errors are not covered.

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

← [Many quantile curves at once](../many-quantile-curves/README.md) · [K-fold prediction intervals](../k-fold-prediction-intervals/README.md) →
