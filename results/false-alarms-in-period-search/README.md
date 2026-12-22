[← All results](../../README.md#all-results) · Earth, sky and web

# False alarms when searching for periodic signals

**A standard formula that was thought to be cautious can underestimate the false-alarm rate.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.0 / 10** (GPT-6.3 Astra 4, Gemini Neon 4) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="One late observation can break a standard false-alarm limit. Chance that pure noise is reported as a periodic signal, when the formula promises at most 1 in 1,000"></picture>

## The question

Astronomers use Baluev's formula, available in Astropy, to judge whether a periodic signal could be noise. Is it always a safe upper limit?

## The result

No. For some observing times the true false-alarm rate can exceed the formula by a factor of at least 2.19 (at threshold z = 8).

## Why it matters

Schedules with one isolated late observation deserve a simulation instead of the formula.

## Evidence

Proof, plus simulation. With 99 observations in a month and one ten years later, the rate was 0.0013 where the formula says 0.001.

## Limits

This needs a fine frequency search. On Astropy's default grid the formula was safe there. It is also rare in practice, flagged in 2 to 4 of 300 real HARPS targets. Four of five advance predictions failed wholly or partly.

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

← [The flattest map of the contiguous US](../flattest-map-of-the-us/README.md) · [Scoring rain forecasts](../rain-forecast-score-drops/README.md) →
