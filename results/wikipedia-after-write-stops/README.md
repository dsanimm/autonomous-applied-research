[← All results](../../README.md#all-results) · Earth, sky and web

# Wikipedia after editing stops

**After 15 planned stops, editing did not bounce back. It ran 14–20% below normal for ten minutes.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **3.5 / 10** (GPT-6.3 Astra 3, Gemini Neon 4) | GPT-6.2 Sol: the main result holds | Passes, but needs public data not copied here |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Wikipedia did not catch up after planned editing stops. Editing activity in the first 10 minutes after editing resumes, compared with normal"></picture>

## The question

Wikimedia sometimes stops all editing for a few minutes. Do editors catch up afterwards?

## The result

No rebound was seen. Activity counts the non-bot accounts that edit in each minute. Over 15 stops, activity in the next 10 minutes ran about 14% below normal on English Wikipedia and 20% below on five others together.

## Why it matters

Planners should not count on a burst of catch-up editing right after a stop.

## Evidence

Activity was below the baseline on all 15 dates in both groups. Nine alternative analyses give similar sizes.

## Limits

The data cannot show whether blocked edits were saved later, or why activity stays low. The first registered test failed on one of its two parts, and the measure was changed afterwards. This is a measurement, not a theorem.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [bzrange.py](bzrange.py), [est.py](est.py), [events.py](events.py), [fetch.py](fetch.py), [final.py](final.py), [final2.py](final2.py), [inject.py](inject.py), [pend.py](pend.py) and 3 more | Helper scripts and stored numbers used by the check |

This is a measurement, so there is no proof. [results.txt](results.txt) holds the raw output and [prereg.md](prereg.md) the predictions made beforehand.

To run the check: `python verify.py` in this folder. The full run also needs the edit times extracted from Wikimedia's public dumps, which we do not republish. The script passed on 22 December 2026 with that data in place.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [Scoring rain forecasts](../rain-forecast-score-drops/README.md)
