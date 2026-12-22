[← All results](../../README.md#all-results) · Earth, sky and web

# Scoring rain forecasts

**A standard forecast score can fall as the comparison window widens, by up to one half when rain stays clear of the map edge.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **3.5 / 10** (GPT-6.3 Astra 3, Gemini Neon 4) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="A forecast can pass, fail and pass again as the window widens. Fractions Skill Score of the smallest square example, a 5×5 map with three rain cells per field"></picture>

## The question

The Fractions Skill Score rates rain forecasts by neighbourhood width. Users often take the first width that passes a threshold as the useful scale. Is that safe?

## The result

Not always. For square windows, with rain clear of the map edge, the score can fall by up to 1/2 from one odd width to the next, and never more. So a forecast can pass, fail and pass again. The smallest square map where this happens with equal numbers of rain cells is 5×5.

## Why it matters

Reporting only the first passing width can mislead, so wider windows are worth checking.

## Evidence

Proof of the limit and an exhaustive search for the smallest example.

## Limits

If windows are centred only inside the map and rain touches the edge, the score can fall further, by at least 0.572 in the worst case. It is rare in real rain: none in 1,031 equal-frequency comparisons, and 7 in 725 with fixed cut-offs. That the score can fall was already known. Only the exact limit and the smallest example are new.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [certs.json](certs.json), [heldout_results.json](heldout_results.json), [heldout_summary.json](heldout_summary.json) | Helper scripts and stored numbers used by the check |

To run the check: `python verify.py` in this folder. It passed on 22 December 2026 on exactly these files.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [False alarms when searching for periodic signals](../false-alarms-in-period-search/README.md) · [Wikipedia after editing stops](../wikipedia-after-write-stops/README.md) →
