[← All results](../../README.md#all-results) · Earth, sky and web

# The flattest map of the contiguous US

**No map can keep scale constant within 0.60%, and one now comes within 0.715%.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.0 / 10** (GPT-6.3 Astra 4, Gemini Neon 4) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="How flat can a map of the contiguous US be?. Spread between the largest and smallest scale anywhere on the map. Zero would be a perfect map"></picture>

## The question

Every flat map distorts distances. How close to constant scale can a map of the 48 contiguous states be?

## The result

The smallest possible ratio between largest and smallest scale lies between **1.0060 and 1.00715**. The usual Albers map gives 1.0288. One explicit polynomial formula stays below 1.010.

## Why it matters

It pins down, almost exactly, how good any map of this region could ever be.

## Evidence

Computer-assisted proof in double precision with safety margins. The map tables are included, with the US Census Bureau's public outline they are based on.

## Limits

Petrunin (2026) had already said, without a published solution, that a map of about 1.01 exists. Maps that cut the mainland into pieces are not covered. Spherical Earth, with the 1:5,000,000 Census outline. Finer coastlines would need a refit of the tabulated map.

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

← [Simplifying lines piece by piece or as a whole](../line-simplification-gap/README.md) · [False alarms when searching for periodic signals](../false-alarms-in-period-search/README.md) →
