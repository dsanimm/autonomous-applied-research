[← All results](../../README.md#all-results) · Earth, sky and web

# Simplifying lines piece by piece or as a whole

**Local simplification can keep almost every point when three would do.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.5 / 10** (GPT-6.3 Astra 5, Gemini Neon 4) | Gemini Helium: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Checking a line piece by piece can keep almost every point. The same line simplified in two ways at the same error limit"></picture>

## The question

Map software simplifies lines by dropping points. Local methods check each new edge, global methods check the whole line. Both keep some of the original points, always including the two ends, and measure the error by the Fréchet distance. Do the two give similar results for well-behaved lines?

## The result

Not always. Even for lines that never crowd any area, the global optimum can have 3 points while the local one keeps all but two.

Two helpful facts also hold. If every edge of the line is longer than twice the allowed error, every global answer is already local. Allowing twice the error gives a local version with at most 2k−1 edges, where k is the global optimum.

## Why it matters

It answers a question by Abdullahad and Storandt (2026) and gives safe conditions for using the faster local check.

## Evidence

Full proof, with integer checks for up to 65 points and 12,000 random lines.

## Limits

The example family is artificial, and more tightly limited lines are not settled. The large gap itself was known for other lines.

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

← [A greedy rule for bounding-box hierarchies](../bounding-box-greedy-rule/README.md) · [The flattest map of the contiguous US](../flattest-map-of-the-us/README.md) →
