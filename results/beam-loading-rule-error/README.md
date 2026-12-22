[← All results](../../README.md#all-results) · Engineering and imaging

# How wrong the two-span beam rule can be

**The exact worst error of a simplified loading rule found in building codes.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.0 / 10** (GPT-6.3 Astra 4, Gemini Neon 4) | Gemini Helium: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="How wrong the two-span loading rule can be. Largest true support moment divided by the value from loading only the two adjacent spans"></picture>

## The question

Some building codes, such as ACI 318-14 and EN 1993-1-1:2005, allow engineers to load only the two spans next to a support when looking for the largest support moment. How far off can that be?

## The result

The true worst support moment can be larger by an exact factor: 1.09, 1.24, 1.47 and 2.20 when the longest span is 1, 1.5, 2 and 3 times the shortest. Also loading the third span out on each side, while leaving the second one empty, cuts the excess to 1.6–8.6% for ratios of 1.5 to 3.

## Why it matters

It gives a precise limit for a rule used in everyday design, and a cheap correction.

## Evidence

Written proof, and 60,000 random beams with none above either bound.

## Limits

For a beam's single largest moment the excess in a search was at most about 11%, so many uniform beams are much less affected. Column stiffness, varying sections and unequal loads are excluded. Older textbooks were not searched. According to the outside check, the 2022 edition of the European standard no longer contains this rule. This is research, not design advice.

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

← [Merging estimates with unknown correlation](../fusing-unknown-correlations/README.md) · [A greedy rule for bounding-box hierarchies](../bounding-box-greedy-rule/README.md) →
