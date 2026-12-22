[← All results](../../README.md#all-results) · Economics, voting and transport

# Planning transit lines on tree networks

**Choosing lines and frequencies at least cost is efficiently solvable on trees when any path may be a line and lines have no fixed cost.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.0 / 10** (GPT-6.3 Astra 4, Gemini Neon 4) | Gemini Helium: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Planning transit lines on a tree network is an efficiently solvable problem. Choose lines and how often each runs, so that every track gets enough service at least cost"></picture>

## The question

A transit planner chooses lines and how often each runs, so that every track gets service within given limits. How hard is it to find the cheapest plan?

## The result

On tree networks, with no fixed cost per line, an optimal plan can be found in polynomial time, even when the frequency limits are huge numbers.

## Why it matters

This was listed as open in 2022.

## Evidence

Full proof. The code matched an exact solver on 540 random trees.

## Limits

No practical speed is claimed. With a prescribed list of lines, or with a fixed cost per line, the problem is known to be hard. A second part, about general networks, turned out to follow from a known theorem and is credited.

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

← [Nested committees that are all fair](../nested-fair-committees/README.md) · [Lens distortion is a gradient](../lens-distortion-is-a-gradient/README.md) →
