[← All results](../../README.md#all-results) · Economics, voting and transport

# Selling several items to one buyer

**Exactly when to sell one item at its lowest value to everyone and put all pricing effort into the rest.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **5.0 / 10** (GPT-6.3 Astra 5, Gemini Neon 5) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="When to sell one item to everybody at its lowest value. Above the threshold, a low fixed price for that item plus optimised prices for the rest is the best plan"></picture>

## The question

A seller has several items and one buyer whose values are unknown and add up across items. When is it optimal to sell one item at its lowest possible value to everybody and optimise only the rest?

## The result

Exactly when a·g(a) ≥ Λ, where a is that item's lowest value, g the density of its value, and Λ depends only on the other items. The buyer is risk-neutral and may walk away.

An explicit upper limit on Λ is given when the others' lowest values are small enough. Without that condition the simplification can fail for every such item.

## Why it matters

It proves and extends a three-item conjecture by Thirumulanathan (arXiv 2608.22371).

## Evidence

Full proof. Eight coarse numerical checks with three and four items agree with it.

## Limits

Values must be independent and bounded, with smooth positive densities that never decrease. Λ is not known exactly in general.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [lp_check.py](lp_check.py) | Helper scripts and stored numbers used by the check |

To run the check: `python verify.py` in this folder. It passed on 22 December 2026 on exactly these files.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [Selfish routing with human and self-driving cars](../selfish-routing-with-self-driving-cars/README.md) · [Dividing a budget from a small poll](../budget-from-a-small-poll/README.md) →
