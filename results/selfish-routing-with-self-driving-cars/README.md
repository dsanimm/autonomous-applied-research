[← All results](../../README.md#all-results) · Economics, voting and transport

# Selfish routing with human and self-driving cars

**The exact worst-case price of everyone choosing their own route when car types need different road space.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **5.0 / 10** (GPT-6.3 Astra 5, Gemini Neon 5) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Selfish routing costs more when car types need different road space. Worst total delay when everyone takes their own fastest route, as a multiple of the best possible total delay"></picture>

## The question

When every driver takes their own fastest route, how much worse is total delay than the best possible, if self-driving cars need less road space?

## The result

Exact worst-case ratios when delay grows linearly with traffic, where k is the largest ratio of road space between the two car types:

- **Either type may need more space, depending on the road:** 4/(4−k) up to k = 2, then k.
- **Self-driving cars never need more space:** an explicit formula, giving 1.61, 1.86 and 2.11 at k = 2, 3 and 4, and growing like k^(2/3).
- **The same ratio k on every road:** 1 + k/(2√k + 1).

## Why it matters

It closes gaps left open in earlier work on mixed traffic. At most three parallel roads are enough to reach each value.

## Evidence

Full proof, exact examples, and 4.3 million random roads without a violation.

## Limits

The second and third formulas assume self-driving cars keep short gaps behind any vehicle. If they do so only behind each other, those two fail in general. Perakis (2007) has a formula of the same shape for a different quantity.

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

← [Sample size for average precision](../average-precision-sample-size/README.md) · [Selling several items to one buyer](../selling-several-items/README.md) →
