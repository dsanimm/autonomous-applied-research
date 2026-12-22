[← All results](../../README.md#all-results) · Economics, voting and transport

# Dividing a budget from a small poll

**A budget based on a few hundred random voters comes with a proven limit on how much better any fixed alternative could be on average.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **5.0 / 10** (GPT-6.3 Astra 5, Gemini Neon 5) | Gemini Neon: the main result holds | Passes, but needs public data not copied here |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="A few hundred voters already give a useful fairness guarantee. How much better any fixed alternative budget can be for the voters, on average, than the one the poll produces"></picture>

## The question

If only n random voters are polled on dividing a budget among d options, how fair can the result be for the whole population?

## The result

Maximise the sum of log utilities plus λ times the sum of log budget shares, with λ = √((n+1)/(d−1)). Utilities are linear and never negative. Against any alternative fixed beforehand, the expected ratio of its utility to ours is at most `(1 + √((d−1)/(n+1)))²`.

A separate guarantee covers groups. With enough voters and another λ, it is very likely that no group of any size can improve things for all its members by more than a small factor using its share of the budget. Every polling rule faces a limit of the same kind.

## Why it matters

It turns a small poll into a guarantee for people who were never asked.

## Evidence

Full proofs. On 352 French approval ballots (d = 16, n = 400) the largest average ratio was 1.154, against a bound of 1.424.

## Limits

The upper and lower limits differ by a factor of about d. The group guarantee needs far more voters: a factor of 1.57 at d = 10 and n = 10,000. Voters must be sampled independently and answer truthfully.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [nash.py](nash.py) | Helper scripts and stored numbers used by the check |

To run the check: `python verify.py` in this folder. The full run also needs the French approval ballots from PrefLib (`french1.cat`), which we do not republish. The script passed on 22 December 2026 with that data in place.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [Selling several items to one buyer](../selling-several-items/README.md) · [Nested committees that are all fair](../nested-fair-committees/README.md) →
