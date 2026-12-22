[← All results](../../README.md#all-results) · Economics, voting and transport

# Nested committees that are all fair

**One ranked shortlist can be fair at every length from 1 to 7.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.5 / 10** (GPT-6.3 Astra 5, Gemini Neon 4) | GPT-6.3 Astra: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="One ranked shortlist, fair at every length up to seven. Start from a 7-seat committee that no single swap improves, then repeatedly drop the member who matters least"></picture>

## The question

In approval voting, can the committee of each size contain the one before it while all of them stay fair?

## The result

Yes for sizes 1 to 7. Take a 7-seat committee whose proportional score no single swap improves, then repeatedly drop the member who matters least. Every size is in the core, a very strong fairness condition.

## Why it matters

A textbook by Lackner and Skowron calls the general version the main open question about such rules. Anyone who needs one ranked shortlist of up to seven can now guarantee fairness at every length.

## Evidence

Computer-assisted proof with 1,525 exact certificates. The worst case reaches 428/429 of a violation.

## Limits

The general question for all sizes is open, and starting the rule at 8 seats fails.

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

← [Dividing a budget from a small poll](../budget-from-a-small-poll/README.md) · [Planning transit lines on tree networks](../transit-line-planning-on-trees/README.md) →
