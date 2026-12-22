[← All results](../../README.md#all-results) · Data systems and networks

# How many entries Maglev load balancers move

**A formula for the hidden churn when servers leave a Maglev hashing table.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.5 / 10** (GPT-6.3 Astra 4, Gemini Neon 5) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="The usual table-size rule does not keep Maglev's extra moves small. Extra entries moved between healthy servers, per entry that had to move, when one server is removed"></picture>

## The question

Maglev hashing spreads traffic over servers with a lookup table. When r of N servers are removed from a table of M entries, how many entries move between servers that are still healthy?

## The result

For independent, uniformly random preference lists and fixed N and r, the average number of extra moves approaches c·√M as the table grows. The constant c has a closed form and is close to 1.05·√r for many servers.

## Why it matters

In simulations, the usual rule of 100 table entries per server did not keep this churn small as the number of servers grew.

## Evidence

141.1 predicted against 144.2 ± 2.2 simulated. With Cilium's real hash, the formula was 0–7% low in five preset cases and 11% low in a sixth.

## Limits

It is not proved for Maglev's real lists, and it is noticeably off in some simulated settings.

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

← [Newest-first merging in log-structured databases](../newest-first-lsm-merging/README.md) · [Rebalancing storage after a failure](../storage-rebalancing-cost/README.md) →
