[← All results](../../README.md#all-results) · Engineering and imaging

# Reconfiguring power feeders

**A classic rule for cutting line losses has no constant worst-case guarantee.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.5 / 10** (GPT-6.3 Astra 5, Gemini Neon 4) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="A classic power-feeder rule can lose almost k times the minimum. Worst-case energy loss of the rule, as a multiple of the best network with the same loads"></picture>

## The question

To reduce losses in a power network, a classic rule closes all lines and then repeatedly opens the one with least current among those that can be opened without splitting the network. How bad can its result be?

## The result

Its loss can be nearly k times the best possible, where k is the number of independent loops. So there is no constant guarantee. It is never worse than 2^k times.

## Why it matters

Engineers who use this rule cannot cite a constant loss factor for it. It answers part of a question from Gupta and co-authors (2022).

## Evidence

Proof, with exact checks up to 12 loops.

## Limits

The gap between k and 2^k is open. The bad networks are built for the purpose: on the public 33-bus test feeder the rule is optimal. Load currents are treated as fixed.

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

← [Lens distortion is a gradient](../lens-distortion-is-a-gradient/README.md) · [Merging estimates with unknown correlation](../fusing-unknown-correlations/README.md) →
