[← All results](../../README.md#all-results) · Scheduling and operations

# A gap in optimal inventory ordering

**The best policy can order at stock levels 1 and 3 but not at 2, even when demand looks the same every period.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **3.5 / 10** (GPT-6.3 Astra 4, Gemini Neon 3) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Order at 1 unit, wait at 2, order again at 3. Best decision for each stock level, with three periods left and the same demand distribution every period"></picture>

## The question

With a limited order size and a fixed cost per order, do the stock levels at which ordering is best always form one unbroken range?

## The result

No. It can fail with only three periods, even when demand has the same distribution in each of them. With one or two periods the range is always unbroken, under standard conditions on the costs.

## Why it matters

Algorithms that assume one ordering range are not exact, even in this simple setting.

## Evidence

Exact counterexamples for 3 to 24 periods and several longer horizons, and a proof for one and two periods.

## Limits

The loss from assuming one range is small: at least 0.24% to 0.76% in three examples, with no upper limit known. Two older papers (Chan and Song 2003, Hu and Hu 1991) could not be read in full and might contain the second part.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [instances.json](instances.json) | Helper scripts and stored numbers used by the check |

To run the check: `python verify.py` in this folder. It passed on 22 December 2026 on exactly these files.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [A sharp overload point for rate-monotonic scheduling](../rate-monotonic-threshold/README.md) · [What one run says about routing between two AI systems](../routing-between-two-ai-systems/README.md) →
