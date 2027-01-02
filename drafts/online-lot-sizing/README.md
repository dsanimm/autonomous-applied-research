# A lower bound for online ordering with early and late delivery

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

A planner receives requests over time, each with a due date. Every shipment has a fixed cost. Goods sent early cost storage, goods sent late cost a penalty. The planner does not know future requests. How much more than a planner with perfect foresight must such a planner pay in the worst case?

**Result.** No deterministic rule can guarantee less than 1 + 2cos(2π/7) ≈ 2.2469 times the best cost in hindsight. The best lower bound we found in print is 2, and the best known rule guarantees about 2.618. The result already holds when storage and lateness cost a fixed positive amount per unit and day, equal for all requests. If storage is free, or if lateness is forbidden, rules with a guarantee of 2 exist.

**What it does not say.** The bad cases need very large batches and time scales that shrink extremely fast. In a small simulation of ordinary demand, simple rules cost 10 to 34% more than the optimum. Nothing here is a reason to change a rule that works in practice. Rules that use randomness are not covered, and the true value is unknown. In the whole-time-step model where the 2.618 rule is proved, with no limit on the order cost, it lies between 2.2469 and 2.618.

**Files.**
- `paper.tex`: statement, full proof, example, related work, limits.
- `verify.py`: run `python -B verify.py` (about a minute, needs NumPy). It checks the algebra exactly and plays the bad cases in exact arithmetic in about 2,000 games. It also changes the constant on purpose and confirms that the check then fails; `--claim 2.2361` shows this with a nonzero exit code.

**Least certain.** An earlier single-item bound above 2 could exist that the searches missed. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
