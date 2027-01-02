# Sharing seats: when can "stay within the quota" and "no population paradox" both hold?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

A house has a fixed number of seats, shared among states (or party groups) in proportion to size. Two promises sound reasonable. *Quota*: each state gets its exact share rounded down or up. *No paradox*: a state that did not shrink never loses a seat while one that did not grow gains.

`paper.tex` shows for which numbers of states and seats one fixed rule can keep both promises for all possible sizes:

| states | 1 to 3 | 4 | 5 | 6 | 7 or more |
|---|---|---|---|---|---|
| largest house | any | 6 | 4 | 3 | 2 |

If every state must get a seat (and quota is asked only where every exact share is at least one seat), four states can have up to 14 seats. The paper gives the limit for other numbers of states too, except that with five states the houses of 12 and 13 seats are undecided.

**What was known.** Balinski and Young (1980 working paper, Theorem 6.1) proved impossibility for 4 or more states once there are at least 3 more seats than states, for rules that treat states alike and depend only on proportions. For four states and no guaranteed seat, the 7-seat impossibility is therefore old under those assumptions. Without those assumptions, a public post ([AFTD platform, OP-69](https://rainwangphy.github.io/aftd-platform/blog/2026-10-03-op-69/), 3 October 2026) already proves the impossibility for four states at 8 seats, with 12 examples and a computer-verified (Lean) proof. G. A. Mack (12 October 2026, github.com/GabeeeM/apportionment-4-states) then proved it at 24 seats and reported 23 by computer search. Added here: one proof for every house of 7 or more seats, including 7 itself, rules for the smaller houses, lower limits for five or more states than in the 1980 theorem, and the version with a guaranteed seat. Their later book was not opened and may contain more.

**How much it matters.** Little in an ordinary case: with random shares, the common Webster rule broke quota in 0.14% to 0.92% of cases in the small houses tried. It matters to anyone writing a rule that promises both properties always.

**How sure.** For five or more states the proof is half a page and small cases were also checked by exhaustive search. For four states the proof is long. Exhaustive search confirms it only at 12 seats and, with every share at least one, at 40 seats; not at the limits 7 and 15.

A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.

**Check.** `python -B verify.py` (NumPy and SciPy, under a minute) should end with `ALL PASS`. `--plant a` and `--plant b` each alter a main statement and must fail. `--effect` reprints the frequencies.
