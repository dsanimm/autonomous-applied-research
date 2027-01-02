# Seat orders for groups and their members

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

Seats go to groups (say regions) and, inside them, to members (say districts). We want one fixed order of handing out seats, so that nobody ever loses a seat when the house grows, and at every house size each region and each district has its share of the whole house rounded down or up.

What the paper shows:

- With two groups this can always be done.
- With three groups (seven members in all) or four groups (two members each) it can be impossible. That four pairs can fail was already reported by Fang (below); we add explicit examples and the three-group case. The smallest example we found has four groups with entitlements 17+1, 64+1, 75+1 and 160+1 out of 320; every order breaks the rule by 192 seats. A larger example is proved by a ten-row table.
- With four or more groups it is impossible for almost every choice of group shares, if each group also has a second member with the same, sufficiently small, share.
- There is always an order that keeps every group rounded correctly and every member less than one and a half seats from its exact share. This bound goes back to Tijdeman (1980); we give a strict version and a simple rule that reaches it. No guarantee below one and a quarter seats can cover all two-level cases, and Fang reports a very slightly larger lower limit. The true constant is not known.

This is about guarantees. In 145 randomly drawn cases, followed up to 300 or 600 seats, a perfect order was always found, usually by the paper's simple rule. That does not tell how often failures occur in practice. In the 320 example the forced miss is as small as a miss can be.

Earlier work:

- R. Tijdeman, "The chairman assignment problem" (1980), section 4, Theorem 3, already has the bound that grows by half a seat per level. We could not open the paper; this is cited from a second reader's report.
- Y. Fang, [Quota discrepancy in house-monotone apportionment with two-party alliances](https://zenodo.org/records/25825688) (31 December 2026), studies groups of exactly two members. It shows that four or more pairs can fail, that the best constant for pairs is above 5/4 + 2·10^(-9) and at most 4/3, and that one and a half seats is the best member bound when every pair is rounded correctly. What is added here: failure for almost every choice of group shares, larger forced misses for 4 to 51 groups, three groups with seven members, explicit small examples, and the positive result for two groups.

Not checked: Steiner and Yeomans (1996) on multi-level production sequencing and Balinski and Young's book were not read in full and may contain a similar example. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.

Files: `paper.tex` (statements and proofs), `verify.py` (about a minute, NumPy and SciPy; also runs four planted errors and fails if any goes unnoticed), `explore/` (search and simulation scripts behind the quoted numbers).
