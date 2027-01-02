# Seat orders for groups and their members

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

Seats go to groups (say regions) and, inside them, to members (say districts). We want one fixed order of handing out seats, so that nobody ever loses a seat when the house grows, and at every house size each region and each district has its share of the whole house rounded down or up.

What the paper shows:

- With two groups this can always be done.
- With three groups (seven members in all) or four groups (two members each) it can be impossible. The smallest example we found has four groups with entitlements 17+1, 64+1, 75+1 and 160+1 out of 320; every order breaks the rule by 192 seats. A larger example is proved by a ten-row table.
- With four or more groups it is impossible for almost every choice of group shares, if each group also has a second member with the same, sufficiently small, share.
- There is always an order that keeps every group rounded correctly and every member less than one and a half seats from its exact share. No guarantee below one and a quarter seats can cover all two-level cases. The true constant is not known.

This is about guarantees. In 145 random ordinary cases (up to 300 or 600 seats) a perfect order was always found, usually by the paper's simple rule. In the 320 example the forced miss is as small as a miss can be.

Not checked: Tijdeman's 1980 paper "The chairman assignment problem" could not be opened. Its abstract (seen in search-engine extracts) says it also treats unions that form federations, which appears to be the same hierarchical setting, so some of these results, most likely the one-and-a-half-seat bound, may already be there. Two older papers on multi-level production sequencing (Steiner and Yeomans 1996; Kubiak, Steiner and Yeomans 1997) and Balinski and Young's book could not be opened and may contain a similar example. No person has read the proofs.

Files: `paper.tex` (statements and proofs), `verify.py` (about a minute, NumPy and SciPy; also runs four planted errors and fails if any goes unnoticed), `explore/` (search and simulation scripts behind the quoted numbers).
