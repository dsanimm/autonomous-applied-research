# How wrong can the Bath area target be?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Worst-case error of the Bath area target**

r is the largest film coefficient divided by the smallest. L is the overall temperature range (hottest hot minus coldest cold, utilities included) divided by the smallest vertical temperature difference, assumed positive. "Minimum" means least total area of single-pass counter-current matches with constant coefficients and heat capacities and no limit on matches or approach.

Proved (`proof.md`):
1. Bath/minimum never exceeds r, the best bound depending on r alone.
2. Bath/minimum never exceeds G = (r+1)L/(2L+r−1) if L ≤ r, or r(L+1)/(L+2r−1) if L ≥ r. Explicit three-hot, three-cold sets approach limits within 5% (L ≤ r) or 15% (L ≥ r) of G. The exact maximum is open.
3. At L = 30, an error below 10% is guaranteed for r up to 1.107 and can fail above 1.122.

The near-extreme sets need approaches slightly below the smallest vertical difference. If that is forbidden, only the upper bounds are proved.

Computed, for contrived sets of nearly isothermal streams at L = 35: ratios of at least 5.7 at r = 10, 2.25 at r = 3 and 1.59 at r = 2.

Errors this large were untypical in 240 random three-by-three sets, chosen after the theory: 7 certainly exceeded 10%; some were undecided.

**Closest earlier work.** Colberg's thesis (Caltech, 1989) says vertical matching "may overestimate the area target". Its Example 2.1 (r = 10) reports 295.6 against 258.8 m², 14% too high; I reproduced this from a poorly scanned table. Example 2.3, with coefficients spread about 70-fold, is 30.8% too high. So published examples already exceed the 10% a textbook-based slide deck gives for coefficients varying under one order of magnitude; with 0.2 changed to 0.21 (r = 9.5), I still find at least 13%. A keyword search found no worst-case bound there; the bounds are the addition. Ahmad's thesis and the Ahmad, Colberg–Morari and Jezowski papers were not read in full.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Older process-engineering books and theses were not searched. The proof and checks were read only by sessions of one AI model family.
