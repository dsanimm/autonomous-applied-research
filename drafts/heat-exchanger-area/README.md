# How wrong can the Bath area target be?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Worst-case error of the Bath area target**

r is the largest film coefficient divided by the smallest. L is the overall temperature range (hottest hot minus coldest cold, utilities included) divided by the smallest vertical temperature difference, assumed positive. "Minimum" means least total area of single-pass counter-current matches with constant coefficients and heat capacities and no limit on matches or approach.

Proved (`proof.md`):
1. Bath/minimum never exceeds r, the best bound depending on r alone.
2. Bath/minimum never exceeds G = (r+1)L/(2L+r−1) if L ≤ r, or r(L+1)/(L+2r−1) if L ≥ r. For every r and L, explicit three-hot, three-cold sets with exactly that r and L come within 5% (L ≤ r) or 15% (L ≥ r) of G. The exact maximum is open.
3. At L = 30, an error below 10% is guaranteed for r up to 1.107 and can fail above 1.122.

The near-extreme sets need approaches slightly below the smallest vertical difference. If that is forbidden, only the upper bounds are proved.

Computed, for contrived sets of nearly isothermal streams at L = 380/10.75 ≈ 35.35: ratios of at least 5.7 at r = 10, 2.25 at r = 3 and 1.59 at r = 2. These examples say nothing about how common large errors are.

**Closest earlier work.** Colberg's thesis (Caltech, 1989) says vertical matching "may overestimate the area target". Its Example 2.1 (r = 10) reports 295.6 against 258.8 m², 14% too high. From my reading of its poorly scanned table I get a Bath area of 295.7 m² and a minimum between 238.3 and 259.3 m², which agrees with the printed values but does not fix the minimum. Example 2.3, with coefficients spread about 70-fold, is 30.8% too high. [Linnhoff and Ahmad (1990, Part 1)](https://www.ou.edu/class/che-design/che5480-13/Cost%20Optimal%20HENS-1-%20Minimum%20Energy%20and%20Capital%28Linnhoff%20and%20Ahmad%29-90.pdf) already show a four-stream case with r = 10 where the vertical design needs 1616 m² and a criss-crossed one 1250 m², 29% more. After their eq. 8 they say the error is "usually less than 10%". That describes typical cases; the bounds here are guarantees for every case, so the two do not conflict. With 0.2 changed to 0.21 in Colberg's example (r ≈ 9.52), I still find an error of at least 13%, so r below ten does not guarantee 10%.

A keyword search of Colberg's thesis found no worst-case bound, and the GPT reviewer named below found none in the literature either; the bounds are the addition. It also reports that Jeżowski and Jeżowska ([paper](https://www.chempap.org/file_access.php?file=566a362.pdf)) warn about area targets computed interval by interval; I have not read it. Ahmad's thesis, Part 2 of Linnhoff and Ahmad's paper and the Colberg–Morari paper were not read in full.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Older process-engineering books and theses were not searched. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
