# The best order for pairwise group tests

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Setting.** N independent units with known defect probabilities p_i are classified by error-free pools. In a nested procedure, while some set of two or more units is known to contain a defect, the next pool is a nonempty proper part of that set. If this pool is positive, it becomes the set to search, and the rest of the old set goes back to the untested units. If it is negative, its units are good and the search continues in the rest of the set. A set narrowed down to one unit is defective and needs no test. When there is no such set, any nonempty pool of unclassified units may be tested. Order is free and may adapt.

**Result.** Let all p_i lie strictly between 1-1/√2 and (3-√5)/2 (0.293 to 0.382).

1. Every optimal nested procedure (fewest expected tests) pools units in pairs until at most one is left, testing the less risky unit of a positive pair first (either one if they are equally risky).
2. Optimal order: set the riskiest unit aside. While at least two others remain, pair the safest of them with the riskiest of them. When one other remains, pair it with the set-aside unit, testing the safer of the two first if the pair is positive. If only the set-aside unit remains, test it alone. For distinct p_i and N≥3, the optimal first pairs are exactly the second-riskiest unit with any of the ⌊N/2⌋ safest.
3. For distinct p_i, a list fixed in advance (survivors return to the front) can be optimal if N≤6, never if N≥7.

At the endpoints the rule in 2 stays optimal, perhaps nonuniquely. All parts hold more widely: with q=1-p, enough is that the two largest q have product below 1/2 and that q'(1+q'')>1 for the two smallest, q'≥q'' (not necessary).

**Evidence.** Written proof, not checked by a proof assistant. Exact dynamic programming over nested procedures agreed on 462 random instances, N≤8 (12 with N≥7).

**Prior work.** Yao and Hwang (1990) settled equal risks. Malinovsky (2020) conjectured pairwise testing in the best order; the closest work, Malinovsky and Skorniakov (arXiv:2506.15797, 2025), proved only the increasing-risk order. A Lean file on siphoxhealth.com (November 2026) already refuted the fixed-list reading with one seven-unit example; its page mentions an unstated, unproved replacement rule, possibly ours. The same example is on Zenodo (24582031) and aiXiv (2611.03241). What we claim as our contribution is the proof that the adaptive order is optimal, the complete list of optimal first pairs for distinct risks, and the fact that, for distinct risks, a fixed list can be optimal up to N=6 and never from N=7 on. Whether someone had any of this earlier is unresolved.

**Limits.** Gains are small: on average 0.2–0.7% over increasing-risk order (uniform random p_i, N from 4 to 400); over the best fixed list, 0.004% in one seven-unit example and 0.03% in the siphoxhealth.com example. Non-nested procedures can do better.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

The seven-unit example where reordering beats every fixed list was already public (siphoxhealth.com, Zenodo and aiXiv, November 2026). We could not find the text of the replacement rule on siphoxhealth.com. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
