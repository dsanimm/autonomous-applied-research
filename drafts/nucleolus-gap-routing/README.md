# The nucleolus gap in vehicle routing depends on tour capacity

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Question.** Ebert and Ellerbrock (arXiv:2511.11371, Section 5) ask whether the player-wise gap between the nucleolus N and the happy nucleolus N_h can be bounded for monotone subadditive cost games. N_h applies the same fairness rule as N, but shares only the largest total that no coalition rejects.

**Claim.** In general no. For vehicle routing games, where a coalition pays for its cheapest set of depot tours, the tour capacity Q decides. Write c(p) for player p's stand-alone cost.

1. *Q = 2, distances obeying the triangle inequality.* For every instance and player, N(p) and N_h(p) both lie between c(p)/2 and c(p). Hence each is at most twice the other (if c(p)>0), and they differ by at most c(p)/2. Both directions are attained (25 and 13 players).
2. *Every Q ≥ 3.* A tree-metric instance with 9Q+1 players has N(p)=0 and N_h(p)=c(p)>0. So no ratio bound exists, and the difference is the largest possible.
3. *Q = 2 without the triangle inequality.* The bound fails: a 40-player instance has N(p)=0 and N_h(p)=c(p)>0.

**Evidence.** Complete proofs. Linear programs reproduced the instances for Q = 2, 3, 4, 5; separate programs reproduced those for Q = 2, 3, 4. In 817 random capacity-2 games with at most 7 players, all shares lay within [c(p)/2, c(p)].

**Conditions.** The instances place several players at one location. With distinct nearby locations the ratio in 2 is still arbitrarily large, by the known continuity of the nucleolus, but N(p) need not be exactly 0. How often large gaps occur in practice was not studied. For Q ≥ 3, the smallest possible instance and the opposite ratio N/N_h were not analysed.

**Closest work.** The same paper gives one 9-player set-covering game with N_h(p)=1/2 > N(p)=7/15 and leaves bounds open. Blauth et al. (arXiv:2401.04040) introduced N_h. A limited search found no earlier bound; classical nucleolus papers were not read in full.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [all drafts](../README.md)

The [general draft](../nucleolus-gap/README.md) reaches the same general answer by another construction. Count the two as one result. The proof and checks were read only by sessions of one AI model family.
