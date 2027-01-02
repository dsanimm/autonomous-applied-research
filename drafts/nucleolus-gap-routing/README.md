# The nucleolus gap in vehicle routing depends on tour capacity

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Question.** Ebert and Ellerbrock (arXiv:2511.11371, Section 5) ask whether the player-wise gap between the nucleolus N and the happy nucleolus N_h can be bounded for monotone subadditive cost games. N_h applies the same fairness rule as N, but shares only the largest total that no coalition rejects.

**Claim.** In general no. For vehicle routing games, where a coalition pays for its cheapest set of depot tours, the tour capacity Q decides. Distances are symmetric, tours are unlimited in number, and any Q players may share one. Write c(p) for player p's stand-alone cost.

1. *Q = 2, distances obeying the triangle inequality.* For every instance and player, N(p) and N_h(p) both lie between c(p)/2 and c(p). Hence each is at most twice the other (if c(p)>0), and they differ by at most c(p)/2. Both directions are attained (25 and 13 players).
2. *Every Q ≥ 3.* A tree-metric instance with 9Q+1 players has N(p)=0 and N_h(p)=c(p)>0. So no ratio bound exists, and the difference is the largest possible.
3. *Q = 2 without the triangle inequality.* The bound fails: a 40-player instance has N(p)=0 and N_h(p)=c(p)>0.

**Evidence.** Complete proofs. Linear programs reproduced the instances for Q = 2, 3, 4, 5; separate programs, not included here, reproduced those for Q = 2, 3, 4, and a program written by the second model family reproduced those for Q = 2, 3, 4, 5. In 817 random capacity-2 games with at most 7 players, all shares lay within [c(p)/2, c(p)].

**Conditions.** The instances place several players at one location. Moving each player to the end of its own new edge of length ε makes all locations distinct and adds exactly 2ε to every share. The ratio in 2 is then (c(p)+2ε)/(2ε), with c(p) the old cost: finite, but as large as we like. The results do not cover routing games with further limits on who may share a tour. How often large gaps occur in practice was not studied. For Q ≥ 3, the smallest possible instance and the opposite ratio N/N_h were not analysed.

**Closest work.** The same paper gives one 9-player set-covering game with N_h(p)=1/2 > N(p)=7/15 and leaves bounds open. Blauth et al. (arXiv:2401.04040) introduced N_h, and their Fig. 2 already shows a 4-player capacity-2 routing game in which N and N_h differ (5, 5, 5, 6 against 4, 4, 4, 6). So the difference itself is not new. What appears new is the sharp factor two and its failure from Q = 3 on. Göthe-Lundgren, Jörnsten and Värbrand (Math. Programming 72, 1996) study the core and the computation of the nucleolus for routing games (cited from a second reader's report; only its title record was opened). A limited search found no earlier bound; classical nucleolus papers were not read in full.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [all drafts](../README.md)

The [general draft](../nucleolus-gap/README.md) reaches the same general answer by another construction. Count the two as one result. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
