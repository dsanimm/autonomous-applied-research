# Levelling is optimal for container bays of up to four stacks

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Claim.** A container bay is emptied one container at a time; every remaining container is equally likely to be called next, and those above it must move to other stacks. For bays with at most four stacks, moving each blocking container to a currently lowest other stack ("Leveling") minimises the expected total number of relocations, for every starting bay and every height limit T that permits emptying (at most (S-1)T+1 containers in S stacks). This proves Conjecture 1 of Galle et al. (arXiv:1703.04769; Transportation Science 2018) for up to four stacks. With five or more stacks, which covers every bay width in their experiments, the conjecture remains open.

Also for up to four stacks: allowing extra moves of non-blocking containers, at one relocation each, before or during retrievals, does not lower the optimum.

**Evidence.** A complete induction proof. Exact calculation of two inequalities that together imply it found Leveling optimal, also with extra moves allowed, for every bay with up to 45 containers in 5 stacks, 40 in 6, 36 in 7, 34 in 8, 32 in 10 and 30 in 12; a separately written program agrees. Independent small-case models agreed: 128 with labelled containers and height limits, 119 with extra moves. An inequality the proof would need at five stacks is false, so it does not extend directly.

**Closest earlier work.** Galle et al. prove Leveling optimal when there are no more containers than stacks, and support the general statement by sampled comparisons on 5 to 10 stacks. Zehendner, Feillet and Jaillet (2017) show level layouts minimise expected relocations for the next retrieval only, and bound Leveling's worst case. Neither proves optimality over the whole process for arbitrary bays. Searches found no later proof; the titles of 59 citing papers listed by Semantic Scholar suggest none, but those papers were not opened, and both papers above were read only in part.

**Limits.** No arrivals; all moves cost the same.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Works citing the source paper were checked by title only. The proof and checks were read only by sessions of one AI model family.
