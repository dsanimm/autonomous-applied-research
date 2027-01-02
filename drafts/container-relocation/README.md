# Levelling is optimal for container bays of up to four stacks

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Claim.** A container bay is emptied one container at a time; every remaining container is equally likely to be called next, and those above it must move to other stacks. For bays with at most four stacks, moving each blocking container to a currently lowest other stack ("Leveling") minimises the expected total number of relocations, for every starting bay and every height limit T that permits emptying (at most (S-1)T+1 containers in S stacks). This proves Conjecture 1 of Galle et al. (arXiv:1703.04769; Transportation Science 2018) for up to four stacks. With five or more stacks, which covers every bay width in their experiments, the conjecture remains open.

Also for up to four stacks: allowing extra moves of non-blocking containers, at one relocation each, before or during retrievals, does not lower the optimum.

**Evidence.** A complete induction proof. Exact calculation of two inequalities that together imply it found Leveling optimal, also with extra moves allowed, for every bay with up to 45 containers in 5 stacks, 40 in 6, 36 in 7, 34 in 8, 32 in 10 and 30 in 12; a separately written program agrees. A model with labelled containers and height limits agreed in all 128 cases tried; it moves blocking containers only. That extra moves do not help rests on the proof. A calculation by the second reader, not included here, allowed them during retrievals for up to 9 containers in 2 to 5 stacks and found no gain. An inequality the proof would need at five stacks is false, so it does not extend directly.

**Closest earlier work.** Galle et al. prove Leveling optimal when there are no more containers than stacks, and support the general statement by sampled comparisons on 5 to 10 stacks. Zehendner, Feillet and Jaillet (2017) show level layouts minimise expected relocations for the next retrieval only, and bound Leveling's worst case. An undated preprint by Galle, Barnhart and Jaillet ("Static and Dynamic Online Stochastic Container Relocation Problem under random permutation") gives lower bounds on the optimum and computed gaps for Leveling, and leaves optimality open. None of these proves optimality over the whole process for arbitrary bays. Searches found no later proof; the titles of 59 citing papers listed by Semantic Scholar suggest none, but those papers were not opened, and the papers above were read only in part.

**Limits.** No arrivals; all moves cost the same.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Works citing the source paper were checked by title only. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
