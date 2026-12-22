**Question.** Lackner and Skowron (*Multi-Winner Voting with Approval Preferences*, Ch. 7, Q2) call it the main open question whether approval-based committee rules can satisfy EJR and committee monotonicity (the size-k committee is contained in the size-k+1 committee). If no such rule exists, they suggest it "might be easier to first show that committee monotonicity and the core property are incompatible".

**Claim (committee sizes 1–7; any number of voters and candidates).** They are compatible at these sizes. Take a 7-seat committee whose Proportional Approval Voting (PAV) score no single swap improves. Repeatedly delete the member whose removal lowers PAV least. Every committee of size 7, 6, …, 1 is in the core (Hare quota) and satisfies EJR+, hence EJR, however ties are broken. With fewer than 7 candidates, start from all of them.

A second rule, maximising a fixed weighted sum of PAV scores along the chain, gives EJR+ for sizes 1–8 and the core for 1–7.

**Evidence.** Computer-assisted proof: 1,525 and 2,681 integer certificates. The largest certified bounds on a blocking group relative to its quota are 0.9977 and 0.9806 (1 would be a violation). For the deletion rule the exact worst ratio is 428/429, reached by a 429-voter election.

**Limits.** We found no answer to the general question (one nested sequence for every size) up to 22 December 2026. Starting the deletion rule at 8 seats fails: an explicit profile violates JR at size 4.

**Prior work.** Peters (2025) proved that swap-stable PAV committees are in the core for each k ≤ 7 separately, without nesting. Brill and Peters (2023) give an EJR+ pair for each two neighbouring sizes, from which a nested EJR+ sequence up to size 3 follows easily. Becker, Greger and Peters (2026) show that the core is never empty at any single size. Sequential Phragmén can fail EJR and sequential PAV can fail JR at size 6.

**What changes.** Anyone who computes one ranked shortlist of at most seven from the ballots can guarantee the core at every length.
