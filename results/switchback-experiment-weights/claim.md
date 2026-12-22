**Claim.** Switchback experiments switch one system between treatment and control over time; an outcome depends on the assignment in its own period and the m before it. The target is the average difference between always-treated and never-treated outcomes over periods m+1 to T. The standard design (Bojinov et al.) splits T = nm periods into blocks of length m (first and last 2m) and flips an independent fair coin for each. Its Horvitz–Thompson estimate uses only times whose last m+1 periods share one arm.

Keep design and data; multiply each Horvitz–Thompson weight by 1 + (1 − N)/3. N counts how many of the blocks either side of the pair (or single end block) used share its arm; a missing neighbour counts ½. Then:

- the estimate stays exactly unbiased;
- for outcomes bounded by B, its mean squared error is at most (104/9)B²/(n−1), for all n ≥ 4, m ≥ 1;
- Horvitz–Thompson's worst case on the same design is 16(n−2)B²/(n−1)².

The constant falls from 16 to 11.56 (28%), which is sharp for this rule. The self-normalised (Hájek) estimator, set to 0 when an arm is never observed, also has a limiting constant of at least 16. The gain is in the worst case: for some outcome patterns the new weights do worse than Horvitz–Thompson. They are not shown to be the best weights.

**Evidence.** Proof in `proof.md`; all assignments enumerated for seven values of n (4–14), with sampled and optimised outcomes. On three public hourly or half-hourly series (New York taxi demand from the NAB collection; columns OT and HUFL of ETTh1), centred, with a hypothetical experiment, no treatment effect and end blocks treated like inner ones, variance changed by −3% to −28% for m = 1–3 hours. For m = 6–8 hours it ranged −27% to +36%: outcomes cycling every 2m to 6m periods can make the rule worse.

**Closest work.** Karwa and Airoldi (arXiv 2611.08560) already show, for paired households in clusters, that unbiased reweighting under a fixed design can beat Horvitz–Thompson in the worst case; the idea in general is theirs, and the switchback rule and its constant are what is added. Hu (arXiv 2609.13698) changes the switchback design and keeps Horvitz–Thompson weights, with a numerically optimised limiting constant of about 10.84. That is lower, but needs a new experiment; this changes only the analysis.

**Not covered:** standard errors; m set too small.
