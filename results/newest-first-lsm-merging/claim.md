# Offline newest-first LSM merging with at most K components costs at most twice the optimum, and 2 is tight for K≥2

**Setting.** Offline dynamization (Mathieu et al.): disjoint batches arrive; a schedule covers all items by immutable components and pays the weight of each component it builds. Stored data may shrink (overwrites, deletes, expiry). K-Component allows at most K components; Min-Sum adds one unit per component per step. Newest-first schedules merge the new batch only with the most recent components.

**Claims.**
1. In the decreasing-weights, LSM and general variants, for every K, the best newest-first schedule costs at most 2 times the unrestricted optimum. So does Min-Sum if every batch is nonempty.
2. For K-Component, 2 is the best constant for every K≥2. For K=2, inserting m equal-size values and deleting the first m−1 (zero-weight tombstones) costs m unrestricted, 2m−1 newest-first. For K≥3 the instances use expiry and widely varying sizes. Allowing any age-adjacent merges does not improve the constant.
3. For Min-Sum with nonempty batches the best constant lies between 4/3 and 2.

These are worst-case offline statements about the model, not system measurements.

**Evidence.** Complete proof; 1,326 random tiny instances against exhaustive optima (largest ratio 1.5); lower-bound families computed for K=2, 3, 4.

**Closest prior work.** The same authors (arXiv 2011.02615) prove newest-first optimal for fixed additive weights and ask whether this extends to decreasing weights and LSM. Their newest-first online algorithm implies only a factor K. Here the answer is no for both objectives, with exact factor 2 for K-Component, K≥2. A partial citation search found no later answer.
