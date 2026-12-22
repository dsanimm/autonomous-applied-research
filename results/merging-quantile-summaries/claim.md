**Question.** "Mergeable Summaries" (Agarwal et al., PODS 2012/TODS 2013, §3.2) could neither prove nor refute that the Greenwald–Khanna (GK) quantile summary is fully mergeable. It conjectured that GK is not, and that "any deterministic mergeable quantile summary must have size linear in n in the comparison model". An October 2026 paper (arXiv 2610.18347) still calls GK "not known to be fully mergeable".

**Claim.**
1. The first conjecture is true. For ε=1/(2k) and n=M(M+1)/ε (integers k≥2, M≥1), there are M GK summaries, each compressed after its last item, such that no deterministic comparison-based procedure seeing only them can merge them, in any order, into an ε-summary storing fewer than (k−1)M items. For fixed ε this grows like √n; single-stream GK stores O(ε⁻¹ log εn). With compression only at the next arrival, as published, the same count is forced at a slightly larger n.
2. The second is false. A deterministic summary of size O(ε⁻¹ log³ εn) merges in any order without knowing n.

**Limits.** Part 1 needs equal ε before and after merging; if the output may have error 1.1ε, this bound stays below 10(k−1). Part 2 is a standard compactor argument: deterministic merging in O(ε⁻¹ log² εn) with a known bound on n was already published (Manku et al. 1998; Karnin, Lang, Liberty 2016).

**What changes.** Designers of distributed quantile code cannot count on compact GK merges at a fixed ε; they need tighter inputs or another summary. In a Python port of Spark's merge rule, equal parts whose size times 2ε is a whole number kept 97–99.7% of tuples; other part sizes shrank to 6–17%.

**Evidence.** Full proofs; exact checks running the published GK algorithm.
