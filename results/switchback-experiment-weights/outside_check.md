> **What this is.** The report of GPT-6.3 Astra, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Independent referee report — neighbouring-block switchback weights

22 December 2026. I read claim.md first, then proof.md in order and inspected verify.py. I used an independent integer implementation in `referee.py`. The original files are unchanged. Here N = n−1 throughout. I write H for the claim's neighbour count. Risks below are over random assignments for fixed potential outcomes.

**Decision.** The proposed unbiased rule and sharp leading constant survive. In fact, its exact worst-case MSE is **(104N−70)B²/(9N²)** for every N ≥ 3. Section 5 derives the finite correction. The Hájek statement needs a convention and a small proof repair. The reported empirical ranges lack identifiable inputs. Prior work already establishes that one can improve worst-case HT performance by unbiased reweighting under a fixed design. Priority for this particular formula remains open.

## 1. Setting and identification of the rule — PROVED

Proof lines 3–20 agree with [Bojinov, Simchi-Levi and Zhao, Theorems 1–2 and Lemma 2](https://arxiv.org/pdf/2009.00148). There are n units of m periods but n−2 independent randomization blocks. Score t=m+1,…,nm with denominator Nm, including every period of units 2 and n. A time at offset r=1,…,m in unit k uses m−r+1 periods in unit k−1 and r in k. For a pair the exposure probability per arm is 1/4, for a single end block 1/2. Mixed windows contribute zero. The target is the mean over those Nm dates of the all-treated minus all-control potential outcomes on t−m,…,t.

Interior averaging replaces each missing exterior equality by 1/2. At the left end condition on all real coins. The artificial gate succeeds with probability 1/2, then c₀=c₁, and the next exterior equality still has probability 1/2. At the right end the apparent random sign c_N is fixed to the last real sign whenever its gate succeeds. Both averaged endpoint weights are signed 2 times the proposed factor.

* n=4 gives unit labels a,a,b,b. The scored block sets are a, ab, b with H respectively 1/2+[a=b], 1, 1/2+[a=b]. The middle is gated by a=b. Neither artificial indicator there is real.
* n=5 gives a,a,b,c,c. The sets are a, ab, bc, c with H respectively 1/2+[a=b], 1/2+[b=c], [a=b]+1/2, [b=c]+1/2. Pairs are gated by equality as usual.

These counts refer to randomization blocks even when consecutive coins happen to agree. They do not count maximal constant runs.

## 2. Mean and averaging — PROVED

Lines 20–28. The map from four independent signs to the central sign and the three adjacent equality bits is bijective. Conditional on either exposed arm the bracket has mean one and lies in [2/3,4/3]. Thus the positive part and the magnitude of the negative part each have expectation one. This gives unbiasedness separately at every date. The artificial signs are independent of real assignments and observations. The target is fixed, so the conditional mean preserves expectation and removes exactly the expected conditional variance from MSE. This compares the rule to the auxiliary estimator. There is no pointwise variance guarantee against HT.

## 3. Moments — PROVED

Lines 28–47. A global sign reversal annihilates every signed/absolute cross moment, including after averaging. With e arbitrary near 1/3, let p=1−e/2, q=1+e/2. The signed second moments at lags 0 through 3 are 8+4e², 4p², 2(p²−q²), (p−q)². The absolute product moments are 8+4e², 4p², 2(p²+q²), (p+q)². Subtract 4 only in the absolute row. At lag 1 the two active pairs force a common triple. At lag 2 the bridge either matches or differs with equal probability. At lag 3 the two inner equality bits are independent given the two pair gates, and equal bits give equal signs. In each positive lag case both gates open with probability 1/4. Supports are disjoint from lag 4 onward.

Independently, on signs a,b,c,d one has 3φ = b=c. Enumerating 2^(4+h) paths for each h=0,…,4 gave the exact rows

| 9 times covariance | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| signed | 76 | 25 | −12 | 1 | 0 |
| absolute, centered | 40 | −11 | 1 | 0 | 0 |
| either mixed orientation | 0 | 0 | 0 | 0 | 0 |

This is the table for the artificial extension. The actual boundary entries differ.

## 4. Quadratic bound — PROVED

Lines 51–72. Take B>0 since B=0 is trivial. Normalized arm means lie in a square, mapped exactly to each diamond by taking half-sum and half-difference. Every vertex is feasible even if the allowed outcomes vary within units. The quadratic is a covariance form, hence positive semidefinite. Writing any feasible point as a mixture of vertices and using convexity gives an upper bound by the largest vertex value. This argument also applies to the real estimator.

For 104N−Q each V has 64 available. Its two outgoing terms together cost at most 24, and it can be the middle of only one U–V–U triple, costing at most 24. Each U has 28 and pays at most 2 for its outgoing distance-three term, irrespective of the intervening types. Charge only nonzero terms. Every remaining lag-two term lies in a U–U–U triple and is at least 24(a+b−1) by (1−a)(1−b)≥0. This exhausts the terms. Each adjacent U edge occurs in t=0,1,2 triples, giving coefficient −50, −26 or −2. Its lower bound occurs at product +1. The run therefore contributes at least 26ℓ−50(ℓ−1)+24 max(ℓ−2,0), which is 26 for one and 2 for two or more. No endpoint needs a nonexistent neighbour.

In fact Q≤104N−8 for N≥3. Any V leaves at least 16. In an all-U run the last three positions cannot pay the outgoing lag-three charge, restoring 6 to the run bound 2. Constant U attains equality. Exact minimum slacks at N=1,…,9 were 28,6,8,8,8,8,8,8,8.

## 5. Sharpness and HT — PROVED. Hájek — GAP I can fix

**Sharpness, lines 74–80.** Constant outcomes give Q=104N−8. Averaging changes at most four bounded contributions, so the difference of estimates is O(B/N) uniformly. The claimed limit follows by the L² triangle inequality. For HT write ψ₁=2c₁, ψ_N=2c_{N−1} and ψ_j=2(c_{j−1}+c_j) inside. This gives signed variances 4,8,…,8,4 and adjacent covariance 4 only. The centered magnitudes are zero at the ends and 2c_{j−1}c_j inside, uncorrelated with each other and the signed row. Since u²+v²≤1 the diagonal contributes at most 8N−8 and edges at most 8(N−1). Constant U attains both, giving 16(N−1)B²/N².

**Stronger finite result.** Work in units of 9N² MSE/B². Set a=c₁, b=c₂, r=c₀, s=c₋₁. For the signed row the two left residuals after subtracting the conditional means of 3φ are

    D₁ = (6a−b)ar − s(1+ar)
    D₂ = −2r [a=b].

The latter is just the left part when N=3. Their expected conditional covariance matrix is [[39,−5],[−5,2]]. Indeed E(6a−b)²=37 and E(1+ar)²=2. The shared r term contributes −2 E[(6a−b)a [a=b]]=−5. For the absolute row the residuals are aD₁ and bD₂, giving the same matrix since D₂ vanishes off a=b. Mixed entries vanish by sign reversal. The right mirror uses independent auxiliary coins conditional on real assignments, even when both corrections touch j=2 at N=3. Thus, writing z_j=(u_j,v_j), the amount subtracted on the left is

    39‖z₁‖² + 2‖z₂‖² − 10 z₁·z₂,

and likewise on the right in reverse order. At a vertex each correction is at least 31. Section 4 now gives at most 104N−8−62=104N−70. Constant U attains all bounds. This proves the exact formula for all permitted n,m. The independent enumeration also checked every entry of both corrected matrices.

**Hájek repair, lines 84–88.** The raw ratios are undefined on positive-probability assignments. For example, at n=4 the two equal-coin paths out of four lack one arm. Define the entire estimate as zero when either denominator vanishes, or specify any bounded completion. Among floor((N−1)/2) disjoint pairs of real coins, each independently exposes a given arm with probability 1/4. Hence the probability of either absence is at most 2(3/4)^floor((N−1)/2). Conditioning on both arms being present gives the same asymptotic lower bound.

For every N take floor(N/2) plus signs, a central zero if odd, then floor(N/2) minus signs. Use y₁=y₀=B s_j at each scored time. This is allowed even in the last 2m block, whose two units may differ. All period-level ratios reduce exactly to unit means because weights are constant within units. Both weighted signed sums have zero expectation and variance O(N) by bounded one-dependence. Both denominators divided by N are 1+O_p(N^−1/2) by the same argument. Therefore the scaled Hájek estimate equals

    (2B/√N) Σ_{i=1}^{N−1} (s_i+s_{i+1}) c_i + o_p(1).

The independent summands have maximum size 4B/√N and total variance tending to 16B². The independent triangular-array CLT suffices. Apply weak convergence to min(x²,K), then let K increase to infinity to get liminf N·MSE ≥16B². This supplies the missing justification for the proof's bare appeal to Fatou under convergence in distribution. The even subsequence alone would already exclude a smaller uniform constant. This is a lower bound for worst-case risk, not a finite-N inequality for every table.

## 6. Independent enumeration — PROVED for the tested sizes

I ran `python -B out/referee.py` from the review folder. Standard library only, one computational thread, about ten seconds including shell startup. I did not execute verify.py. The code constructs each scored window from expanded period labels, scales both sets of weights by 3, and builds exact integer risk matrices by pairing opposite assignments. It checks unbiasedness on every column. I enumerated every assignment for n=4,…,14 and all 4^N pairs of arm signs for n=4,…,9. For all n through 14 an exact maximization retained the last three vertex labels and a flag for any unequal-arm vertex. Entries beyond lag three were checked to be zero before using this recurrence. Brute force and the recurrence agreed over their overlap.

All risk columns are multiplied by 9N²/B². The last column restricts to vertices with y₁≠y₀ somewhere. It does not impose a minimum contrast on arbitrary continuous tables.

| n | paths | HT max | rule max | rule unequal-arm vertex max |
|---:|---:|---:|---:|---:|
|4|4|288|242|170|
|5|8|432|346|272|
|6|16|576|450|402|
|7|32|720|554|504|
|8|64|864|658|608|
|9|128|1008|762|712|
|10|256|1152|866|816|
|11|512|1296|970|920|
|12|1024|1440|1074|1024|
|13|2048|1584|1178|1128|
|14|4096|1728|1282|1232|

I checked all 16 auxiliary completions against real weights through n=9, expanded m=3 windows and tested nonconstant, unequal period outcomes at m=2,3,7 through n=9. I also enumerated the Hájek example with zero completion, including 288 missing-arm paths out of 4096 at n=14. No violation was found. The finite tests support the proof but are unnecessary for extrapolation.

## 7. Claim-by-claim audit — GAP I cannot fix for the public data

* **Line 1 — GAP I can fix.** Say that assignments may switch at block boundaries and outcomes depend on the current and previous m assignments. Consecutive blocks can retain the same arm. “Last m periods” alone is off by one if it includes the current date. State the target and t>m explicitly. The design and pure-window description agree with Section 1.
* **Lines 3–7 — PROVED.** Sections 1–5 cover the weight, unbiasedness, bound and HT equality. Use |y|≤B and separate symbols for the neighbour count and number of scored units.
* **Line 9 — PROVED with Section 5's Hájek convention.** The sharp leading constants use N·MSE/B². The change from 16 to 104/9=11.555… is 5/18=27.777…% of 16. The finite relative gain depends on n. No universal 28% reduction for each series follows. No optimality over other rules follows.
* **Line 11, enumeration — GAP I can fix.** The supplied program enumerates all assignments for n in {4,5,6,8,10,12,14}. Its finite outcome search samples tables and uses coordinate ascent. Its separate exhaustive Q check only goes to N=9 and uses the extended estimator. Say “all assignments for seven n, with sampled and optimized outcome checks” or cite Section 6 for exact maxima.
* **Line 11, empirical percentages — GAP I cannot fix.** The packet gives no series names or URLs, dates, columns, preprocessing, bin origin, treatment of gaps or exact m grid. There are no series or outputs in the packet, and verify.py contains no series calculation. The ranges −3% to −28% for 1–3 hours and −27% to +36% for 6–8 hours remain unverified. Omit them pending the inputs. In particular, subtracting the average changes the HT variance even under the null.
* **Line 11, cyclic qualification — PROVED as a possibility.** For no effect, drop scored j=1,N and let x be the remaining K=N−2 unit means in order. Write S_h=Σ_{i=1}^{K−h} x_i x_{i+h}, empty sums zero. With the same divisor in both estimates, the variance change in percent is

      100 × { [76S₀+50S₁−24S₂+2S₃−2(x₁²+x_K²)] / [72(S₀+S₁)] − 1 }.

  This uses the actual missing-neighbour convention. The last correction in the numerator disappears if one uses an infinite stationary interior approximation instead. It is counted twice when K=1. The ratio requires positive HT variance. For long pure sinusoids the scaled difference in variance per unit energy has symbol (1+c)(8c²−56c+28), c=cos(2πm/period). It is positive for periods strictly above 2m through 6m, zero at exactly 2m, and changes sign near 6.30m. Finite endpoints matter at 2m. For n=8 and x=(1,−1,1,−1,1) the trimmed ratio is 100/72. With all seven scored means alternating, direct enumeration gives HT risk zero and new risk 2/(9·7²) at B=1. This also rules out interpreting the rule as a Rao–Blackwell improvement of ordinary HT for every outcome.
* **Line 13 — GAP I can fix.** [Hu, §4.3, Table 1, §5.2 and Appendix B](https://arxiv.org/pdf/2609.13698) reports a numerically optimized spectral upper criterion of approximately **10.843**, hence 10.84 rounded. The stationary continuous-time process extends before zero. Its normalized risk uses T/(mB²). The two-rate law changes random durations and hence the exposure probabilities (Table 1 gives 0.258 versus 0.250). Hu retains the HT form with design-specific probabilities. The regular comparator has a randomized grid origin. The numerical illustration varies a three-harmonic outcome and contrast across frequencies. This is a useful asymptotic comparison, not a proof that a discrete experiment achieves 10.84 or that the number rounded down is an exact bound. Implementing that assignment law would require a different design. The proposed rule can be applied retrospectively when assignments and valid outcomes are retained.
* **Line 15 — PROVED as a scope statement.** No standard-error procedure or guarantee for understated carryover is established.

## 8. Earlier work — GAP I cannot fix for priority

I searched public web and academic indexes and queried [DataCite by title](https://api.datacite.org/dois?query=titles.title%3Aswitchback%2A%20AND%20publicationYear%3A%5B2023%20TO%202026%5D&page%5Bsize%5D=100&sort=-created) and by descriptions combining switchback, minimax, unbiasedness, Horvitz and Rao–Blackwell. I inspected relevant primary texts including worked examples. This is a search through the review date, 22 December 2026. Index delays, unindexed papers and later December papers remain possible.

1. **Direct fixed-design precedent.** [Karwa and Airoldi, §5.3, Proposition 5.3.1 and Appendix C.5](https://arxiv.org/pdf/2611.08560) use paired households within clusters with random saturation. The target contrasts both-treated with both-control households. For cluster size M and realized treated count k, the conditional treatment-pair probability is k(k−1)/[M(M−1)], with k replaced by M−k for control. They replace marginal denominators by conditional ones without changing assignment. Their unbiased estimator attains order 1/population size versus marginal HT's order 1/number of clusters. This is strong prior art against a broad first-improvement claim. Here, in contrast, simply conditioning on independent exterior block signs would leave pair probabilities unchanged. The proposed multiplier changes weights within each exposure while keeping its conditional average one given exposure.
2. [Karwa and Airoldi, §§4–6](https://arxiv.org/pdf/2312.01234) discuss random versus fixed exposures, shrinkage, and HT conditional on exposure counts, including ratio approximations. Shrinkage can introduce bias. Conditioning needs support, which the zero-count paths here illustrate. [Sussman and Airoldi, Theorem 6.2 and Example 6.3, Table 2](https://arxiv.org/pdf/1702.03578) derive linear unbiased weights using integrated variance. Their triangle with a tail uses the 14 nontrivial allocations on four nodes and a specified prior. The weights depend on allocation. The objective and exposure model differ from this bounded switchback worst case.
3. [Patone and Zhang, §2.5, Example 2 and §3.1](https://link.springer.com/article/10.1007/s10260-022-00659-w) give an explicit Rao–Blackwell calculation in graph sampling. Six two-element initial samples yield five observed motif sets. Two samples with the same observations can be averaged for a Hansen–Hurwitz-type estimator. Their HT value is already fixed given the motif set. Their adaptive example uses five adjacent grids and a threshold for looking at neighbours. Here auxiliary averaging removes extra coin noise from a newly constructed estimator. The alternating counterexample in Section 7 precludes uniform HT dominance.
4. [Aronow and Lopatto, Theorems 1–3](https://arxiv.org/pdf/2605.20572) relate attainment of the unbiased minimax lower bound to pairwise independent inclusion. Adjacent all-treated interior pairs have joint probability 1/8 versus 1/16 under independence. Their result does not settle the best switchback constant. [Delarue and Lobel, §4](https://arxiv.org/pdf/2611.02048) optimize static weights and illustrate finite-sample shrinkage even in the no-interference case. Their static restriction excludes these exterior-coin weights.
5. **Switchback-specific work.** [Bojinov et al., Theorem 2 and Example 7](https://arxiv.org/pdf/2009.00148) optimize randomization points for HT, with a worked m=2 example. [Hu](https://arxiv.org/pdf/2609.13698) optimizes the duration law as above. [Minimax Optimal Design with Spillover and Carryover Effects, Table 1](https://arxiv.org/pdf/2501.14602) works through T=16, p=2 and optimizes designs for HT contrasts in a multi-unit setting. Other 2026 switchback papers study [CUPED, CUPAC and doubly robust estimation](https://arxiv.org/pdf/2606.27662), [power-optimal covariate adjustment](https://arxiv.org/pdf/2607.27376) and [multivariate historical covariates](https://arxiv.org/pdf/2608.24038). None of these checked constructions establishes this local formula or solves its exact fixed-design minimax problem.

**Recommended scope.** Claim an explicit unbiased rule on the specified design and its sharp worst-case risk. Do not claim first unbiased HT improvement, pointwise dominance, minimax optimality among all linear weights, or verified empirical gains on the unnamed series.
