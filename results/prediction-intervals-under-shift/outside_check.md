> **What this is.** The report of GPT-6.3 Astra, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee report

**Both main minimax results are PROVED** for n ≥ 1, fixed input laws, measurable prediction rules and real finite-valued fixed centres. The risk is marginal over the data, target and rule randomness. The value in result 1 is **q + E[max W]/(n+1)**, where q is the mass of the singular component. The deterministic-region ROC formula in proof.md line 6 is **FALSE** on the allowed input spaces. The proof of the minimax result does not need that formula.

| Statement in proof.md | Verdict | Scope |
|---|---|---|
| 1, lines 9–14 | PROVED | Lower bound for the expected-maximum value. The latent-rank and limit steps are detailed below. |
| 2, lines 16–18 | PROVED | Fixed score, using absolute residuals for finiteness. |
| 3, lines 20–23 | GAP that you can fix | Correct rates. Specify zero weights, the interpolation range and the final endpoint. |
| 4, lines 25–27 | GAP that you can fix | Correct for q = 0 with an endpoint convention. Unqualified extension to q > 0 is false. |
| 5, line 29 | GAP that you can fix | The inequality holds. The ordinary randomized ROC identity fails for strict comparisons with ties. |
| 6, lines 31–37 | PROVED for lines 31–33 and 35–36 | GAP that you can fix in the order-statistic addendum and the unknown-k corollary, lines 34 and 37. |

## What “finite” and “guarantees” mean

In claim.md lines 3–9 and proof.md lines 3–10, take a measurable rule to have jointly measurable membership as a function of the observed data, test input, seed and candidate label. Measurability of each output section alone does not ensure the risk exists. For example, return {0} on a nonmeasurable set of inputs and the empty set elsewhere, with Y = 0. Joint measurability also makes Lebesgue length measurable by integration.

* Finite Lebesgue length a.s. under each admissible law suffices for the lower bound. This allows unbounded sets of finite length. Bounded sets, intervals with finite endpoints, and requiring finiteness on every realization give the same minimax value since the attaining intervals are bounded on every ordinary input. Null events may depend on the law. In 1 the a.s. condition must hold under the adversarial law too.
* Finite cardinality gives worst-case miss 1 even under B(1), by adding independent continuous uniform noise to f. A common deterministic length cap also gives supremum 1 by taking the noise range arbitrarily large. These readings would make the stated general equivalences false. Even finite **expected** length for every law is stronger. If risk ≤ α < 1 uniformly for independent uniform errors on [0,L], mean length must be at least (1−α)L. Mix these error laws per row with probabilities 2^(-j), j ≥ 1, and L_j = 2^(nj). The disjoint events that all n calibration rows use component j alone force infinite mean length. This mixture is still in B(1).
* Claim.md line 8 means no uniform bound strictly smaller than V. A rule can have miss < V separately for every law. With no shift use radius 1 + max calibration residual. Its strict-top miss events across all N possible test roles are disjoint and none occurs if all residuals lie in the same unit bin, an event of positive probability for every law. The supremum still equals V.

## 1. Ordered scales, atoms and the limit

**Proof.md lines 4–7 and 11–14.** Choose a measurable source-null carrier D of Q_s. Give it top rank, regardless of the version of w there. Elsewhere use a finite nonnegative version of w off a source-null set. Let H be the source cdf of W. With a fresh independent uniform U for each row set

    A = H(w(X)−) + U [H(w(X)) − H(w(X)−)].

Under the source A is uniform and W = H⁻¹(A) a.s. This is the randomized quantile transform, including splits inside atoms. The absolutely continuous target part reweights the same joint law by W. Put T = 1 + floor(MA) off D, with the null endpoint clamped to M, and T = M+1 on D. **U can be latent.** Integrating over U at fixed x defines a single measurable finite mixture kernel K for both populations. The rule sees the original input. No splitting of an observed input atom is required.

Fix the rule, marginals, M and ε > 0 first. For every positive-probability event E_t = {T=t, all calibration cells < t}, the conditional observations and independent seed use only the previously chosen scales. Skip conditioning on null events and still assign an increasing finite scale there. By continuity from above the conditional tail B < |C| < ∞ tends to zero even if infinite outputs have positive probability. Pick B_t then L_t > max(L_(t−1), B_t/ε). Conditional on E_t and the observations and seed, the test label is uniform on its length-L_t interval. The bounded-length hit term is at most ε, even for disconnected C. Sum the conditional errors weighted by P(E_t), giving at most 2ε total, plus the unconditional infinite-output probability. Knowledge of both marginals never reveals a future chosen scale. This needs the rule to be fixed independently of the unknown K.

Line 14 must sum over t = 1,…,M only before adding q. The exact probability is

    q + ∫₀¹ (floor(Ma)/M)^n H⁻¹(a) da.

The gap to q + ∫₀¹ a^n H⁻¹(a) da is at most n(1−q)/M by the Lipschitz bound on a^n. No boundedness of w is needed since ∫ H⁻¹ = 1−q. The maximum of N iid uniforms has density N a^n, so this limit equals q + E[max W]/N. Substitution gives w*(1−a) as written a.e. Conditional on target rank a the n source ranks all fall below it with probability a^n. Thus claim.md line 5 requires random tie-breaking. The loss in line 10 is at most 2ε + n(1−q)/M, with K allowed to vary. There need be no maximizing K.

**False identity on line 6.** For P_X = Q_X a single point mass, the best deterministic region has mass zero for s < 1. Its displayed integral is zero while V = 1/N. Replace regions by measurable acceptance functions h in [0,1] with ∫h dP_X ≤ s. Accept D and fill the top s of the source weights, randomizing at the cutoff. This maximizes target mass since moving acceptance to a larger weight can only improve it. Then R(s) = q + ∫_(1−s)^1 H⁻¹(a) da. Tonelli gives the claimed integral since ∫_(1−a)^1 n(1−s)^(n−1) ds = a^n.

## 2. Attainment and fitting

**Lines 16–18.** Under the all-source law the N roles are exchangeable. At most one score is strictly largest, so its weight contributes at most max W. Tied tops contribute zero. The singular component costs at most q. Only the absolute-residual specialization promises bounded intervals. The worst-case equality follows from 1, including at α = V.

An independent training sample can be conditioned on for the upper bound with the appropriate conditional assumptions. The stated lower bound counts n available labels and does not supply additional training labels from K. Reusing the calibration rows to fit f can break both upper bounds. Take n = 2, continuous iid inputs, independent fair ±1 labels, and memorize each calibration label at its input, predicting +1 elsewhere. Calibration residuals vanish, test miss is 1/2 > 1/3. Even for each fitted function the fresh conditional residual law at every x is half zero and half two, satisfying B(1). The fitted calibration residuals lack the required joint law.

## 3–5. Auxiliary guarantees

**Lines 20–23.** Put f_i = 0 for W_i = 0 to remove 0/0. Such roles have zero test probability. Use the finite residual set from 2. Write D_j for the j-th largest weight, D_(N+1) = V_(N+1) = 0. Choose j with V_j > α ≥ V_(j+1) when α < V, skipping plateaus. Interpolate τ between D_j and D_(j+1) with coefficient (V_j−α)/(V_j−V_(j+1)) on the latter. Then Eτ/N = α, retained weights are min(W_i,τ), and the excess sum is Σ_(i≤j) D_i − jτ. Its normalized expectation telescopes to line 22, including α = 0. This proves the advertised upper bound and equality with the lower bound for j = 1 only where claimed. The lower bound concerns the supremum over K.

**Lines 25–27.** Make q = 0 explicit throughout. The left side is continuous, starts at V, and at a = α is at least α by EΣW = N. Ignore all-zero bags under the actual sampling law. For level h < 1, take the first score reaching cumulative share 1−h with the test share at +∞. The calibration mass suffices. A missed role must have at least 1−h of the bag strictly below its score, so total missed weight share is ≤ h, including ties. At h = 1 a zero-quantile convention can yield −∞ or an undefined threshold. Return the empty set or a zero-radius interval explicitly. The size-biased bag averaging then works.

For q > 0 the averaging drops the singular contribution. Example with n = 2, source a single point, q = 1/4 on a second point, w = 3/4 on both by choice of version, α = V = 1/2. The equation gives a = 2/3. The cutoff is the smaller calibration score. With iid source scores uniform on {0,1,2} and singular score 3, miss is 11/18 > α. To extend, charge q outright and solve the equation with right side α−q, using a finite fallback on D.

**Line 29.** For fixed measurable real g the strict probability is E_Q[P_P(g(X_i) < g(X) | X)^n], estimable using independent unlabelled samples of both laws. The same strict-top argument as 2 bounds it by V. For constant g with no shift the probability is zero but randomized ROC gives 1/N. Either use the direct formula or define a strict, unsplit threshold ROC explicitly. The randomized-rank probability upper-bounds the strict one.

## 6. Scale restriction

**Lines 31–36.** If G_x is the residual cdf, the assumption is F(r) ≥ G_x(r) ≥ F(r/k) for all r ≥ 0 with one common proper F, including on D. Thus F⁻¹(u) ≤ G_x⁻¹(u) ≤ kF⁻¹(u) for 0 < u < 1. Independent uniforms independent of inputs give the claimed coupling even with atoms. Strict exceedance of the inflated maximum requires a unique top reference score. The j-th order version gives miss ≤ (N−j)/N by breaking ties randomly. Line 34 needs 1 ≤ j ≤ n, equivalently 1/N ≤ α < 1. Below that range j = N is unavailable and no finite rule reaches the target. At α = 1 use the empty set.

For the lower bound use iid latent cells independent of inputs and add the resulting nonnegative noise to f(X). The **mixture** is the common F, so this is in B(1) for every shift. Translation preserves the interval hit bound. The same recursion gives risk at least 1/N − n/M − 2ε for an a.s. finite rule, using the left Riemann sum. This is the precise sense of “up to small terms.”

**Line 37.** The literal uncentred construction in 1 need not lie in any B(k). Take P_X = Q_X supported on positive integers with masses 2^(-j), f(j) = j. Every finite collection of those scales bounds Y by L_max, so at large j the residual is at least j−L_max. No proper common kS₀ dominates these laws for finite k. Repair by using Y = f(X) + L_T U′ with fresh uniform U′ in 1. Take F uniform on [0,L_1] and k = L_(M+1)/L_1. Every conditional mixture is sandwiched and the same hit argument holds. The union over unknown finite k therefore has value V.

**Claim.md line 15.** Known two-sided finite bounds valid on target inputs give immediate full coverage, so the unrestricted lower bound need not apply. Bounds only on observed source labels do not suffice. Unlabelled inputs alone generally cannot certify the scale restriction there. Dataset numbers, priority and historical attribution were outside this proof check.

## Reproduction

Ran `python -I -B -S out/check.py` from the review folder, single process, standard library only. Final run began with 4,321,628 KiB free. An initial mixed float/Fraction assertion in the check was corrected to exact rational arithmetic and the complete run passed.

* Four equal source atoms with weights (0, 1/2, 1/2, 2), q = 1/4, n = 2 gave V = randomized rank = 45/64 versus strict rank 35/64. All 243 ternary score maps respected the bound. For 4, 8, 16, 32 cells the ordered-event probabilities were 0.570312, 0.634766, 0.668457, 0.685669. Actual misses for [0, 2 max Y_i] with scales 8^t were 0.527238, 0.609522, 0.654892, 0.678651.
* On normalized source weights all 16 binary score maps passed at each of three interpolation levels, with infinite rates 5/32, 1/2, 27/32. The slack rule passed at α = 149/192. The singular extrapolation failed as above.
* Across 64 triples of conditional laws with tied quantiles in B(2), worst misses were 29/64 and 11/64 for the two order statistics. Independent-cell strict-top probabilities rose from 0.218750 at M = 4 to 0.331383 at M = 256. These are checks of the calculations, not substitutes for the minimax argument.
