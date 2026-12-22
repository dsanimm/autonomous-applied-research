# Excess remapping of round-robin table filling: limit law and proof

## Setting
There are M slots and N agents (backends) in a fixed order. Each agent i has a preference list, an independent uniformly random permutation of the slots. **Filling:** in rounds 1, 2, …, the agents in order each take the first slot of their list that is still free, until no slot is free. A set X of r agents is then removed (lists and relative order of the others unchanged) and the table is filled again from scratch. Put n = N − r, assume n ≥ 2, r ≥ 1. Agents outside X are *survivors*.

**Excess** 𝓔 = number of slots owned by a survivor in the full table and by a *different* survivor in the reduced table. (The slots owned by X, about rM/N, must move in any scheme.)

**Theorem.** For fixed N, r, as M → ∞, E𝓔/√M → c(N,r), where

  c(N,r) = n(n−1)/(N√π) · ∫₀¹ √g(w) dw,  g(w) = (w⁻¹ − 1)/N − (w^(−n/N) − 1)/n.

Moreover, for fixed r, c(N,r) → √r·c∞ as N → ∞, with c∞ = π^(−1/2) ∫₀¹ √(1 + (ln(1/w) − 1)/w) dw = 1.04765…

C denotes constants depending on N, r only, and C_δ constants depending also on δ; both change from line to line. q = 1 − P throughout.

## 1. Inserting one slot
Fix a slot s\* and let m = M − 1. Delete s\* from all lists. What remains is an instance with m slots and uniform lists, and the numbers R_i ∈ {0,…,m} of other slots preceding s\* in list i are i.i.d. uniform and independent of that instance. Until s\* is taken, the M-slot run and the m-slot run coincide.

For a run on the m slots let S_i(k) be the list position of agent i's k-th pick, S_i(0) = 0, and S_i(k) = m+1 if no slot is free at that turn. Agent i takes s\* at turn k iff s\* is still free then and S_i(k−1) ≤ R_i < S_i(k). So with κ_i = min{k : S_i(k) > R_i}, the owner of s\* is the lexicographic minimiser of (κ_i, i). With K_i(p) = #{k ≥ 1 : S_i(k) ≤ p} we have κ_i = K_i(R_i) + 1. This holds for the full run (quantities K_i, all agents) and the reduced run (K′_i, survivors), with the same R_i.

Let Φ be the event that s\* counts in 𝓔. By exchangeability of slots E𝓔 = M·P(Φ).

## 2. One run: independent chains and moments
Consider a run with n ≥ 2 agents (this is applied with N agents and with the n survivors), agents numbered 1..n. Let a_i(k) = m − n(k−1) − (i−1) be the number of free slots just before i's k-th pick, and Q_i(k) = m − S_i(k).

A slot free at i's turn has never been scanned by i, since i would have taken it. Given everything scanned so far by all agents, list i restricted to its Q = Q_i(k−1) unscanned positions is in uniformly random order, so the a = a_i(k) free slots occupy a uniformly random a-subset of those positions. Hence the step G = S_i(k) − S_i(k−1) is the minimum of a random a-subset of {1..Q}. Its conditional law depends on Q and the deterministic number a only. **So the chains (S_i(k))_k are independent for different i.** For such a minimum, with P(G=g) = C(Q−g, a−1)/C(Q,a) and hockey-stick summation,

- E(Q−G+1) = (Q+1)·a/(a+1),
- E(Q−G+1)(Q−G+2) = (Q+1)(Q+2)·a/(a+2),
- E G = (Q+1)/(a+1), E G(G+1) = 2(Q+1)(Q+2)/((a+1)(a+2)).

(For the second: (y+1)(y+2)C(y,a−1) = a(a+1)C(y+2,a+1); sum over y ≤ Q−1 gives a(a+1)C(Q+2,a+2).)

Let b = m − nk ≥ 1 be the number of free slots after round k and μ = m(b/m)^(1/n).

**(2.1)** C⁻¹μ ≤ E Q_i(k)+1 ≤ Cμ. Indeed E Q_i(k)+1 = (m+1)∏_{h≤k}(1+1/a_i(h))⁻¹, a_i(h) lies between b + n(k−h) + 1 and b + n(k−h) + n, so Σ_h 1/a_i(h) = (1/n) ln(m/b) + O(1), and Σ_h a_i(h)⁻² = O(1).

**(2.2)** Var Q_i(k) ≤ Cμ²/b. The product formulas give E(Q_i(k)+1)²/(E Q_i(k)+1)² ≤ (m+2)/(m+1) · ∏(1 + 1/(a_i(h)(a_i(h)+2))) ≤ exp(1/(m+1) + Σ_h a_i(h)⁻²) ≤ 1 + C/b, as Σ_h a_i(h)⁻² ≤ Σ_{j≥0}(b+nj)⁻² ≤ C/b.

**(2.3)** E(S_i(k) − S_j(k))² ≤ Cμ²/b. By (2.2) it remains to compare means. The ratio of (E Q_i+1) and (E Q_j+1) is exp of a sum of terms at most n/(b+n(k−h))² each, so the means differ by at most Cμ/b.

## 3. The table is within O(√M) slots of the minimal-rank assignment
**Lemma 3.** For 0 < w ≤ 1, the probability that s\* is taken by agent i in a round that starts with at most wm free slots while R_j ≤ R_i for some j ≠ i is at most C(√(w/M) + 1/M).

*Proof.* Fix i ≠ j and round k, starting with b = m − n(k−1) free slots. On the event, S_i(k−1) ≤ R_i < S_i(k), S_j(k−1) ≤ R_j ≤ R_i, and R_l ≥ S_l(k−1) for all other l. Given the chains, with G = S_i(k) − S_i(k−1), this has probability at most

 (m+1)⁻² · G·(|S_i(k−1) − S_j(k−1)| + G) · ∏_{l≠i,j} (Q_l(k−1)+1)/(m+1).

Let b ≥ n. Then a_i(k) ≥ b/n, so conditionally on round k−1, E G ≤ C(Q_i+1)/b and E G² ≤ C(Q_i+2)²/b². Chains are independent, so by Cauchy–Schwarz, (2.1)–(2.3), with μ taken at b, the expectation is at most
 C m⁻²(μ·μ b^(−1/2)/b + μ²/b²)(μ/m)^(n−2) ≤ C(μ/m)ⁿ b^(−3/2) = C m⁻¹ b^(−1/2).
Summing over b ∈ {m − n(k−1)} with n ≤ b ≤ wm gives C m⁻¹(√(wm)+1). At most one further round, 0 ≤ b < n, can take s\*; there G ≤ Q_i+1, and since the Q's decrease in k the expectation is at most the value C(μ/m)ⁿ ≤ C/m obtained from the previous round, whose b is less than 2n. ∎

**Lemma 3′.** For small δ there is w(δ) → 0 (δ → 0) with
 P(s\* is taken by i, R_i ≥ (1−δ)m, some R_j ≤ R_i) ≤ C√(w(δ)/M) + C_δ/M.

*Proof.* By (2.1) choose w = Cδⁿ so that E Q_i ≥ 2δm + 1 at the end of the last round k₀ that starts with more than wm free slots. If s\* is taken at a round k ≤ k₀ then Q_i(k₀) ≤ Q_i(k) < m − R_i ≤ δm, which by Chebyshev and (2.2) has probability at most C_δ/m. Otherwise use Lemma 3. ∎

Taking w = 1: the expected number of slots whose owner is not the agent ranking it earliest is at most C√M. (Ties R_i = R_j have probability O(1/M) and are ignored below; they change E𝓔 by O(1).)

**Late slots.** Let Φ occur with full owner i, reduced owner j ≠ i, and R_i ≥ (1−δ)m. Either some R_l ≤ R_i with l ≠ i, and Lemma 3′ applies to the full run; or R_i is the strict minimum, so R_i < R_j, and Lemma 3′ applies to the reduced run with owner j, since R_j ≥ (1−δ)m. Hence

**(3.1)** √M · P(Φ, R_owner ≥ (1−δ)m) ≤ C√w(δ) + C_δ/√M.

## 4. Linearising the fluctuations on positions p ≤ (1−δ)m
Work with the full run; the reduced run is identical with n in place of N and survivors only. Generate list i by sorting i.i.d. uniform variables U_i(s) on (0,1), independent over i and s.

Let e_p be the slot at position p of list i, X_i(p) = 1{i owns e_p}, so K_i(p) = Σ_{h≤p} X_i(h). Let A_i(p) = m − N K_i(p) − (i−1). Let J_p be generated by all U_l with l ≠ i, the *sorted values* u_1 < … < u_m of U_i(·), and e_1..e_p. The course of the run up to the moment i scans position p is a function of J_{p−1}. At that moment A_i(p−1) slots are free (if positive), all unscanned by i, and e_p is uniform on the m−p+1 unscanned slots. So P(X_i(p)=1 | J_{p−1}) = A_i(p−1)⁺/(m−p+1).

Put ε_i(p) = X_i(p) − A_i(p−1)⁺/(m−p+1), β_p = ∏_{h≤p}(1 − N/(m−h+1)), T_i(p) = Σ_{h≤p} ε_i(h)/β_h. As long as A_i stays positive, A_i(p) = A_i(p−1)(1 − N/(m−p+1)) − Nε_i(p), and therefore

**(4.1)** K_i(p) = (m−i+1)(1−β_p)/N + β_p T_i(p),  A_i(p) = β_p[(m−i+1) − N T_i(p)].

For p ≤ (1−δ)m, β_p = (1−p/m)^N + O(C_δ/m), and T_i is a martingale with increments bounded by C_δ. A_i can reach 0 only if |T_i| ≥ (m−i+1)/N − C_δ. By Azuma this has probability at most C e^(−c_δ m), and this event is negligible.

For P < 1 define, with a(u) = (1−u)^(N−1),
 dN̂_i(u) = d1{U_i ≤ u} − 1{U_i > u}du/(1−u), h_{i,P} = ∫₀^P (1−u)^(−N) [1{U_l > u ∀ l≠i} − a(u)] dN̂_i(u),
and H_i(P) = Σ_s h_{i,P}(U_1(s),…,U_N(s)), a sum of m i.i.d. bounded variables of mean zero.

**Lemma 4.** For P ≤ 1−δ, E(T_i(⌊Pm⌋) − H_i(P))² ≤ C_δ√m.

*Proof.* (a) Let X̃(p) = 1{the rank of e_p in every other list exceeds p}, and T̃ the martingale Σβ_h⁻¹(X̃(h) − E[X̃(h)|J_{h−1}]). By orthogonality E(T_i−T̃)² ≤ C_δ Σ_p P(X_i(p) ≠ X̃(p)). If X_i(p) ≠ X̃(p), then e_p either is owned by i without being ranked strictly earliest by i, or is ranked strictly earliest by i and is owned by another agent. Both kinds are slots whose owner does not rank them strictly earliest, so by Lemma 3 (w=1) the sum is at most C√m.

(b) Let X̂(p) = 1{U_l(e_p) > u_p ∀ l≠i} and T̂ the corresponding martingale. Let D = max_l sup_p |U_l^{(p)} − p/m| over sorted values; by Dvoretzky–Kiefer–Wolfowitz P(D > t/√m) ≤ Ce^(−2t²) for t ≥ C. If X̃(p) ≠ X̂(p), then |U_l(e_p) − U_i(e_p)| ≤ 2D for some l. The number Y(x) of slots with |U_l−U_i| ≤ x has ‖Y(x)‖₂ ≤ C(mx+1). Summing over t = 1, 2, … the bound E[Y(2t/√m); D ∈ ((t−1)/√m, t/√m]] ≤ ‖Y(2t/√m)‖₂·P(D > (t−1)/√m)^(1/2) gives E#{p : X̃ ≠ X̂} ≤ C√m. So E(T̃−T̂)² ≤ C_δ√m.

(c) Let 𝒢(u) = #{s : U_i(s) > u} and 𝒞(u) = #{s : U_l(s) > u for all l including i}. Then E[X̂(h)|J_{h−1}] = c_h := 𝒞(u_h−)/𝒢(u_h−) (a.s. no ties). With γ(u) = (1−u)^(−N),
 H_i(P) = Σ_{h: u_h ≤ P} γ(u_h)(X̂(h) − c_h) + ∫₀^P γ(u)[𝒞/𝒢 − a](u−) (dN_i(u) − 𝒢(u)du/(1−u)),
where N_i counts the points of U_i(·). In the filtration generated by all U_l, l≠i, and the points of U_i up to u, the last term is a stochastic integral with intensity 𝒢/(1−u). Given 𝒢, 𝒞 is Binomial(𝒢, a), so its second moment is ∫₀^P γ²·E[(𝒞/𝒢 − a)²𝒢]du/(1−u) ≤ C_δ. The first sum and T̂(⌊Pm⌋) are sums over the *same* J-martingale differences X̂(h) − c_h with coefficients known at time 0 (the u_h are in J₀). For h counted in both, the coefficients differ by at most C_δ(D + 1/m), and at most mD+1 indices are counted in only one. So the squared L² distance is at most C_δ E(mD² + mD + 1) ≤ C_δ√m. ∎

## 5. Gaussian limit
Lemma 4 holds for the full and reduced runs **with the same variables U_i(s)**. Write T′_i, h′_{i,P} (n and survivors in place of N and all agents, a′(u) = (1−u)^(n−1)). By the multivariate central limit theorem for i.i.d. bounded vectors, the finite-dimensional distributions of m^(−1/2)(T_i(⌊Pm⌋), T′_i(⌊Pm⌋)), over survivors i and P ≤ 1−δ, converge to those of centred Gaussian processes (B_i, B′_i) with the covariances of (h, h′). Bounded increments and Azuma give E|T_i(p₂)−T_i(p₁)|⁴ ≤ C_δ(p₂−p₁)², so convergence is uniform on [0,1−δ] (Kolmogorov–Chentsov tightness).

**Covariances.** For one slot, the N̂_i are martingales with ⟨N̂_i, N̂_j⟩ = 0 for i ≠ j and d⟨N̂_i⟩ = 1{U_i>u}du/(1−u), whose mean is du. Hence all covariances between index i and index j ≠ i vanish, in both runs and across runs. For equal index, given U_i > u the integrand indicators have means a, a′, and the first implies the second, so

 Var B_i(P) = ∫₀^P (1−u)^(−2N) a(1−a) du,
 Var B′_i(P) = ∫₀^P (1−u)^(−2n) a′(1−a′) du,
 Cov(B_i(P), B′_i(P)) = ∫₀^P (1−u)^(−N−n) (a − aa′) du.

With x = 1−u the integrand of Var(B_i − B′_i) is x^(−N−1) − x^(−2) + x^(−n−1) − x^(−2) − 2x^(−n−1) + 2x^(−2) = x^(−N−1) − x^(−n−1), hence

**(5.1)** Var(B_i(P) − B′_i(P)) = (q^(−N) − 1)/N − (q^(−n) − 1)/n = g(q^N).

## 6. Counting the slots that change owner
Pass to a probability space where the convergence of Section 5 is almost surely uniform (Skorokhod). By (4.1), uniformly for P ≤ 1−δ/2,
 K_i(Pm) = mF(P) + √m q^N B_i(P) + o(√m), F(P) = (1−q^N)/N, F′(P) = q^(N−1),
and likewise for K′ with n and B′. Let i, j be survivors, R_i = Pm, R_j = Pm + y√m. For bounded y, K_j(R_j) − K_i(R_i) = √m[q^(N−1)y + q^N(B_j(P) − B_i(P)) + o(1)]. So i precedes j in the full run iff y > ζ(P) + o(1), and in the reduced run iff y > ζ′(P) + o(1), where
 ζ = q(B_i − B_j), ζ′ = q(B′_i − B′_j).
Since K is monotone, for |y| larger than a (random) constant both runs order i, j by rank.

Consider Φ with full owner i, reduced owner j, R_i ≤ (1−δ)m. Then ζ + o(1) < y < ζ′ + o(1). Every other agent l must come after i in the full run, so R_l > Pm − O(√m). Conversely, if R_l > Pm + O(√m) for all l ≠ i, j, only i and j can own the slot in either run. Given the processes the R's are independent and uniform, and three ranks within O(√m) of each other have probability O(1/m). Therefore, almost surely, given the processes,

 √M·P(Φ, owners i→j, R_i ≤ (1−δ)m | runs) → ∫₀^{1−δ} q^(N−2) (ζ′ − ζ)⁺ dP.

The left side is at most C_δ(1 + m^(−1/2) sup_p (|T_i|+|T_j|+|T′_i|+|T′_j|)), up to a term √M·C e^(−c_δ m) from the exceptional event of Section 4. (If the supremum is below a small multiple of m, (4.1) forces |R_i−R_j| ≤ C_δ(sup + 1) on Φ; if not, the bound is trivial.) By Doob's inequality this is bounded in L², so expectations converge too. ζ′ − ζ is centred Gaussian with variance V = 2q²g(q^N) by (5.1) and independence of indices, and E(ζ′−ζ)⁺ = √(V/2π) = q√(g(q^N)/π). Summing over the n(n−1) ordered pairs,

 lim √M·P(Φ, R_owner ≤ (1−δ)m) = n(n−1)π^(−1/2) ∫_δ^1 q^(N−1) √g(q^N) dq.

By (3.1) the remaining part has limsup at most C√w(δ) → 0 as δ → 0. The integral converges at 0 because g(q^N) ≤ q^(−N)/N and N ≥ 3. Substituting w = q^N, dw = Nq^(N−1)dq gives c(N,r). Since E𝓔 = M·P(Φ), E𝓔/√M → c(N,r). ∎

## 7. Many backends
Let φ(ν) = (w^(−ν/N) − 1)/ν = Σ_{k≥1} (ln(1/w)/N)^k ν^(k−1)/k!. Then g(w) = φ(N) − φ(n) and φ′ is nonnegative and increasing, so g(w) ≤ rφ′(N) = (r/N²)·[1 + (ln(1/w) − 1)/w], and N²g(w)/r converges pointwise to the bracket as N → ∞. The square root of the bracket is integrable on (0,1), so dominated convergence gives c(N,r) = [n(n−1)/N²]·√r·π^(−1/2)∫₀¹√(N²g/r)dw → √r·c∞. ∎

## Scope
The limits are taken in the order M → ∞, then N → ∞. Uniformity in N is not proved. The proof assumes independent uniform permutations; Maglev's lists are arithmetic progressions (offset + j·skip mod M), for which the agreement is empirical only.

## Repairs after refereeing
1. Section 4(c). The filtration must reveal which slot each point of U_i belongs to, not only the count: use the marked filtration generated by all U_l (l≠i) at time 0 and the pairs (U_i(s), s) with U_i(s) ≤ u, with left limits at jumps and 𝒞/𝒢 = 0 when 𝒢 = 0. "𝒞 given 𝒢 is binomial" is a statement about the unconditional law at a fixed u, which is all the expected bracket needs.
2. Section 5. Tightness is applied to the linearly interpolated grid martingales. Below one mesh step, bounded increments give a fourth moment O(m²|t−s|⁴) ≤ O(|t−s|²); the step processes differ from the interpolation by O(m^(−1/2)).
3. Section 6. The slot-event probability given the rank paths is a lattice count and the ranks are independent of the paths, so on the Skorokhod space ranks are drawn afresh; they need not be recovered from the coupling. On the exceptional event the conditional quantity is bounded by √M·1{event}, whose second moment is at most M·Ce^(−c_δ m) → 0; this replaces the pathwise bound stated there.
