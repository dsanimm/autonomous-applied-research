# Proof (computer-assisted; the finite part is integer arithmetic)

## 1. Definitions
Voters N, |N| = n ≥ 1, candidates C, |C| = m, approval sets A_i ⊆ C. For W ⊆ C write u_i(W) = |A_i ∩ W|, H(u) = 1 + 1/2 + … + 1/u, H(0) = 0, PAV(W) = Σ_i H(u_i(W)).

* W with |W| = k is **in the core** if there are no nonempty V ⊆ N, T ⊆ C with |T|/k ≤ |V|/n and u_i(T) > u_i(W) for all i ∈ V. (Lackner–Skowron Def. 4.10.) T = ∅ can never block. Since |V| ≤ n, |T| ≤ k.
* W satisfies **EJR+** if there are no c ∉ W, ℓ ∈ {1..k}, V ⊆ N with |V| ≥ ℓn/k, c ∈ A_i and u_i(W) < ℓ for all i ∈ V. EJR+ implies EJR (Brill and Peters 2023).

So W is in the core iff, for all T with 1 ≤ |T| ≤ k, #{i : u_i(T) > u_i(W)} · k/(|T| n) < 1. It satisfies EJR+ iff, for all c ∉ W and ℓ, #{i : c ∈ A_i, u_i(W) < ℓ} · k/(ℓ n) < 1. Call these left sides *ratios*.

## 2. Rule A
If m ≥ 7: let W_7 be any 7-set such that PAV(W_7 − q + d) ≤ PAV(W_7) for all q ∈ W_7, d ∉ W_7 (exists: a PAV maximiser). For j = 7, …, 2 let c_j ∈ W_j maximise PAV(W_j − c_j), ties arbitrary, and W_{j−1} = W_j − c_j. If m < 7, start the deletions at W_m = C. The sets are nested, so this is committee monotone.

**Theorem A.** For 1 ≤ k ≤ min(m,7), W_k is in the core and satisfies EJR+.

*Reduction of m < 7 to m ≥ 7.* Add 7 − m candidates approved by nobody. The 7-set of all candidates has no swaps. Deleting an unapproved candidate costs 0, the minimum possible, so a legal run deletes the added candidates first and then coincides with the run started from C. A blocking T or c for the original profile is one for the enlarged profile.

*Case m ≥ 7.* Name W_7 = {0,…,6} so that W_k = {0,…,k−1} (member j−1 is deleted from W_j; the name 0 is what remains). Let u_i^j = u_i(W_j).

(D) For 2 ≤ j ≤ 7 and i' < j−1, the choice of the deleted member gives
Σ_i [ H(u_i(W_j − i')) − H(u_i(W_{j−1})) ] ≤ 0.

(S) For a nonempty set O of candidates outside W_7, lo = |O|, t_i = |A_i ∩ O|, sum swap stability of q over d ∈ O. A voter approving d contributes H(u_i(W_7−q)+1) − H(u_i^7), a voter not approving d contributes H(u_i(W_7−q)) − H(u_i^7). Hence
Σ_i [ t_i H(u_i(W_7−q)+1) + (lo−t_i) H(u_i(W_7−q)) − lo·H(u_i^7) ] ≤ 0.

*Finitely many cases.* Fix k and a potential blocking set T, |T| ≤ k; put T_in = T ∩ W_7, O = T \ W_7, lo = |O|. If lo = 0 and T_in ⊆ W_k then no voter strictly gains, so that case is void. Whether voter i gains, and voter i's term in each inequality (D), (S), depend only on the voter's *type* (A_i ∩ W_7, t_i) ∈ 2^7 × {0..lo}. The number of outsiders beyond O and the numbers n, m play no role. So the cases are the triples (k, T_in, lo).

*Certificates.* Let v(τ) = 1 if type τ gains, else 0, and let r_s(τ) be the per-type terms of the inequalities, multiplied by lcm(1..8) = 840 (and (D) also by max(lo,1)), so that they are integers. Suppose there are integers y_s ≥ 0, Q > 0 with
μ := max_τ [ Q v(τ) − Σ_s y_s r_s(τ) ], and μ k < Q |T|.   (*)
Summing over voters, Q·#{gaining voters} ≤ Σ_i Σ_s y_s r_s(τ_i) + nμ ≤ nμ, since Σ_i r_s(τ_i) ≤ 0 for each s. So the ratio is at most μk/(Q|T|) < 1 and T does not block.

*EJR+.* The same with v(τ) = 1 if c is approved and u^k < ℓ, |T| replaced by ℓ, and c either a chain member with name ≥ k (lo = 0) or one outsider (O = {c}, lo = 1).

*Finite check.* `data/cert_simple.json` holds y for every case with Q = 10^12: 1,525 cases. `verify.py` (Part 0) regenerates the case list, the types and the rows itself and checks (*) in integers, with a bound that excludes 64-bit overflow. Largest value of μk/(Q·size), by k:

| k | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| core | .573 | .835 | .957 | .998 | .982 | .903 | .955 |
| EJR+ | .573 | .835 | .957 | .998 | .982 | .857 | .875 |

∎

*Example: the tightest case,* k = 4, one outsider d, no chain members (T = {d}; voters who approve d and nobody in W_4). Multipliers, to 5 digits after dividing by Q/840: (D) j=5, i'=0..3: .15385 each; j=6, i'=0..3: .09557 each, i'=4: .09091; j=7, i'=4: .11655, i'=5: .21911; (S) q=4: .65734, q=5: .34965, q=6: .33566. They give μ/Q = .249417, below the quota 1/4. A profile stored in `data/prof_K7_4.json` attains ratio .99761, so this bound is essentially tight for the rule. The referee's exact value is 428/429 (referee_report.md, item 3).

## 3. Rule B
α = (1, 2, 15, 90, 150, 240, 800, 950). Among chains W_1 ⊂ … ⊂ W_8 with |W_j| = j choose one maximising Φ = Σ_j α_j PAV(W_j). If m < 8, add 8 − m candidates approved by nobody, and output the first min(m,8) original candidates in chain order.

**Theorem B.** The first k candidates satisfy EJR+ for 1 ≤ k ≤ min(m,8) and are in the core for 1 ≤ k ≤ min(m,7).

*Padding.* Let W'_k be the padded chain's committee, R_k the first k original candidates in chain order. Then R_k contains every original candidate of W'_k, so u_i(R_k) ≥ u_i(W'_k) for all i. If T (or c ∉ R_k) blocked R_k it would block W'_k (c ∉ R_k implies c ∉ W'_k).

*Main case.* Name the optimal chain 0,…,7. Every other ordered list of 8 distinct candidates has Φ at most the optimum. Use lists obtained by moving one member to another position, swapping two members, or inserting an outsider d and dropping one member. For lists with an outsider, sum over d ∈ O as in (S). Voter i's term depends only on (A_i ∩ W_8, t_i) ∈ 2^8 × {0..lo}. The certificate argument (*) applies verbatim. The files `data/cert_1.json` … `cert_7.json` (core, 2,561 cases) and `cert_e.json` (EJR+, 120 cases) hold the multipliers; all ratios are at most .9806. ∎

## 4. Boundary and comparison facts (checked exactly in `verify.py`)
* Rule A started from size 8 instead of 7: on the 9-candidate profile `data/prof_K8_4.json` the PAV committee of size 8 is unique, all deletions down to size 4 are tie-free, and the size-4 committee violates JR (ratio 1.0602).
* Sequential Phragmén at size 6 on the profile `PH` in `verify.py` (200 voters, 9 candidates): 67 ≥ 2·200/6 voters jointly approve two candidates and each has at most one representative, so EJR fails.
* Sequential PAV at size 6 on `data/seqpav6.json`: an unrepresented group of 3,347 of 20,000 voters shares an approved candidate, so JR fails.
