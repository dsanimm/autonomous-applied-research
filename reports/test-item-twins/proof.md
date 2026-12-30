# Proof: the small matrix, and twinning only some items

**Setting.** 𝒦 is any family of subsets of an n-item set Q, π(K)>0 on 𝒦, D_q=1−β_q−η_q≠0. The model is P=(⊗M_q)π with M_q=[[1−η_q, β_q],[η_q, 1−β_q]] (columns: not mastered, mastered), π extended by zero to all subsets. Tangent vectors are (dβ,dη,dπ) with dπ supported on 𝒦 and Σdπ=0.

**Theorem 1.** The kernel of the Jacobian of (β,η,π)↦P is isomorphic to the space of (x,y)∈ℝ^Q×ℝ^Q such that for every S∉𝒦

  Σ_{q∉S, S∪{q}∈𝒦} x_q π(S∪{q}) + Σ_{q∈S, S∖{q}∈𝒦} y_q π(S∖{q}) = 0.  (1)

*Proof.* A tangent vector is in the kernel iff Σ_q(dM_q⊗⨂_{r≠q}M_r)π+(⊗M_r)dπ=0. Multiply by the inverse of ⊗M_r: Σ_q G_qπ+dπ=0, where G_q acts on coordinate q as M_q⁻¹dM_q. Here dM_q has columns dη_q(−1,1)ᵀ and dβ_q(1,−1)ᵀ, and M_q⁻¹(−1,1)ᵀ=(−1,1)ᵀ/D_q by direct multiplication. So G_q=[[−y_q, x_q],[y_q, −x_q]] with x_q=dβ_q/D_q, y_q=dη_q/D_q. For S∉𝒦 we have π(S)=dπ(S)=0, and the S-entry of ΣG_qπ is the left side of (1). For S∈𝒦 the equation defines dπ(S). Its sum is zero automatically, because each G_q has zero column sums and (1) makes the entries outside 𝒦 vanish. So (dβ,dη,dπ)↦(x,y) is a bijection from the kernel to the solutions of (1). ∎

Only non-states S with a neighbouring state give a nontrivial row, so there are at most n|𝒦| rows. The solution space does not involve β, η. If (1) has only the zero solution, the model is locally identifiable. If 𝒦 is forward-graded in q (K∪{q}∈𝒦 for all K∈𝒦), y_q appears in no row; if backward-graded, x_q appears in no row. This gives a rank defect for graded structures. A rank defect alone need not establish non-identifiability at a singular point.

**Theorem 2 (copies).** Let every item be mastered in some state and not in all, let item q have m_q ≥ 1 copies, U={q: m_q=1}. The nullity of the Jacobian is 2·#{q: m_q=2 and mastery of q is independent of all other items}+nullity of (1) for the original (𝒦,π) restricted to the variables x_q, y_q with q∈U and to the rows S∉𝒦.

*Proof.* Apply Theorem 1 to the structure on copies. Its states are the patterns in which copies agree and which correspond to a state.
 (i) Rows S in which copies of exactly one item q disagree. Changing a copy of another item leaves the disagreement, so only flips of copies of q can reach a state. If m_q ≥ 3 and exactly one copy j is mastered in S, only removing j can reach a state; the row is y_jπ(L)=0, with L the state on the other items; as some state misses q, y_j=0. Likewise x_j=0. If m_q=2, with copy 1 mastered and 2 not, the row is y₁a(L)+x₂b(L)=0 for all L, where a(L)=π(L), b(L)=π(L∪{q}) (zero for non-states); similarly y₂a(L)+x₁b(L)=0. If a and b are linearly independent, all four unknowns vanish. If b=c·a, each of the two pairs keeps one free parameter: two in all.
 (ii) Rows with disagreement in two or more items have no neighbouring state and are trivial.
 (iii) Rows S in which all copies agree. Flipping one copy of an item with several copies creates disagreement, so only flips of items in U matter. These rows are the rows of (1) for (𝒦,π), restricted to U.
Groups (i) and (iii) involve different unknowns, so nullities add. ∎

If 𝒦∋∅,Q and |Q| ≥ 2, independence holds only on a proper algebraic subset of π, so for almost all π only the second term remains.

**Proposition 3 (twinning graded items can fail).** Let 𝒦={∅,a,ab,ac,abc,abx,acx,abcx}. It is closed under union and every nonempty state loses some item to give a state, so it is a learning space. It is forward-graded only in a and backward-graded only in x. Give a and x any number ≥ 2 of copies, b and c one each. Then every interior parameter point with positive π has other parameter vectors with the same response distribution arbitrarily close.

*Proof.* Use (⊗A_j)π̃=π̃' with A_j=[[1−y_j,x_j],[y_j,1−x_j]]: two parameter vectors are equivalent iff A_j=M'_j⁻¹M_j satisfies this (multiply P=P' by the inverse of ⊗M'_j). Let A_j be the identity for all copies of a and x and y_b=y_c=0. Then mass moves only within groups of patterns with the same a, x. Group (no a, no x) contains only ∅, which does not move. In group (a, no x) all four patterns of b, c are states. In group (a, x) the only non-state is ax, which receives
 x_bπ(abx)+x_cπ(acx)+x_bx_cπ(abcx).
This is zero for x_c=−x_bπ(abx)/(π(acx)+x_bπ(abcx)). For small x_b≠0 all state probabilities stay positive, and M'_j=M_jA_j⁻¹ gives admissible error rates, with β'_b≠β_b and β'_c≠β_c. ∎

**Proposition 4 (a sufficient rule).** Let 𝒦 be a learning space (∅,Q∈𝒦; closed under union; every nonempty state K has q∈K with K∖{q}∈𝒦), |Q| ≥ 2. Suppose every item u with a single copy is not graded and is strictly required by some other item v: every state containing v contains u. Then the Jacobian has full rank for almost all π. If in addition no item satisfies both gradedness conditions, or such items have three copies, this holds for all positive π.

*Proof.* By Theorem 2 it suffices to show that (1) restricted to U has only the zero solution, for any positive π. By union-closure 𝒦 is forward-graded in q iff {q}∈𝒦. Let u∈U; so {u}∉𝒦. Row S={u}: removing u gives ∅, a state. A term x_r with r∈U would need {u,r}∈𝒦; then {u}∈𝒦 or {r}∈𝒦; the first is false and the second makes r forward-graded, so r∉U. The row is y_uπ(∅)=0, so y_u=0 for all u∈U. Now let v require u and let K be a minimal state containing v; u∈K. S=K∖{u} contains v without u, so S∉𝒦. If S∪{w}∈𝒦, it contains v, hence u, so w=u. The y-terms vanish. The row is x_uπ(K)=0. For the last sentence, independence of q with π>0 forces both gradedness conditions (if mastery and non-mastery each have positive probability, independence makes both versions of every supported state have positive probability), and items with three copies contribute nothing in Theorem 2. ∎
