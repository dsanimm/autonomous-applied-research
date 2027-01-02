# Proofs

## 0. Common facts
X is a set of types, W a bounded symmetric function on X^n, n ≥ 2. g: X→R is an *upper guarantee* if Σ g(x_i) ≥ W(x) for all x in X^n, and *tight* if no other upper guarantee g' has g' ≤ g.

**F1 (near-contact).** If g is tight, then for every x in X and ε>0 there are y_2..y_n in X with g(x)+Σ g(y_i) ≤ W(x,y)+ε.
*Proof.* Otherwise every profile containing x has Σg > W+ε. Lower g at x only, by ε/n. A profile with k ≤ n copies of x loses kε/n ≤ ε, so the new function is still a guarantee. Contradiction. ∎

**F2.** If g is a guarantee and every x lies in some profile with Σg = W, then g is tight.
*Proof.* A guarantee g' ≤ g satisfies Σg' ≥ W = Σg on that profile, so g'(x)=g(x). ∎

**F3.** Every guarantee lies above a tight one.
*Proof.* Zorn: along a decreasing chain the pointwise infimum is finite (g(x) ≥ W(x,…,x)/n) and is again a guarantee, since finitely many points are involved in each inequality and the chain is totally ordered. ∎

**F4 (extension).** Let S ⊂ X and let f be tight for W restricted to S. Then some tight guarantee g on X equals f on S.
*Proof.* f is bounded below by F0 := inf W/n. Put F=f on S and F=K off S, with K ≥ 0 so large that K+(n−1)min(F0,0) ≥ sup W. F is a guarantee: profiles inside S are fine, the others contain a K. Take g ≤ F tight (F3). On S, g is a guarantee and g ≤ f, so g=f there. ∎

---
## A. Objects and cash (see ../shared-object-guarantees)

M = {1..m} with m ≥ 1, H_a>0, H(B)=Σ_{a∈B}H_a. A *valuation* is v: 2^M→R with v(∅)=0 and 0 ≤ v(B∪a)−v(B) ≤ H_a for a∉B. For a bundle C let c_C be the additive valuation c_C(B)=H(B∩C) (value H_a on objects of C, 0 on the others). Let X be **any** set of valuations containing all 2^m corners c_C. Additive utilities with x^a in [0,H_a] are one example (v(B)=x(B)=Σ_{a∈B}x^a). A *division* is an ordered partition (B_1..B_n) of M, empty parts allowed, and
W(v_1..v_n) = max over divisions of Σ v_i(B_i); for additive utilities this is Σ_a max_i x_i^a.

**Theorem A.** The tight upper guarantees are exactly the functions g_t(v)=max_B [v(B)−t(B)], t: 2^M→R, with
(i) 0 ≤ t(B∪a)−t(B) ≤ H_a for a∉B;
(ii) Σ t(B_i) ≤ 0 for every division;
(iii) every bundle B is a part of some division with Σ t(B_i)=0.
Moreover t(B)=H(B)−g_t(c_B), so t is determined by g.

For n=2, (ii)+(iii) say t(B)+t(M∖B)=0.

*Preliminary.* (P) For a corner c_C and any y_2..y_n: W(c_C,y)=H(C)+W'(y), where W'(y) is the largest Σ y_i(C_i) over ordered partitions (C_2..C_n) of M∖C. Indeed, from any division, hand every object of C to the agent with type c_C: each move gains H_a and costs the giver at most H_a. Hand each object outside C that this agent holds to another agent: this costs 0 and loses nothing because y_i is nondecreasing.

*Conditions imply tight.* Σ g_t(v_i) ≥ Σ v_i(B_i) − Σ t(B_i) ≥ Σ v_i(B_i) for each division by (ii), so g_t is a guarantee.
Corner values: by (i), t(B)−t(C) ≤ t(B)−t(B∩C) ≤ H(B∖C) = H(B)−H(B∩C), i.e. H(B∩C)−t(C) ≤ H(B)−t(B) for all C. So g_t(c_B)=H(B)−t(B).
Let v∈X and let B attain g_t(v). By (iii) (reordering) some division (B,C_2..C_n) has t-sum 0. On the profile (v,c_{C_2},..,c_{C_n}), Σg_t = v(B)−t(B)+Σ[H(C_i)−t(C_i)] = v(B)+H(M∖B), and this division shows W ≥ v(B)+H(M∖B). As Σg_t ≥ W, equality holds. F2 gives tightness. ∎

*Tight implies the conditions.* Let g be tight and put t(B)=H(B)−g(c_B).

Step 1: g(c_C) ≤ g(w)+H(C)−w(C) for all w∈X and all C. Take ε>0 and y from F1 for c_C. By (P), g(c_C)+Σg(y_i) ≤ H(C)+W'(y)+ε. Giving C to the agent with type w shows W(w,y) ≥ w(C)+W'(y), so g(w)+Σg(y_i) ≥ w(C)+W'(y). Subtract and let ε→0.

Step 2: (ii). On the corner profile (c_{B_1}..c_{B_n}) of a division, W=H(M). So Σ g(c_{B_i}) ≥ H(M)=ΣH(B_i), i.e. Σt(B_i) ≤ 0.

Step 3: (iii). Given B and ε, take w_2..w_n from F1 for c_B and an ordered partition (C_2..C_n) of M∖B that is optimal in (P). Then g(c_B)+Σg(w_i) ≤ H(B)+Σ w_i(C_i)+ε. With Step 1 for each pair (C_i,w_i),
g(c_B)+Σ g(c_{C_i}) ≤ g(c_B)+Σ[g(w_i)+H(C_i)−w_i(C_i)] ≤ H(B)+H(M∖B)+ε=H(M)+ε,
so t(B)+Σt(C_i) ≥ −ε. There are finitely many divisions, so one of them works for arbitrarily small ε; its t-sum is ≥0 and, by Step 2, equals 0.

Step 4: g=g_t. For v∈X and a bundle B take the division (B,C_2..C_n) of Step 3. Since W(v,c_{C_2},…) ≥ v(B)+H(M∖B), g(v) ≥ v(B)+H(M∖B)−Σ[H(C_i)−t(C_i)] = v(B)+Σt(C_i) = v(B)−t(B). So g ≥ g_t. By (ii) g_t is a guarantee (the first computation above used only (ii)). As g is tight, g=g_t.

Step 5: (i). By Step 4, H(B)−t(B)=g(c_B)=max_C[H(B∩C)−t(C)]. With C=B∪a: t(B∪a) ≥ t(B). With C=B∖a (a∈B): H(B)−H_a−t(B∖a) ≤ H(B)−t(B), so t(B)−t(B∖a) ≤ H_a. ∎

**Corollary A1 (one object).** m=1: t({1})=−(n−1)t(∅). With p=−n t(∅): g(x)=p/n+max(x−p,0), 0 ≤ p ≤ H. (This agrees with Bogomolnaia and Moulin, Example 2.1.)

**Corollary A2 (when a guarantee splits).** Take additive utilities. g_t is a sum Σ_a g_a(x^a) of functions of single objects iff t(B)−t(∅) is additive in B; then it is a sum of tight single-object guarantees.
*Proof.* If g_t=Σg_a, then t(B)=H(B)−Σ_{a∈B}g_a(H_a)−Σ_{a∉B}g_a(0), which is additive plus a constant. Conversely let t(B)=τ+p(B), p(B)=Σ_{a∈B}p_a. Every division has sum nτ+p(M), so (ii),(iii) give τ=−p(M)/n, and (i) gives 0 ≤ p_a ≤ H_a. Then g_t(x)=p(M)/n+max_B Σ_{a∈B}(x^a−p_a)=Σ_a[p_a/n+max(x^a−p_a,0)], tight term by term by A1. Every p with 0 ≤ p_a ≤ H_a occurs. ∎

**Corollary A3 (m ≤ 2 always splits).** m=1 is trivial. m=2: {1,2} occurs only in divisions ({1,2},∅,..,∅), so t(12)+(n−1)t(∅)=0. {1} occurs only in divisions ({1},{2},∅,..,∅), so t(1)+t(2)+(n−2)t(∅)=0. Subtract: t(12)+t(∅)=t(1)+t(2), i.e. t−t(∅) is additive. ∎

**Corollary A4 (m ≥ 3 fails for every n ≥ 2).** Let h=min(H_1,H_2,H_3), u(B)=h if |B∩{1,2,3}| ≥ 2 and 0 otherwise, t=u−h/n. (i): steps are 0 or h, and h is added only when a∈{1,2,3}. (ii): disjoint bundles cannot both contain two of the three objects, so Σu ≤ h and Σt ≤ 0. (iii): exactly one of B, M∖B contains at least two of them, so the division (B,M∖B,∅,..) has Σu=h. So g_t is tight. u(1)=u(2)=0 and u(12)=h, so it does not split. For additive utilities it is
g(x)=h/n+Σ_{a>3}x^a+max(x^1,x^2,x^3,x^1+x^2+x^3−h)
(the empty bundle and the bundles with worse choices are dominated, as x ≥ 0). For m=3, H=1 this is the three-object example in ../shared-object-guarantees. ∎

**Distance from splitting guarantees.** Let s be any splitting tight guarantee, with prices p, P=p_1+p_2+p_3, κ=Σ_{all a}p_a/n. For B⊂{1,2,3}, s(c_B)−g(c_B)=δ(B):=u(B)−h/n−p(B)+κ. Averages of δ over |B|=0,1,2 are −h/n+κ, −h/n+κ−P/3, −h/n+κ+h−2P/3. The first minus the second is P/3 and the third minus the second is h−P/3. They add to h, so one is ≥ h/2, and two averages of δ differ by at least h/2. Hence |δ(B)| ≥ h/4 for some B. ∎

**Dimension.** (Set T of all t satisfying (i)–(iii). The map t ↦ (H(B)−t(B))_B, which gives the values of g_t at the corners, is affine and one-to-one, so the tight guarantees form a set of the same dimension. With no objects, m=0, only the zero guarantee exists and the dimension is 0.)
*At most 2^(m−1).* T is a finite union of polytopes, one for each assignment to every B of a division π(B) containing B with t-sum 0. In such a polytope consider the equations of π(B) for all |B|>m/2, and, for even m, of π(A) for one set A from each complementary pair with |A|=m/2. A division contains at most one set larger than m/2, and if it does it contains none of size m/2. If it contains A with |A|=m/2, any other part of size m/2 is M∖A. So each equation contains, with coefficient 1, a variable (B or the chosen A) that appears in none of the other equations. The 2^(m−1) equations are independent, so the polytope has dimension at most 2^m−2^(m−1).
*Attained.* m ≤ 2: Corollaries A2 and A3 give dimension m=2^(m−1). m ≥ 3: let ψ(0)=0, ψ(m)=m, ψ(k)=k−d for 1≤k<m/2, ψ(m/2)=m/2, ψ(k)=k+d for m/2<k<m, with 0<d<1/2. Then ψ(k)+ψ(m−k)=m and ψ has positive increments. For j,k ≥1 with j+k<m, ψ(j)+ψ(k)<ψ(j+k): write ψ(k)=k+e(k), e∈{−d,0,d}; at most one of j,k is ≥ m/2. If neither is, e(j)+e(k)=−2d<−d ≤ e(j+k). If one is, say j, then e(j)+e(k) ≤ d−d=0<d=e(j+k). Take u(B)=ηψ(|B|) with η>0 small enough that all increments are strictly between 0 and min H_a, and t=u−u(M)/n. Divisions with exactly two nonempty parts, or the single part M, have t-sum 0. Divisions with three or more nonempty parts have strictly negative sum (merge parts until two are left). So every t near this one with t(∅)=−u(M)/n and u(B)+u(M∖B)=u(M), where u=t−t(∅), satisfies (i)–(iii). Its free parameters are u(M) and one value for each of the 2^(m−1)−1 complementary pairs other than {∅,M}: in total 2^(m−1). Splitting guarantees are parametrised by p, dimension m. ∎

**Lower guarantees and chores.** For additive utilities, Σ_i(1/n)Σ_a x_i^a ≤ W, and any lower guarantee ℓ has nℓ(x) ≤ W(x,..,x)=Σ_a x^a. So Σ_a x^a/n is the only tight lower guarantee, and it splits. For chores with costs z^a in [0,H_a], total cost Σ_a min_i z_i^a = H(M)−Σ_a max_i(H_a−z_i^a). So ℓ is a tight lower guarantee iff g(x)=H(M)/n−ℓ(H−x) is a tight upper guarantee above, and g splits iff ℓ does.

---
## B. Two agents, submodular components (README.md)

X=Π_k I_k with finitely many components, I_k nonempty compact intervals (possibly single points), W(x,y)=ΣW_k(x^k,y^k), each W_k symmetric, continuous and submodular: W_k(P)+W_k(Q) ≥ W_k(P∧Q)+W_k(P∨Q) for all P,Q in I_k², with coordinatewise minimum and maximum.

**Reduction.** Put D_k(x,y)=2W_k(x,y)−W_k(x,x)−W_k(y,y) and D=ΣD_k. g is tight for W iff f(x)=2g(x)−W(x,x) is tight for f(x)+f(y) ≥ D(x,y), and g splits into functions of single components iff f does. If g=Σg_k is tight for W, constants can be chosen so that every g_k is tight for W_k: with f=Σf_k, valid means Σ_k[f_k(x^k)+f_k(y^k)−D_k(x^k,y^k)] ≥ 0 for all x,y. Let e_k=inf(f_k(x)+f_k(y)−D_k(x,y)); then Σe_k ≥ 0. Replace f_k by f_k−e_k/2. Each is valid for D_k and their sum is ≤ f, so Σe_k=0 by tightness. If some f_k could be lowered, so could f. So "splits" means the same thing whether or not the parts are required to be tight.

**Properties of D_k.** (a) D_k(x,x)=0, D_k ≥ 0 (submodularity at (x,y),(y,x)). (b) For x ≤ y ≤ z, D_k(x,z)−D_k(x,y)−D_k(y,z)=2[W_k(x,z)+W_k(y,y)−W_k(x,y)−W_k(y,z)] ≥ 0 (submodularity at (x,z),(y,y)). (c) If equality holds in (b) for all x≤y≤z, then with θ(x)=D_k(min I_k,x), nondecreasing and continuous, D_k(x,y)=|θ(x)−θ(y)|. (d) D_k≡0 iff W_k is trivial, with u(x)=W_k(x,x)/2. D_k=|θ(x)−θ(y)| with θ nondecreasing iff W_k is max-type: in one direction W_k=½[W_k(x,x)+W_k(y,y)−θ(x)−θ(y)]+max(θ(x),θ(y)); in the other W_k=u(x)+u(y)+max(v(x),v(y)) gives D_k=|v(x)−v(y)|.
So a component is either trivial, or nontrivial max-type, or there are x<y<z with D_k(x,z)=D_k(x,y)+D_k(y,z)+2γ, γ>0 ("type N").

**Splitting holds in the listed cases.** Let f be tight for D.
*Irrelevant coordinates.* Suppose D depends on x only through q(x). Put f̄(x)=inf{f(x'):q(x')=q(x)}. For x',y' with the same q-values as x,y, f(x')+f(y') ≥ D(x,y); take infima over x' and y': f̄ is valid. The infima are finite, because 2f(x) ≥ D(x,x)=0 gives f ≥ 0. f̄ ≤ f, so f=f̄ depends only on q(x), say f=φ∘q. The function φ is tight on the image q(X) for the distance that D induces there: a smaller valid function ψ on q(X) would give the smaller valid function ψ∘q on X.
*No nontrivial component:* D=0, so validity means f ≥ 0 and the tight f is 0, which splits.
*Exactly one nontrivial component j:* q(x)=x^j, so f=f_j(x^j)+0.
*Exactly two nontrivial, both max-type:* q(x)=(θ_1(x^1),θ_2(x^2)) ranges over a box [0,H_1]×[0,H_2] with H_i>0, and D is the l1 distance. For W=max+max on that box, the Reduction sends a guarantee g to 2g(z)−z_1−z_2, and its D is the same l1 distance. So g(z)=(φ(z)+z_1+z_2)/2 is a tight upper guarantee in part A with n=m=2. By A3, g splits, hence so does φ, and f is a sum of a function of θ_1(x^1) and a function of θ_2(x^2). ∎

**Splitting fails in all other cases.** By F4 it is enough to find a finite S ⊂ X and a tight f on S that is not a sum of functions of single components on S: if the extension split on X, its restriction would split on S. Coordinates not mentioned below are held fixed on S, so they contribute 0 to D.

*Case 1: at least three nontrivial components, all max-type.* Pick in three of them pairs s_k<s_k' with h_k=D_k(s_k,s_k')>0. S is the product of the three pairs, and D on S is the l1 distance on the corners of the box Π[0,h_k]. That is part A with n=2, m=3 and X the set of eight corners. A4 gives a tight guarantee g on these corners with t−t(∅) not additive, hence not splitting. By the Reduction f(z)=2g(z)−z_1−z_2−z_3 is tight for D on S, and it does not split either.

*Case 2: some component is of type N and another is nontrivial.* These cases exhaust what is left. Let the type-N component have x<y<z, α=D(x,y), β=D(y,z), D(x,z)=α+β+2γ, with α,β ≥ 0, γ>0. In the other component pick s_0,s_1 with distance δ>0. S={x,y,z}×{s_0,s_1}. Let e=min(γ,δ)/2, σ_0=+1, σ_1=−1, P=α+γ+δ/2, Q=β+γ+δ/2 and
f(x,s_i)=P+σ_i e, f(z,s_i)=Q+σ_i e, f(y,s_i)=δ/2−σ_i e.
All pairs, using 2e ≤ γ and 2e ≤ δ:
- a point with itself (D=0): f ≥ δ/2−e ≥ 0.
- (x,s_0),(x,s_1): 2P ≥ δ. Same for z with Q. (y,s_0),(y,s_1): sum δ = D, **equality**.
- (x,s_i),(z,s_i): P+Q+2σ_i e ≥ α+β+2γ+δ−δ = D.
- (x,s_i),(z,s_j), i≠j: P+Q=α+β+2γ+δ = D, **equality**.
- (x,s_i),(y,s_i): P+δ/2 ≥ α = D.
- (x,s_i),(y,s_j), i≠j: P+δ/2+2σ_i e ≥ α+γ+δ−2e ≥ α+δ = D.
- z with y: the same with Q, β.
So f is valid and each of the six points is in an equality pair; f is tight by F2. But [f(x,s_0)−f(x,s_1)]−[f(y,s_0)−f(y,s_1)]=2e+2e=4e>0, so f is not a sum of functions of the two components. ∎

**Supermodular mirror.** If all W_k are supermodular, −W_k are submodular, and ℓ is a tight lower guarantee of W iff −ℓ is a tight upper guarantee of −W.

**Other side.** For submodular W_k, D ≥ 0, so W(x,x)/2+W(y,y)/2 ≤ W(x,y), and W(x,x)/2 is the only tight lower guarantee. It is ΣW_k(x^k,x^k)/2.

**Ranked types.** Let W_k=w_1(max)+w_2(min) and v=w_1−w_2. For x ≤ y, D_k(x,y)=v(y)−v(x). If W_k is submodular this is ≥ 0 by (a), so v is nondecreasing. Conversely let v be nondecreasing. Then W_k(x,y)=w_2(x)+w_2(y)+max(v(x),v(y)). For a ≤ b the difference max(v(b),v(t))−max(v(a),v(t)) is nonincreasing in t, so W_k is submodular. So W_k is submodular iff v is nondecreasing, and then D_k(x,y)=|v(x)−v(y)| and W_k is max-type.

**Strictly concave C(x+y).** Let I_k have more than one point and let C be continuous and strictly concave on the interval of sums. For a<b the difference C(b+t)−C(a+t) is nonincreasing in t, so W_k=C(x+y) is submodular. Also D(x,z)−D(x,y)−D(y,z)=2[C(x+z)+C(2y)−C(x+y)−C(y+z)]>0 for x<y<z. The four arguments satisfy (x+z)+(2y)=(x+y)+(y+z), and x+z, 2y both lie strictly between x+y and y+z. Strict concavity gives the strict inequality. So it is type N. Two such components, or one of them and an object with at least two possible values, are therefore in Case 2. (On a single point every component is trivial.)

For the supermodular mirror, −W_k max-type means W_k(x,y)=u(x)+u(y)−max(v(x),v(y)) = [u(x)−v(x)]+[u(y)−v(y)]+min(v(x),v(y)), a "min-type" component. Ranked types with v=w_1−w_2 nonincreasing are supermodular and of this kind.

**What was known for finitely many types.** For a finite set V of types, D is a *distance function* in the sense of H. Hirai, "A geometric study of the split decomposition" (2006), Section 4: symmetric, nonnegative, zero on the diagonal, with no triangle inequality required. He puts P(d)={p: p(i)+p(j) ≥ d(i,j)} and calls d=d_1+d_2 *coherent* if P(d)=P(d_1)+P(d_2), after Bandelt and Dress. This is our question. If D=ΣD_k is coherent, a tight f is a sum of f_k in P(D_k). Each f_k is tight, since otherwise f could be lowered, and so depends on x^k only. Conversely, suppose every tight f splits. Any p in P(D) lies above a tight f=Σf_k, and adding p−f to f_1 shows p in ΣP(D_k).

For disjoint sets A, B of types let S_{A|B} be the distance that is 1 between A and B and 0 otherwise. His Theorem 4.7 says that d has a unique coherent decomposition Σ d_S·S + (a rest without such parts), with weights d_S given by an explicit formula. His Theorem 4.13 says that Σλ_S·S is coherent with exactly these weights if the collection of the S is "weakly compatible", a condition on at most three of the S and four points. Our cases on finite sets follow:
- *Two max-type components.* On a finite chain |θ(x)−θ(y)| is a positive combination of the S_{A|B} that cut the chain in two places A={≤c}, B={>c}. Two families of nested cuts are weakly compatible: of any three cuts two are nested, and the forbidden pattern needs three cuts that cross pairwise. So D is coherent.
- *Three nontrivial max-type components.* On the eight corners the three coordinate cuts show the forbidden pattern at the points 000, 011, 101, 110. So D is not coherent.
- *A type-N component and another nontrivial one.* On the six types of Case 2, if D were coherent the cut A={s=s_0}, B={s=s_1} would have weight at least δ. His formula gives at most ½[D(a,b)+D(a,c)−D(b,c)]=δ−γ, with a=(y,s_0), b=(x,s_1), c=(z,s_1). So D is not coherent.

With F4 the two negative cases carry over from finite sets to intervals. So for two agents the content of part B on finite sets is a consequence of Hirai's theorems. In the parts we read (Section 4) he does not discuss guarantees, products of types or this classification. What part B adds is the translation, the positive cases on intervals and a proof that does not need his theory.
