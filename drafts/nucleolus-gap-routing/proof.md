# Setting

P is a finite player set and c a cost function with c(∅)=0. For an allocation y, y(S)=Σ_{i∈S} y_i, and the violation is e(S)=y(S)−c(S) (minus the excess). N is the nucleolus: it lexicographically minimises the decreasingly sorted violations subject to y(P)=c(P). N_h, the happy nucleolus, does the same subject to y(P)=V_h, where V_h = max{z(P): z(S)≤c(S) for all S}. "Proper" means S≠∅,P. The coalitions ∅ and P have constant violation, so only proper coalitions matter.

Routing game with capacity Q: a depot o, symmetric distances w≥0, and tours that start and end at the depot. Every set of at most Q players may share a tour, and the number of tours is unlimited. (A general vehicle routing game can forbid further combinations of players. Theorem A does not cover those, because its proof exchanges two players between tours.) c(S) is the least total length of tours that together visit S. d_i is the distance from the depot to i. Unless stated otherwise w satisfies the triangle inequality, so c({i})=2d_i, and c(S) is a minimum over partitions of S into tours. Such c is monotone and subadditive. Co-located players (distance 0) are allowed.

LP duality: V_h = min{Σλ_S c(S): λ≥0, Σ_{S∋i}λ_S=1 for all i}. (Dual of a maximum with free z, hence equality constraints.) If the core is non-empty then V_h=c(P) and N=N_h.

**Lemma 0 (standard).** Let y be N or N_h. For players i≠j let s_ij = max{e(S): i∈S, j∉S}. Then s_ij=s_ji.
Proof. Suppose s_ij>s_ji. Move δ>0 from y_i to y_j. y(P) is unchanged, and only coalitions separating i and j change. Those containing i only drop by δ. Those containing j only rise by δ, and for small δ stay below s_ij−δ. So among coalitions whose violation changes, the largest old value s_ij is replaced by smaller values. The sorted vector strictly improves, a contradiction. ∎

# Theorem A. Capacity 2, triangle inequality: c({p})/2 ≤ N(p) ≤ c({p}) and c({p})/2 ≤ N_h(p) ≤ c({p}) for every p

Consequently 1/2 ≤ N_h(p)/N(p) ≤ 2 when c({p})>0, and |N_h(p)−N(p)| ≤ c({p})/2.

Let n=|P|.
*n=1:* both equal c({p}).
*n=2, P={p,q}:* by subadditivity the core is non-empty, so N=N_h=y. Lemma 0 gives y_p−c(p)=y_q−c(q), hence y_p=(c(P)+c(p)−c(q))/2. Monotonicity c(P)≥c(q) gives y_p≥c(p)/2, and subadditivity gives y_p≤c(p).

*n≥3.* Let y be N or N_h, and D the maximum violation over proper coalitions. Call a proper S tight if e(S)=D.

**(1) D≥0 and e(P)≤0.** Suppose y=N and the core is empty. Then e(P)=0 and some proper coalition has positive violation, so D>0. Otherwise y=N_h (if the core is non-empty, N=N_h). Then e≤0 everywhere. Take an optimal dual λ. Σλ_S e(S)=y(P)−V_h=0, so e(S)=0 whenever λ_S>0. If some such S is proper, D=0. If only S=P occurs, then V_h=c(P). Partition P into optimal tours T_1,…,T_r; r≥2 because n≥3 and Q=2. Then Σe(T_j)=y(P)−c(P)=0 with all terms ≤0, so e(T_j)=0 and D=0.

**(2) Every player lies in a tight coalition, and for every player there is a tight coalition avoiding it.** Let S be tight. If i∉S, take j∈S: s_ji=D, so s_ij=D by Lemma 0, giving a tight coalition containing i. If i∈S, take j∉S: s_ij=D, so s_ji=D, giving a tight coalition avoiding i.

**(3) Upper bound.** N_h(p)≤c(p) by definition. Let y=N with empty core (D>0) and suppose y_p>c(p). By (2) take a tight S∌p. Subadditivity gives e(S∪p) ≥ D+y_p−c(p) > D. So S∪p is not proper, i.e. S∪p=P. But e(P)=0<D, a contradiction.

**(4) Lower bound.** Write d=d_p, c(p)=2d, and suppose y_p<d. By (2) take a tight S1∋p and an optimal partition of S1 into singles and pairs.

If p is a single in it, then e(S1∖p) ≥ D−y_p+2d > D (as 2d≥d>y_p). S1∖p is proper or empty, and e(∅)=0≤D: a contradiction. So p is paired with some r in S1.

Let α=s_pr, attained by S2 with p∈S2, r∉S2. Take an optimal partition of S2. Put S1'=S1∖{p,r} and S2'=(S2∖p)∪r. Counting players, y(S1')+y(S2')=y(S1)+y(S2)−2y_p. For the costs:

- p single in S2: c(S1')+c(S2') ≤ c(S1)+c(S2) − c(pr) − c(p) + c(r). Here c(pr)−c(r) = d_p+d_r+w_pr−2d_r ≥ 0, so the sum falls by at least c(p)=2d.
- p paired with q in S2 (q≠r): replace the pair pq by rq. The sum falls by at least c(pr)+c(pq)−c(rq) = 2d_p + w_pr + w_pq − w_rq ≥ 2d.

So e(S1')+e(S2') ≥ D+α+2d−2y_p > D+α. But S1' avoids p, so it is empty or proper and e(S1')≤D (using D≥0). And S2' contains r and not p, so e(S2')≤s_rp=s_pr=α. Contradiction. ∎

# Method for the examples

Every example consists of *leaf* sites, sometimes one player p, and *side* sites at the end of their own direct line from the depot. Players at a site are co-located. A tour visiting two different lines through the depot splits at the depot into separate tours at no extra cost, so costs add over the leaf part and each side site. N is unique, hence invariant under permuting players within a site, leaf sites, and side sites. So N is given by u (leaf player), z (player p) and g (side player).

**Averaging step.** Suppose coalitions S_i and weights β_i>0, Σβ_i=1, satisfy: for some μ every player type has average coverage Σβ_i·|S_i∩type| = μ·|type|. Then for every symmetric y with y(P)=c(P), Σβ_i e(S_i) = μc(P)−Σβ_i c(S_i) =: e*, the same number for all such y. If some symmetric y* has maximum violation at most e*, then the minimum possible maximum violation is e*. The nucleolus attains it, so e(S_i)=e* for all i at y=N. These linear equations determine N.

# Proposition B. The bounds in Theorem A are attained

**B1: N_h(p)=2N(p).** Q=2, 25 players. p is at distance 1 from the depot. Three leaf sites at distance 1 beyond p (tree metric) hold 3 players each. Three side sites at distance 2 hold 5 players each. A trip visiting j leaf sites costs 2+2j and p can ride along; c(p)=2; a side trip costs 4.

*N_h≡2.* The allocation 2 is happy: a tour serving one player other than p costs ≥4, {p} costs 2, and two-player tours cost ≥4. Every pair inside a site costs 4 and {p} costs 2. These cover every player equally often after weighting, so V_h≤2·25. In a happy allocation with this total, all same-site pairs and {p} are tight. Sites have ≥3 players, so all shares are 2.

*N=(u,z,g)=(3,1,2).* Maximum violation of y*=(3,1,2): let a_i≤3 be the leaf counts, A=Σa_i, π∈{0,1} for p. At least ⌈(A+π)/2⌉ trips and Σ⌈a_i/2⌉ site visits are needed, so c ≥ (A+π)+2Σ⌈a_i/2⌉. The leaf violation is ≤ 3A+π−A−π−2Σ⌈a_i/2⌉ = 2Σ⌊a_i/2⌋ ≤ 6. At a side site with b players it is 2b−4⌈b/2⌉ ≤ 0. So the maximum is ≤6.
Cost of everything: the leaf part costs 22 (≥10+2·6 by the bound; attained by 3 within-site pairs, then the three leftovers and p in two trips, 12+10), and the side sites 3·12=36. Total 58 = 27+1+30 ✓.
Coalitions, each with 4 players from every side site (violation 0 there at y*): S_0 = two players per leaf site (cost 12); S_1 = one full leaf site, p, two from each other (cost 16); S_2 = two full leaf sites, two from the third (18: three pairs, then one trip 6 with both leftovers); S_3 = all leaves and p (22). Weights (0.1, 0.7, 0.1, 0.1). Leaf coverage 6+0.7+0.2+0.3=7.2=0.8·9; p: 0.8; side: 4=0.8·5. So μ=0.8. At y* the leaf violations are 18−12, 22−16, 24−18, 28−22, all 6, so e*=6. Tightness: S_2−S_0 gives 2u=6; S_1−S_0 gives u+z=4. So u=3, z=1. Hence N(p)=1=c(p)/2 and N_h(p)=2. ∎

**B2: N(v)=2N_h(v) for v at T.** Q=2, 13 players: one site T with 3 players and two side sites with 5 each, all at distance 2 on separate lines. A trip within one site costs 4. A trip to two different sites costs 8 and splits into two single-site trips of total cost 8. So a coalition with b players at a site pays 4⌈b/2⌉ for that site, and the costs of the sites add. N_h≡2 as above. Claim u=4, g=2. c(P)=8+24=32=12+20 ✓. Maximum violation of y*: 4a−4⌈a/2⌉≤4 at T, ≤0 elsewhere. S_0 = two from T and 4 from each side site; S_1 = all of T and 4 from each side site; weights 0.6, 0.4. Coverage of T 2.4=0.8·3, side 4=0.8·5. Violations at y*: 8−4=12−8=4=e*. Tightness: S_1−S_0 gives u=4, and the total gives g=2. So N(v)=4=c(v) and N_h(v)=2. ∎

# Theorem C. For every capacity Q≥3 there is a metric routing game with 9Q+1 players and a player p with N(p)=0 and N_h(p)=c({p})>0

**Instance** (a tree metric). p is at distance 1/2 from the depot. Beyond p hang three leaf sites, each at distance (Q−1)/2 from p, with 2Q−1 players each. Three side sites at distance Q/2 on their own lines hold Q+1 players each. A trip visiting j≥1 leaf sites costs 1+(Q−1)j, and p can ride along. {p} costs 1. A side trip costs Q.

**N_h≡1.** Happy: a tour with at most Q players that includes anyone besides p costs ≥Q; {p} costs 1. Each Q-subset of a site costs exactly Q and {p} costs 1, so averaging over Q-subsets gives V_h≤|P|. So V_h=|P|, and in any happy allocation with this total every Q-subset of a site and {p} are tight. Sites have more than Q players, so all shares are 1. In particular N_h(p)=1=c(p).

**N.** Let u=Q/(Q−1), z=0, g=Q(2Q−3)/(Q²−1), and call this y*. Then 1≤g≤Q, since Q²−3Q+1≥0 for Q≥3, and Q(2Q−3)≤Q(Q²−1).

*Step 1: side sites.* b players at a side site violate by bg−Q⌈b/Q⌉. For 1≤b≤Q this is ≤Q(g−1). For b=Q+1 it is (Q+1)g−2Q ≤ Q(g−1) as g≤Q. For b=0 it is 0≤Q(g−1). So at most Q(g−1) per site.

*Step 2: leaf part violates by at most 3Q/(Q−1).* As z=0 and c is monotone, drop p. Consider any service of counts a_1,a_2,a_3 (a_i≤2Q−1) by trips, each player served once, each visit serving at least one player. Leaf i is visited v_i times, Σv_i=v, t trips, s=v−t. The cost is t+(Q−1)v = Qv−s. We need uΣa_i ≤ Qv−s+3Q/(Q−1), i.e.
  Σ_i [a_i−(Q−1)v_i] + (Q−1)s/Q ≤ 3.  (*)
Write a_i = Q−δ_i if v_i=1 and a_i=2Q−1−δ_i if v_i≥2, δ_i≥0. Let X=Σmax(v_i−2,0). The bracket is 0 if v_i=0, 1−δ_i if v_i∈{1,2}, and 1−δ_i−(Q−1)(v_i−2) if v_i≥3. With Δ=Σδ_i, (*) follows from
  Δ+(Q−1)X ≥ (Q−1)s/Q.  (**)
If s=0 this is clear. Let s≥1. The shortfall of a visit is Q minus the number it serves, which is ≥0. A trip with j visits serves ≤Q players, so its shortfalls total ≥(j−1)Q. Summing, total shortfall ≥Qs. Total shortfall at leaf i is v_iQ−a_i, equal to δ_i if v_i=1 and 1+δ_i+(v_i−2)Q if v_i≥2. Hence Qs ≤ Δ+QX+3. Let E=Δ+QX, an integer.
 - E=0: then every v_i≤2, leaves visited once have load Q, and leaves visited twice have loads summing to 2Q−1, each ≤Q, so ≥Q−1. A trip with two visits would carry ≥2Q−2>Q players. So s=0, a contradiction.
 - E≥1: s≤(E+3)/Q≤E/3+1. For E=1, s≤4/3, so s≤1. For E≥2, E−(E/3+1)=(2E−3)/3>0. So s≤E in all cases, and Δ+(Q−1)X ≥ (Q−1)E/Q ≥ (Q−1)s/Q. This is (**).

So the maximum violation of y* is ≤ e° := 3Q/(Q−1)+3Q(g−1).

*Step 3: total.* All leaves with p can be served at cost 6Q (each leaf by loads Q and Q−1, p in a spare seat). By Step 2 applied to all leaf players, the cost is ≥ 3(2Q−1)u−3Q/(Q−1) = 3Q(2Q−2)/(Q−1)=6Q. So c(P)=6Q+3·2Q=12Q. And y*(P)=3(2Q−1)Q/(Q−1)+3Q(2Q−3)/(Q−1)=3Q(4Q−4)/(Q−1)=12Q ✓.

*Step 4: averaging.* Each coalition includes Q players from every side site, plus
 S_0: Q players of every leaf site (leaf cost 3Q);
 S_1: one full leaf site, p, and Q players of each other leaf site (cost at most 2Q+2Q=4Q);
 S_3: all leaf players and p (6Q).
At y* their leaf violations are at least 3(Qu−Q)=3Q/(Q−1); (2Q−1)u−2Q+2(Qu−Q)=Q/(Q−1)+2Q/(Q−1); and 3Q/(Q−1). By Step 2 these are equalities, and the stated costs are exact. All three coalitions have violation e° at y*.
Weights: μ=Q/(Q+1), β_0=1/(Q+1), β_1=3μ/(2(Q−1)), β_3=μ(2Q−5)/(2(Q−1)). All are positive, β_1+β_3=μ, and the sum is 1. Coverage: p: μ. Side: Q=μ(Q+1). Leaf: 3Q+(Q−1)(β_1+3β_3) = 3Q+μ(3+6Q−15)/2 = 3Q+3μ(Q−2) = 3Q[(Q+1)+(Q−2)]/(Q+1) = 3μ(2Q−1) ✓.
So e*=e° and all three are tight at N. S_1−S_0: (Q−1)u+z=Q. S_3−S_1: 2(Q−1)u=2Q. Hence u=Q/(Q−1) and z=0. So N(p)=0. ∎

**Consequences.** Here N_h(p)>0=N(p), so no finite K satisfies N_h(p)≤K·N(p). Also N_h(p)−N(p)=c({p}), the largest difference possible, since N_h(p)≤c({p}) and N≥0 for monotone c with at least two players. (Proof of N≥0. Suppose N(p)<0. Then e(P∖p)=c(P)−c(P∖p)−N(p)>0, so the maximum violation D over proper coalitions is positive. By Lemma 0, as in step (2) of Theorem A, some tight S contains p. S≠{p}, because e({p})=N(p)−c({p})<0<D. So S∖p is proper, and by monotonicity e(S∖p)≥D−N(p)>D, a contradiction.) So monotone subadditive games admit no multiplicative bound, and no additive bound αc({p}) with α<1. Scaling distances makes the absolute difference arbitrarily large.

**Distinct locations.** The co-located players can be separated. Fix ε>0. Give every player, p included, a private new edge of length ε attached at the old position, and move the player to its far end. All locations are now distinct, and the distances still form a tree metric. A tour serving a set T of players walks each of the |T| new edges twice and is otherwise unchanged, so its least length grows by exactly 2ε|T|. As c(S) is a minimum over partitions of S into tours, the new cost is c_ε(S)=c(S)+2ε|S|. Replace each allocation y by y+2ε (add 2ε to every share). Then y(S)−c(S) is unchanged for every S, and both c(P) and V_h grow by 2ε|P|. So both nucleoli simply grow by 2ε in every coordinate: N(p)=2ε and N_h(p)=1+2ε=c_ε({p}). The ratio (1+2ε)/(2ε) is finite and grows without limit as ε→0, and the difference is still c_ε({p})−2ε.

# Proposition D. Theorem A fails without the triangle inequality

Q=2, 40 players, arbitrary nonnegative weights, and, as in the definition of Ebert and Ellerbrock, a tour's walk may use only its own players and the depot. p is at distance 1/2; three leaf sites of 3 players at distance 1 from the depot, 1/2 from p, and 2 from one another (the route through p has length 1, so the triangle inequality fails). Six side sites of 5 players at distance 1, mutual and other distances 2.
*Costs.* {p} costs 1. A trip to one leaf or side site costs 2. A leaf player and p can share a trip at cost 1/2+1/2+1=2. A side player and p cannot gain by sharing: the direct cycle costs 1/2+2+1=7/2, and two separate trips cost 3. Two players at different leaf or side sites cost at least 4 together, the price of two separate trips. A walk may not pass through a third player, so none of these pairs can be shortened further. So some cheapest service uses only single-site trips, with p alone or with one leaf player. Let a coalition have a_i players at leaf site i and b_j at side site j. Without p it costs 2Σ⌈a_i/2⌉+2Σ⌈b_j/2⌉. With p it costs the same if some a_i is odd, since p takes the spare seat there. If all a_i are even it costs 1 more: p alone costs 1, while sharing with a leaf player of site i needs 1+⌈(a_i−1)/2⌉=a_i/2+1 trips to that site, which costs 2 more.
*N_h≡1:* the allocation 1 is happy, since any trip serving someone besides p costs ≥2 and {p} costs 1. Same-site pairs cost 2 and {p} costs 1, so as before all shares are 1.
*N=(2,0,1):* c(P)=3·4+6·6=48=18+0+30 ✓. Maximum violation: 2a−2⌈a/2⌉≤2 per leaf site (p only adds cost), b−2⌈b/2⌉≤0 per side site, so ≤6. Use S_0, S_1, S_3 as in Theorem C with two players for "Q" and four per side site: leaf costs 6, 8, 12, violations 12−6, 14−8, 18−12, all 6. Weights 0.2, 0.6, 0.2: leaf coverage 6+0.6+0.6=7.2=0.8·9, p 0.8, side 4=0.8·5. Tightness: u+z=2 and 2u=4, so z=0. Thus N(p)=0 and N_h(p)=1. ∎
