# Proofs

Setting: P finite, n=|P|≥2, c(∅)=0, c monotone and subadditive (so c≥0). Write x(S)=Σ_{i∈S}x_i and call x(S)−c(S) the *overcharge* of S. N lexicographically maximises the non-decreasingly sorted vector (c(S)−x(S))_S over x(P)=c(P). H does the same over x(P)=V_h, where V_h=max{z(P): z(S)≤c(S) for all S}.

A *set-covering game* is given by listed sets with costs; c(S) is the least cost of listed sets whose union contains S. It is monotone and subadditive. Conversely every monotone subadditive game is one (list every coalition at its own cost).

## Lemma 1 (certificate)
Let 𝓛 be a family of proper nonempty sets whose incidence vectors span R^P, with weights λ_S>0 and Σ_{S∈𝓛}λ_S 1_S = 1_P. Suppose x(S)−c(S) ≤ e for every proper nonempty S, with equality on 𝓛.
(a) If e>0 and x(P)=c(P), then N=x.
(b) If e=0 and x(P)≤c(P), then V_h=x(P) and H=x.

Proof. Let z(P)=x(P) with overcharges at most e on 𝓛. Then Σλ_S(z(S)−c(S)) = z(P)−Σλ_S c(S) = x(P)−Σλ_S c(S) = eΣλ_S, so every set of 𝓛 has z(S)=c(S)+e=x(S). The incidence vectors span, so z=x. Hence any other z with that total has largest overcharge above e.
(a) The coalitions ∅ and P have overcharge 0<e, so the smallest entry of the sorted vector is −e for x and below −e for any other z. So x is the nucleolus.
(b) If z(S)≤c(S) for all S, then z(P)=Σλ_S z(S) ≤ Σλ_S c(S) = x(P). Since x itself satisfies all these constraints, V_h=x(P), and by the above x is the only vector attaining it. H lies in that set, because its smallest entry must be at least 0. ∎

## Lemma 2 (upper bound)
For every p: N(p)≥0 and H(p)≤c({p})≤c(P). Hence H(p)−N(p) ≤ c({p}) ≤ c(P).

Proof. H(p)≤c({p}) is one of the constraints on H, and c({p})≤c(P) is monotonicity. Suppose x=N has x_p<0.
- If p∈S and S≠{p}, then c(S)−x(S) > c(S∖p)−x(S∖p), because c(S)≥c(S∖p) and −x_p>0.
- c({p})−x_p>0, while c(P∖p)−x(P∖p) ≤ c(P)−x(P)+x_p = x_p < 0. The entries of ∅ and P are 0.

So every coalition with the smallest entry avoids p and is nonempty. Raise x_p by δ(n−1) and lower every other coordinate by δ. The total is unchanged and every nonempty coalition avoiding p gains at least δ. For small δ the smallest entry rises, contradicting optimality. ∎

## Family A (claim 2): m≥6, players p, a, b, ℓ_1..ℓ_m
Listed sets: {a,b,ℓ_i} at cost 8 (each i); P∖a and P∖b at cost m+2; P∖ℓ_i at cost m+6 (each i); {p} at cost m−2.

**c(P)=m+10.** P∖a with {a,b,ℓ_1} covers P at cost m+10. Call P∖a, P∖b, P∖ℓ_i big. No big set covers P, and a big set with {p} still misses a player. A cover containing a big set therefore needs a second listed set other than {p}; all of these cost at least 8 (here m+2≥8), so it costs at least m+10. A cover without big sets needs all m triples and {p}, costing 9m−2≥m+10.

**Weights.** Give {a,b,ℓ_i} and P∖ℓ_i weight 1/(3m) each, and P∖a, P∖b weight 1/3 each. Sums: a and b get 1/3+1/3+1/3=1; p gets 2/3+1/3=1; ℓ_i gets 1/(3m)+2/3+(m−1)/(3m)=1.

**Span.** If u has u(S)=0 on all four kinds of set, then u(P)=u_a=u_b=u_{ℓ_i} for all i (from the big sets), and the triples give 3u(P)=0. So u_a=u_b=u_{ℓ_i}=0 and u_p=u(P)=0.

**N=(p:0; a,b:5; ℓ_i:1).** The total is m+10=c(P). Overcharges: triples 11−8=3; P∖a and P∖b: 5+m−(m+2)=3; P∖ℓ_i: 10+m−1−(m+6)=3. For any other nonempty S≠P take an optimal cover. Since x_p=0, removing {p} from the cover and p from S (if p was covered only by {p}) does not lower the overcharge; if nothing remains, the overcharge is −(m−2)<0. If one set remains, S lies inside it and its overcharge is at most 3. If k triples remain, x(S)≤10+k and the cost is 8k, so the overcharge is at most 10−7k≤3. If a big set and at least one more set remain, the cost is at least m+10≥x(S), so the overcharge is at most 0. Lemma 1(a) applies with e=3.

**H=(p:m−2; a,b:4; ℓ_i:0).** The total is m+6. Triples: 8. P∖a and P∖b: m−2+4=m+2. P∖ℓ_i: m−2+8=m+6. {p}: m−2. Each listed set is charged exactly its cost and H≥0, so every coalition is charged at most the cost of any cover. Lemma 1(b) applies.

Thus N(p)=0, H(p)=c({p})=m−2, and c(P)−V_h=4. The ratio (H(p)−N(p))/c(P)=(m−2)/(m+10) tends to 1, and (H(p)−N(p))/(c(P)−V_h)=(m−2)/4 is unbounded. With Lemma 2, neither constant 1 can be lowered.

Here c(P∖p)=m+10=c(P) as well: the m triples cost 8m≥m+10, and a big set again needs a second set of cost at least 8.

## Family B (claim 1; five players at m=3): m≥3, players p, q, ℓ_1..ℓ_m
Listed sets: {q,ℓ_i} at cost 6; P∖i at cost 4m−2 for every i≠p; {p} at cost m−2.

**c(P)=4m+4.** P∖q with {q,ℓ_1} costs 4m+4. A cover with a big set P∖i needs a second set other than {p}, of cost at least 6. A cover without one costs 6m+m−2≥4m+4. Without {p}, the m pairs cover P∖p at 6m≥4m+4, so c(P∖p)=4m+4 too.

**Weights.** {q,ℓ_i} and P∖ℓ_i get 1/(2m) each, P∖q gets 1/2. Sums: q gets 1/2+1/2; p gets 1/2+1/2; ℓ_i gets 1/(2m)+1/2+(m−1)/(2m)=1. **Span.** u=0 on these sets gives u_q=u_{ℓ_i}=u(P), then 2u(P)=0, so u=0.

**N=(p:0; all others 4).** The total is 4(m+1)=c(P). Overcharges: 8−6=2 and 4m−(4m−2)=2. Other S, as before: k pairs give at most 4(k+1)−6k=4−2k≤2; a big set and another set cost at least 4m+4≥x(S). Lemma 1(a) with e=2.

**H=(p:m−2; all others 3).** Pairs 6, P∖i: m−2+3m=4m−2, {p}: m−2. All listed sets are charged exactly their cost, so Lemma 1(b) applies.

For m=3: five players, pairs cost 6, the four sets P∖i cost 10, {p} costs 1, c(P)=16, N=(0;4,4,4,4), H=(1;3,3,3,3). The total falls by 3.

**Shift.** For d>0 let c'(S)=c(S)+d if p∈S and c'(S)=c(S) otherwise. c' is monotone, and it is subadditive because at most one of two disjoint sets contains p. Replacing x by x+d·1_p leaves every c(S)−x(S) unchanged and raises c(P) and V_h by d. So N'(p)=d and H'(p)=1+d (m=3), with ratio 1+1/d. Removing p from a shifted game lowers the total cost by exactly d, since c'(P)=c(P)+d and c'(P∖p)=c(P∖p)=c(P). In the unshifted games of families A and B and in the equal-cost game below, removing p leaves the total cost unchanged. ∎

## Equal costs (claim 3): players 0..6, p=3
Listed sets, each at cost 1: A={1,5,6}, B={3,5,6}, C={0,2,3,5}, D={0,4,6}, E={1,2,4}, G={0,1,3,4}.

**c(P)=3.** A∪B has 4 elements. Two sets covering 7 players need sizes 3 and 4 disjoint, or 4 and 4. The complement of C is {1,4,6}, that of G is {2,5,6}, neither is listed, and |C∪G|=6. B, E, G cover P. Also c(P∖3)=3: for each listed set, the rest of {0,1,2,4,5,6} is
A:{0,2,4}, B:{0,1,2,4}, C:{1,4,6}, D:{1,2,5}, E:{0,5,6}, G:{2,5,6}, and none lies inside a listed set.

**N=(1/2 for every player except 3, and 0 for player 3).** The total is 3. Each listed set contains at most three players other than 3, so cost-1 coalitions have overcharge at most 1/2. A cost-2 coalition does not contain all of {0,1,2,4,5,6}, so x(S)≤5/2 and the overcharge is at most 1/2. Cost-3 coalitions have overcharge at most 0. So e=1/2.
Weights in tenths: P∖0:2, P∖1:2, P∖2:1, P∖4:2, P∖6:1, W={0,1,2,4,6}:1, and A, C, D, E, G: 1 each. Costs: P∖0⊂B∪E, P∖1⊂C∪D, P∖2⊂A∪G, P∖4⊂A∪C, P∖6⊂C∪G, W⊂D∪E, all 2. Each has x=5/2, and A, C, D, E, G have x=3/2, so all overcharges are 1/2.
Balance: the five P∖i sum to 8.
- 0: 8−2+1(W)+3(C,D,G)=10
- 1: 8−2+1+3(A,E,G)=10
- 2: 8−1+1+2(C,E)=10
- 3: 8+2(C,G)=10
- 4: 8−2+1+3(D,E,G)=10
- 5: 8+2(A,C)=10
- 6: 8−1+1+2(A,D)=10

Span: u=0 on these sets gives u_0=u_1=u_2=u_4=u_6=u(P). W gives 5u(P)=0, so these are 0. Then A gives u_5=0 and C gives u_3=0. Lemma 1(a) applies.

**H=(1,2,3,2,1,0,4)/6.** In sixths: A=2+0+4, B=2+0+4, C=1+3+2+0, D=1+1+4, E=2+3+1, G=1+2+2+1, all equal 6. So H≥0 charges each listed set exactly 1. Also {1,6} is charged 1 and costs 1.
Weights: A 1/6, {1,6} 1/6, B 1/3, C 1/2, D 1/3, E 1/2, G 1/6. Balance:
- 0: 1/2+1/3+1/6=1
- 1: 1/6+1/6+1/2+1/6=1
- 2: 1/2+1/2=1
- 3: 1/3+1/2+1/6=1
- 4: 1/3+1/2+1/6=1
- 5: 1/6+1/3+1/2=1
- 6: 1/6+1/6+1/3+1/3=1

Span: A and {1,6} give u_5=0 and u_6=−u_1. B gives u_3=−u_6=u_1. C gives u_0+u_2=−u_1. D gives u_0+u_4=u_1. E gives u_2+u_4=−u_1. Adding C and D and subtracting E: 2u_0=−u_1+u_1+u_1=u_1, so u_0=u_1/2, u_4=u_1/2, u_2=−3u_1/2. G gives u_1/2+u_1+u_1+u_1/2=3u_1=0. So u=0. Lemma 1(b) gives V_h=13/6.

Hence N(3)=0 and H(3)=1/3.

**Routing form.** Put all customers at one point at distance 1/2 from the depot, with distance 0 between customers, and allow a tour exactly when its customers lie in a listed set. Every tour costs 1, so the routing game is this covering game.

## At most four players (claim 4, computer-assisted)
Statement: for n≤4 and every p, H(p)≤N(p). If V_h=c(P) the two coincide, so assume V_h<c(P).

*Level structure.* N can be computed by successive linear programs: minimise the largest overcharge e_1 over proper nonempty sets, fix sets with positive dual weight as tight, then repeat with e_2 over the sets whose incidence vectors lie outside the span of the fixed ones, until the span is everything. At each level the dual has a basic optimal solution, whose support is a minimal family with a strictly positive combination lying in the span of the sets fixed so far (at level 1, a minimal balanced collection). Call such a family a *positive circuit*. So N is described by a finite sequence of such families. H is described in the same way, with first level overcharge 0 and no constraint from P, since V_h<c(P).

*Reductions.* V_h<c(P) gives e_1>0. Two disjoint sets S, T that are both tight for N at level 1 are impossible: if S∪T≠P its overcharge is at least 2e_1>e_1; if S∪T=P then c(P)=x(P)=c(S)+c(T)+2e_1>c(P). A first-level family for H cannot partition P, since then V_h=Σc(S)≥c(P). By relabelling, p is fixed and branches for N are taken up to permutations of the other players.

*Listing the branches exactly.* Let F be the matrix whose rows are 1_P and the incidence vectors fixed so far, and let the columns of K be a rational basis of {x: Fx=0}. An incidence vector a lies in the span of the fixed ones exactly when aK=0. Drop those sets and write v_S=1_S K≠0 for the others. A family C has a combination Σλ_S 1_S in the span exactly when Σλ_S v_S=0. Let R(C) be the space of all such λ.

C is a positive circuit if and only if R(C) is a line spanned by a vector with all entries strictly positive.
- Suppose C is a positive circuit with λ>0 in R(C), and R(C) also contains μ not proportional to λ. Changing the sign of μ if needed, μ has a negative entry. Increase t from 0 until λ+tμ first has a zero entry. This vector is nonnegative, is not zero because μ is not proportional to λ, and has smaller support. So C was not minimal, a contradiction.
- Conversely let R(C) be such a line. A positive combination on a smaller nonempty family would be a nonzero element of R(C) with a zero entry, which the line does not contain. So C is minimal.

If R(C) is a line, the |C| vectors v_S have rank |C|−1, which is at most the number of columns of K. Also |C|≥2, since v_S≠0. So it is enough to test all families of 2 up to 1+(number of columns of K) sets, append each circuit found to the fixed sets, and repeat until the fixed sets have full rank. small4.py does this in rational arithmetic. It finds 1, 14 and 1,652 complete sequences for n=2, 3, 4. After the reductions above, 0, 1 and 23 remain for N, and 0, 1 and 117 for H.

*Check.* For every pair (branch for N, branch for H), small4.py maximises H(p)−N(p) over all monotone subadditive c with c(P)≤1, subject to the tightness and inequalities of both branches. Every true pair (N,H) is feasible for its branch pair, so a maximum of 0 proves the statement. There are no pairs for n=2, 1 for n=3 and 23·117=2,691 for n=4. Each maximum is 0. For each, the dual multipliers were rounded to fractions and the identity N(p)−H(p)=Σ(nonnegative multiplier)·(constraint slack) was checked in exact arithmetic with no use of c(P)≤1. The ranks that decide which sets lie in the span of the fixed ones are exact too. Floating point is used only to propose the dual multipliers. The counts of minimal balanced collections excluding {P} (1, 5, 41) match the published sequence as I remember it. As a control, verify.py applies the same program to the seven sets that are tight for both N and H in family B with five players ({q,ℓ_i} and P∖i for i≠p). It returns a gap of 1/16, which family B divided by 16 attains. So the program does find a positive gap where there is one. These seven sets are not a minimal family, so this tests the program and is not itself a branch.
