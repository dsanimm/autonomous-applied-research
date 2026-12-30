# Proofs

## Setting
Steps i=1..n, length h_i>0, price p_i (any sign). c_i∈[0,C], d_i∈[0,D] are average grid-side charge and discharge power. SoC is measured in grid-side charge units: x = energy/η_c, capacity S = E/η_c > 0, and
x_i = x_{i-1} + h_i (c_i − d_i/η), 0 ≤ x_i ≤ S, x_0 given in [0,S], η=η_cη_d∈(0,1).
End condition: free, x_n ≥ x_T with x_T ≤ x_0, or x_n = x_0. Profit Σ p_i h_i (d_i − c_i).
- V_sep: only the constraints above. V_sh: additionally c_i/C + d_i/D ≤ 1.
- V_sw: true battery that may switch mode finitely often inside a step, never does both at once, keeps SoC in [0,S] at every instant, and is paid p_i on the net energy of step i.
- V_hold: one mode for the whole of each step (c_i d_i = 0).
V_hold ≤ V_sw ≤ V_sh ≤ V_sep. (V_sw ≤ V_sh: the time spent charging is at least h_i c_i/C, discharging at least h_i d_i/D, and they sum to at most h_i.) c=d=0 is feasible, so all values are ≥ 0.

Put k = 1/η − 1 > 0, θ = ηC/D, ρ = 1 + min(θ,1/θ) ∈ (1,2].

## Theorem 1. V_sep ≤ ρ V_sh.
Scale power so C=1, D=r; θ=η/r. Profit depends only on net output q_i = d_i − c_i ∈ [−1,r]. It suffices: **if q is the net output of a separate-limit schedule, q/ρ is the net output of a shared-limit schedule** (same x_0, same end condition).

*Rates.* For given q the SoC rate c − d/η equals −q − k d = −q/η − k c. Its range is an interval.
- Highest rate (c or d zero): U(q) = −q for q≤0, −q/η for q≥0, in both models. U(q/ρ)=U(q)/ρ.
- Lowest rate, separate limits: d as large as d≤r, c=d−q≤1 allow, so L(q) = max(−q − kr, −q/η − k).
- Lowest rate, shared limit: c + d/r = 1 with d=c+q gives d=(1+q)r/(1+r), so l(q) = −q − k(1+q)H, H = r/(1+r), when that gives c≥0 and d≥0, i.e. −1≤q≤r. Hence l(q/ρ) = −μq − kH with μ = (1+kH)/ρ.

*Lemma.* With λ = 1/(1+r) if r ≤ η and λ = r/(1+r) if r ≥ η, we have 0<λ<1 and l(q/ρ) ≤ λ L(q).
1 + kH = (1+r+kr)/(1+r) = (1 + r/η)/(1+r).
 - r ≤ η: ρ = 1 + r/η, so μ = 1/(1+r) = λ. Then λ(−q − kr) = −μq − kr/(1+r) = l(q/ρ).
 - r ≥ η: ρ = 1 + η/r = (r+η)/r and 1 + r/η = (r+η)/η, so μ = r/(η(1+r)) = λ/η. Then λ(−q/η − k) = −μq − kH = l(q/ρ).
 In each case λ times one of the two terms in L equals l(q/ρ), and L is at least that term. ∎

*Feasible tube.* Let u_i = h_i U(q_i/ρ), l_i = h_i l(q_i/ρ), l_i ≤ u_i. Put z_0=y_0=x_0, z_i = max(0, z_{i-1}+l_i), y_i = min(S, y_{i-1}+u_i). If z_i ≤ S and y_i ≥ 0 for all i, the set of SoC values reachable at i with net output q/ρ is exactly [z_i,y_i]: from an interval, adding increments in [l_i,u_i] and intersecting with [0,S] gives [max(0,z+l), min(S,y+u)], nonempty.
 - *Upper edge.* Claim y_i − x_i/ρ ≥ (1−1/ρ)x_0. True at i=0. If y_i=y_{i-1}+u_i, note x_i − x_{i-1} ≤ h_iU(q_i) = ρu_i, so the difference does not fall. If y_i=S, S − x_i/ρ ≥ (1−1/ρ)S ≥ (1−1/ρ)x_0. So y_i ≥ 0.
 - *Lower edge.* Unrolling, z_i is the largest of 0, x_0 + Σ_{j≤i} l_j, and Σ_{s<j≤i} l_j over 1≤s<i. By the lemma Σ_{s<j≤i} l_j ≤ λ Σ_{s<j≤i} h_jL(q_j) ≤ λ(x_i − x_s) ≤ λS ≤ S, and x_0 + λ(x_i − x_0) ≤ S. So z_i ≤ S.
 - *End.* Free: nothing more. x_n ≥ x_T ≤ x_0: y_n ≥ x_T/ρ + (1−1/ρ)x_0 ≥ x_T; take the top of the tube. x_n = x_0: y_n ≥ x_0; and z_n ≤ x_0, since λ(x_0 − x_s) ≤ x_0 and x_0 + λ(x_n − x_0) = x_0. So x_0 is reachable. ∎

*Remark.* Since q/ρ is feasible, the same factor holds for any payoff Σ f_i(q_i) with f_i concave and f_i(0)=0 (for instance a price that moves against the battery).

## Attainment
Constant price −1, end = start, total time T. Then Σh d = ηΣh c and profit = (1−η)Σh c.
Separate: c ≤ min(C, D/η), attained in steady state, so V_sep=(1−η)T min(C,D/η).
Shared: c(1/C + η/D) ≤ 1 on average, attained in steady state, so V_sh=(1−η)T·CD/(D+ηC).
The ratio is min(1+θ, 1+1/θ)=ρ for every T and every η<1. (At η=1 both values are 0.)

*From empty, free end, C=D=P, T ≥ S/P, τ=PT/S.* Σh d = η(Σh c − x_n), profit=(1−η)Σh c + ηx_n.
Separate: Σh c ≤ PT, x_n ≤ S, both attained by charging until full, then c=P, d=ηP. V_sep=(1−η)PT+ηS.
Shared: Σh(c+d) ≤ PT gives Σh c ≤ (PT+ηx_n)/(1+η), attained likewise with x_n=S. V_sh=[(1−η)PT+2ηS]/(1+η).
Average the two regimes within any straddling step, preserving profit and feasibility by convexity. No divisibility is needed.
Ratio (1+η)·[(1−η)τ+η]/[(1−η)τ+2η], which rises to 1+η as τ→∞.

## Theorem 2. V_sw = V_sh.
Take an optimal shared schedule. Split step i into N equal cycles of length δ=h_i/N with δC ≤ S/2 and δD/η ≤ S/2. In each cycle charge at C for time δc_i/C and discharge at D for δd_i/D (total ≤ δ), idle otherwise. SoC at cycle ends lies on the line from x_{i-1} to x_i, so in [0,S]. If the cycle starts at x ≤ S/2, charge first: SoC never exceeds x+δC ≤ S and never falls below the smaller of its two end values. If x > S/2, discharge first: SoC never falls below x−δD/η ≥ 0 and never exceeds the larger end value. Net energy, hence profit, is unchanged. ∎

## Theorem 3 (one mode per step). Equal steps h, x_0=0, free end, Δ = h(C + D/η). If S ≥ 3Δ, V_hold ≥ (1 − 3Δ/S) V_sh.
In energy units Δ/S = h(η_cC + D/η_d)/E = q of the claim.
Take an optimal shared schedule. If p_i ≥ 0 and c_i,d_i>0, lower c_i by ε and d_i by ηε until one is zero: SoC is unchanged and profit does not fall. So both are positive only on a set J of steps with p_i<0. Let s=1−3Δ/S; s·(c,d) has SoC s x ∈ [0, S−3Δ]. Outside J use (s c_i, s d_i), one mode. On J, in time order, let w be the new SoC minus s x:
 - *Phase 1*, while w<Δ: charge at C, no discharge. w rises by h[C − s(c_i − d_i/η)] ∈ [0,Δ]. As p_i<0, step profit −p_i hC ≥ −p_i h s(c_i−d_i). At the end w∈[Δ,2Δ); if phase 1 never ends, 0≤w<Δ throughout and we are done.
 - *Phase 2*, the remaining steps j=1..m of J: put α_j=s c_j/C, β_j=s d_j/D, α_j+β_j ≤ s<1. Consider (a,b)≥0 with a_j+b_j ≤ 1 for each j and every prefix sum of a, and of b, between the floor and ceiling of the matching prefix sum of α, β. The row sets {a_j,b_j} are disjoint, and the prefix sets form a second laminar family. The incidence matrix of the union of two laminar families is totally unimodular (Edmonds; Schrijver, *Combinatorial Optimization*, Thm 41.11), so this bounded polytope has 0/1 vertices, and (α,β) is a convex combination of them. For a vertex, charge at C when a_j=1, discharge at D when b_j=1, else idle. Prefix sums differ from those of (α,β) by less than 1, so SoC differs by less than Δ, and w stays in (0,3Δ). SoC at step ends is in [0,S], and it is monotone inside a step. Averaged with the convex weights, profit equals s times the shared profit of these steps, so some vertex earns at least that.
Summing, total profit ≥ s V_sh. ∎

*No bound without a size condition.* For constant price −1, free end, start empty: with n steps of length h and S→0, V_hold ≤ nS → 0 (each charge step buys at most S) while V_sh ≥ (1−η)nh·CD/(D+ηC).
