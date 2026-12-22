# Exact price of anarchy for two vehicle classes that use road space differently

## Setting
A network has roads e and any number of origin-destination pairs. Each pair has a fixed demand of human-driven and of autonomous vehicles (nonatomic). With human flow x and autonomous flow y, road e has delay

  c_e(x,y) = t_e + a_e (κ_e x + y)^{s_e},  t_e, a_e ≥ 0, 1 ≤ s_e ≤ σ, κ_e > 0.   (M1)

This is the first capacity model of Lazar, Coogan and Pedarsani; κ_e is the ratio of road space used by a human-driven car to that used by an autonomous car. Everybody on a road has the same delay. C(z) = Σ_e (x_e+y_e) c_e(z). Networks and demands are finite and every positive demand has a path. In an equilibrium q = (v,w) every vehicle uses a path of least delay; equilibria and optimal routings exist by continuity and compactness. The price of anarchy (PoA) of a class of networks is the supremum of C(q)/C(z) over its networks, equilibria q (the worst one, if several exist) and feasible routings z. If the least cost is 0 the ratio is taken as 1: then every positive demand has a path of roads with t_e = a_e = 0, so every equilibrium costs 0 as well. On a road with a_e = 0 the ratio κ_e is still the physical one.

Classes, for k ≥ 1:
* **two-sided**: 1/k ≤ κ_e ≤ k;
* **one-sided**: 1 ≤ κ_e ≤ k (autonomous cars never need more space). Exchanging the names of the types covers the mirror case;
* **uniform**: κ_e = k on every road.

Zero free-flow delay (t_e = 0) is allowed, as in the authors' own examples. If t_e > 0 is required, the values below are still the suprema, by letting t_e → 0 with the delays of the examples otherwise unchanged (add ε to every road's delay: the equilibrium stays an equilibrium on the parallel networks used here, and both costs change by O(ε)).

Notation: B = (σ+1)^{σ+1}/σ^σ, ξ = σ/(σ+1)^{1+1/σ} = B^{-1/σ}, X0 = (σ+1)^{-1/σ}. Note X0^σ = 1/(σ+1), ξ = X0 σ/(σ+1). For affine delays σ=1, B=4, ξ=1/4, X0=1/2.

## Theorem
1. Two-sided: PoA = 1/(1−kξ) if k^σ ≤ σ+1, and k^σ if k^σ ≥ σ+1. **Affine: 4/(4−k) for k ≤ 2 and k for k ≥ 2.** This part also holds for the authors' second capacity model.
2. One-sided: PoA = max_{V>0} (1+V) / ((kV)^{-σ} + φ(V)), with φ(V) = min_{0≤X≤V} (X^{σ+1} + V − X). **Affine: 4(k+8+4√(5k+4))/(64−k) for k ≤ 6.4; for k ≥ 6.4 it is (1+2V)/(3V²), where V ∈ (0,1/2] solves k = (1+2V)/(V³(2+V)).** It grows as k^{2/3}.
3. Uniform: PoA = max_{V>0} (1+V)/(V + (1+kV)^{-σ}). **Affine: 1 + k/(2√k+1)**, which is the value of the authors' Example 2.

Each value is attained on at most three parallel roads.

## Step 1. Upper-bound lemma
**Lemma 1.** Let 0 < l ≤ κ_e ≤ k < ∞ for all e and ρ > 1. Suppose ρ and p, r ∈ (1, ρ] satisfy
 (a) p^{σ+1} ≤ ρB (p−1)^σ,
 (b) r^{σ+1} ≤ ρB (r−1)^σ,
 (c) p^{σ+1} ≤ ρB (l(r−1))^σ,
 (d) r^{σ+1} ≤ ρB ((p−1)/k)^σ.
Then C(q) ≤ ρ C(z) for every equilibrium q and feasible z.

*Proof.* **Reduction to one road.** Fix the delays c_e(q). At equilibrium each type travels on least-delay paths, and z moves the same demand of that type, so Σ_e c_e(q)(v_e−x_e) ≤ 0 and Σ_e c_e(q)(w_e−y_e) ≤ 0. Hence

 C(q) ≤ C(q) + p Σ c_e(q)(x_e−v_e) + r Σ c_e(q)(y_e−w_e) = Σ_e c_e(q)[p x_e + r y_e − (p−1)v_e − (r−1)w_e].

It is enough to show on each road

 c(q)[px+ry−(p−1)v−(r−1)w] ≤ ρ c(z)(x+y).   (1)

Both sides are linear in (t,a), so treat t and a separately.

**Constant part.** px+ry−(p−1)v−(r−1)w ≤ ρ(x+y) since 1 < p, r ≤ ρ.

**Power part, degree s=σ.** Let S = κv+w, n = x+y, and m = min((p−1)/κ, r−1) > 0. Then (p−1)v+(r−1)w ≥ mS. If n = 0 the left side of (1) is ≤ 0. If n > 0 put g = (px+ry)/n and ω = (κx+y)/n. We need S^σ(gn − mS) ≤ ρ ω^σ n^{σ+1}. The left side is largest at S = σgn/((σ+1)m), where it equals (gn)^{σ+1}/(B m^σ). So (1) follows from g^{σ+1} ≤ ρB(mω)^σ, that is

 g^{(σ+1)/σ} ≤ (ρB)^{1/σ} m ω.   (2)

As functions of the share x/n ∈ [0,1], g and ω are affine; so the left side of (2) is convex and the right side affine, and (2) need only be checked at the two ends. At x/n=1: g=p, mω = min(p−1, κ(r−1)) ≥ min(p−1, l(r−1)), and (a),(c) give (2). At x/n=0: g=r, mω = min((p−1)/κ, r−1) ≥ min((p−1)/k, r−1), and (d),(b) give (2).

**Lower degrees s ≤ σ.** Each of (a)–(d) has the form h^{σ+1} ≤ ρB_σ M^σ with h ∈ {p,r}, h ≤ ρ, M > 0; equivalently h/M ≤ (ρ/h)^{1/σ} β(σ), where β(σ) = B_σ^{1/σ} = (σ+1)^{1+1/σ}/σ. As ρ/h ≥ 1, the factor (ρ/h)^{1/σ} does not increase with σ. Also d/dσ ln β = −ln(σ+1)/σ² + 1/σ − 1/σ < 0. So the right side is non-increasing in σ and (a)–(d) for σ imply (a)–(d) for every s ≤ σ. The previous paragraph then applies with s. ∎

## Step 2. Two-sided class
**Upper bound.** Use l = 1/k and p = r. Then (a),(b) follow from (c) = (d): p^{σ+1} ≤ ρB((p−1)/k)^σ.
* If k^σ ≥ σ+1: take ρ = k^σ, p = σ+1 ≤ ρ. Then ρB(σ/k)^σ = Bσ^σ = (σ+1)^{σ+1} = p^{σ+1}. ✓
* If k^σ ≤ σ+1: then kξ ≤ (σ+1)^{1/σ}ξ = σ/(σ+1) < 1. Take p = ρ = 1/(1−kξ). The condition reads ρ/(ρ−1) ≤ B^{1/σ}/k = 1/(kξ), and ρ/(ρ−1) = 1/(kξ). ✓

**Second capacity model.** There c = t + a(ω(x,y)(x+y))^s, where the average space ω per vehicle always lies in [ω_min, ω_max] with ω_max ≤ kω_min on that road. With p=r, and f = v+w, S = ω(q)f, the bracket in (1) is pn − (p−1)f ≤ pn − mS with m = (p−1)/ω_max, and the computation above needs only p^{σ+1} ≤ ρB(mω(z))^σ. This follows from (c), since mω(z) ≥ (p−1)/k. Lower degrees follow as before. (The same argument covers any number of vehicle types.)

*Relation to Perakis (2007).* Her bound for affine costs with a positive semidefinite, asymmetric Jacobian J has the same two pieces, 4/(4−c²) for c² ≤ 2 and c² for c² ≥ 2. Here J = a[[κ,1],[κ,1]] on a road, whose symmetric part has determinant −a²(κ−1)²/4 < 0 for κ ≠ 1, so her hypothesis fails and c² is not k.

**Matching networks.** One unit of each type; parallel roads c_1 = (kx+y)^σ and c_2 = (x+ky)^σ.
* k^σ ≥ σ+1 (two roads). Humans on road 1, autonomous on road 2: both delays are k^σ, an equilibrium with cost 2k^σ. Exchanged: cost 2. Ratio k^σ.
* k^σ ≤ σ+1 (three roads): add a road of constant delay k^σ. The same routing is an equilibrium of cost 2k^σ. Let X = (k^σ/(σ+1))^{1/σ} = kX0 ≤ 1. Send X humans over road 2, X autonomous over road 1, and the rest over the constant road. Cost 2[X^{σ+1} + k^σ(1−X)] = 2k^σ[1 − Xσ/(σ+1)] = 2k^σ(1−kξ). Ratio 1/(1−kξ).

On these roads every vehicle on road 1 (2) is of one type in either routing, so the second capacity model gives the same delays. ∎

## Step 3. One-sided class
**Networks (lower bound).** For V>0 take V humans, one unit of autonomous vehicles, and parallel roads

 c_1 = ((kx+y)/(kV))^σ,  c_2 = (x+y)^σ,  c_3 = 1.

Humans on road 1 and autonomous on road 2 give delay 1 on every road: an equilibrium of cost 1+V. Alternatively put all autonomous vehicles on road 1, X ≤ V humans on road 2 and V−X on road 3: cost (kV)^{-σ} + X^{σ+1} + V − X. Minimising over X gives

 PoA ≥ F(V) := (1+V)/(A V^{-σ} + φ(V)),  A = k^{-σ}.

**φ.** X^{σ+1} − X is minimal at X0. So φ(V) = V^{σ+1} for V ≤ X0, and φ(V) = V − X0σ/(σ+1) for V ≥ X0. φ is C¹ and 0 < φ' ≤ 1.

**A maximiser exists.** F→0 as V→0 and F→1 as V→∞, while F(V) > 1 for large V because AV^{-σ} − X0σ/(σ+1) < 1. So F attains its maximum ρ > 1 at some V>0, and F'(V)=0. With the value itself this gives

 ρ(AV^{-σ} + φ) = 1+V,  (3)
 ρ(φ' − σAV^{-σ-1}) = 1.  (4)

**Upper bound.** Apply Lemma 1 with l = 1, this ρ, and p = ρφ'(V), r = ρ(σ+1)AV^{-σ}.

From (4): p − 1 = ρσAV^{-σ-1} > 0, so V(p−1) = ρσAV^{-σ} and r = ρAV^{-σ} + V(p−1). By (3), r = 1 + V − ρφ + Vp − V, so

 r − 1 = ρ(Vφ' − φ).  (5)

* (d) holds with equality: ρB((p−1)/k)^σ = ρ (σ+1)^{σ+1}σ^{-σ} · A · ρ^σσ^σA^σV^{-σ(σ+1)} = [ρ(σ+1)AV^{-σ}]^{σ+1} = r^{σ+1}.
* (c) holds with equality. If V ≤ X0: p = ρ(σ+1)V^σ and by (5) r−1 = ρσV^{σ+1}, so ρB(r−1)^σ = ρ^{σ+1}(σ+1)^{σ+1}V^{σ(σ+1)} = p^{σ+1}. If V ≥ X0: p = ρ and r−1 = ρX0σ/(σ+1), so ρB(r−1)^σ = ρ^{σ+1}(σ+1)X0^σ = ρ^{σ+1} = p^{σ+1}.
* By (5) and these formulas r > 1. Also p ≤ ρ because φ' ≤ 1.
* r ≤ p: from (c),(d) as equalities, p^{σ+1}(p−1)^σ = k^σ r^{σ+1}(r−1)^σ ≥ r^{σ+1}(r−1)^σ, and u^{σ+1}(u−1)^σ increases for u>1.
* Hence (a) follows from (c), and (b): r^{σ+1} ≤ p^{σ+1} = ρB(r−1)^σ.

So the PoA is exactly ρ = max F. ∎

**Affine closed form (σ=1, A=1/k).** The denominator of F is convex and the numerator affine, both positive, so F is unimodal. At V=1/2 the sign of F' is that of φ + A/V − (1+V)(φ' − A/V²) = 1/4 + 2A − (3/2)(1−4A) = 8A − 5/4, positive exactly when k < 32/5.
* k ≤ 32/5: V ≥ X0 = 1/2, so p = ρ, r = 1+ρ/4, and equality in (d) is k(4+ρ)² = 64ρ(ρ−1), i.e. (64−k)ρ² − (64+8k)ρ − 16k = 0. Its positive root is ρ = 4(k+8+4√(5k+4))/(64−k).
* k ≥ 32/5: V ≤ 1/2, φ=V². Eliminating ρ from (3),(4): (2V³−A)(1+V) = AV + V⁴, i.e. A(1+2V) = V³(2+V). Then ρ = 1/(2V − A/V²) = (1+2V)/(3V²).

As k→∞, V ~ (2k)^{-1/3} and ρ ~ (2k)^{2/3}/3 ≈ 0.529 k^{2/3}. (For general σ, minimising (kV)^{-σ}+V^{σ+1} gives growth of order k^{σ(σ+1)/(2σ+1)}.)

## Step 4. Uniform class
**Networks.** V humans, one unit of autonomous vehicles, roads c_1 = ((kx+y)/(1+kV))^σ and c_2 = 1. All on road 1 is an equilibrium of cost 1+V. Humans on road 2 and autonomous on road 1 cost V + (1+kV)^{-σ}. So PoA ≥ G(V) = (1+V)/(V+D^{-σ}), D = 1+kV.

G(0)=1, G→1 as V→∞, and G>1 for all V>0, so a maximiser V>0 exists with value ρ>1: ρ(V+D^{-σ}) = 1+V and ρ(1−σkD^{-σ-1}) = 1.

**Upper bound.** Lemma 1 with l = k, p = ρ, r = 1+(ρ−1)/k ∈ (1,ρ]. The second equation gives σρD^{-σ} = D(ρ−1)/k = (ρ−1)/k + V(ρ−1), the first gives ρD^{-σ} = 1−V(ρ−1); adding, (σ+1)ρD^{-σ} = 1+(ρ−1)/k = r.
* (b): r − 1 = σρD^{-σ-1}, so ρB(r−1)^σ = ρ^{σ+1}(σ+1)^{σ+1}D^{-σ(σ+1)} = r^{σ+1}. ✓ (equality)
* (d) is (b), and (c) is (a), because p−1 = k(r−1).
* (a) with p=ρ reads ρ ≥ 1/(1−ξ). For k=1, G = 1/(1−u+u^{σ+1}) with u = 1/D, whose maximum is 1/(1−ξ); and G increases with k. ✓

**Affine.** Equality in (b), r² = 4ρ(r−1) with ρ = 1+ke, r=1+e: (4k−1)e² + 2e − 1 = 0, e = 1/(2√k+1). So ρ = 1+k/(2√k+1). ∎

## Step 5. The second capacity model for the one-sided and uniform classes
If an autonomous car keeps a short gap only behind another autonomous car, and the order of cars is random, the load of a road is L = κn − (κ−1)y²/n with n = x+y (L = 0 at n = 0), instead of κx+y. Take k = 4.
* One-sided: demands (1/2, 1) and delays 15L/44 (κ = 4), 3(x+y)/2, 1. Flows (human, autonomous) (1/2, 1/3), (0, 2/3), (0, 0) make all delays 1, an equilibrium of cost 3/2. Flows (0, 1), (1/3, 0), (1/6, 0) cost 15/44 + 1/6 + 1/6 = 89/132. Ratio 198/89 = 2.2247 > 2.1064.
* Uniform: demands (1/2, 1) and delays L/4, 1. Everybody on the first road is an equilibrium: L = 4·3/2 − 3·1/(3/2) = 4, cost 3/2. Autonomous cars on the first and humans on the second road cost 1/4 + 1/2 = 3/4. Ratio 2 > 9/5.
So neither formula extends. The first result does (Step 2), for the class in which either type may need more space.
