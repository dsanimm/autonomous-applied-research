# Proof

## Model and notation

t = periods to go. V_0 = 0. For t ≥ 1

- G_t(y) = E[ℓ_t(y−D_t)] + α E[V_{t−1}(y−D_t)] (cost of being at y after ordering),
- V_t(x) = min{ G_t(x), K + min_{x≤y≤x+B} G_t(y) }.

Including y=x in the inner minimum changes nothing because K ≥ 0. Ordering is *strictly optimal* at x if K + G_t(y) < G_t(x) for some y in (x, x+B]. O_t is the set of such x. The "continuous order property" at t says O_t is a down-set: x in O_t and x' < x imply x' in O_t.

States are either all integers (integer demand, integer B ≥ 1) or all reals (B > 0). Assumptions for Part 2: K ≥ 0 and B are the same in both periods; 0 ≤ α ≤ 1; D_1, D_2 ≥ 0 independent, not necessarily identically distributed; L_t(y) = E ℓ_t(y−D_t) is finite and convex; L_1 has a minimiser S; E V_1(y−D_2) is finite.

## Part 1: the three-period instance

Data: h=1, p=7, K=5, B=3, α=1, P(D=2)=0.95, P(D=8)=0.05 in every period. E D = 2.3 < 3.

**One period to go.** L(y) = 7(2.3−y) for y ≤ 2, and L(y) = 0.9 + 0.6y for 2 ≤ y ≤ 8. So L(1)=9.1, L(2)=2.1, L(3)=2.7, L(4)=3.3, L(5)=3.9, L(6)=4.5.
V_1(u) = 0.1 − 7u for u ≤ −1 (order 3); V_1(0) = V_1(1) = 7.1 (order up to 2); V_1(2)=2.1, V_1(3)=2.7, V_1(4)=3.3.

**Two periods to go.** G_2(y) = L(y) + 0.95 V_1(y−2) + 0.05 V_1(y−8).
For y ≤ 1: G_2(y) = 32.3 − 14y. Also G_2(2)=2.1+6.745+2.105=10.95, G_2(3)=2.7+6.745+1.755=11.2, G_2(4)=3.3+1.995+1.405=6.7, G_2(5)=3.9+2.565+1.055=7.52, G_2(6)=4.5+3.135+0.705=8.34, G_2(7)=5.1+3.705+0.355=9.16.

V_2(x) = 5 + G_2(x+3) = −4.7 − 14x for x ≤ −2, hence V_2(−2)=23.3, V_2(−3)=37.3, V_2(−4)=51.3, V_2(−5)=65.3, V_2(−6)=79.3, V_2(−7)=93.3.
V_2(−1)=V_2(0)=5+10.95=15.95, V_2(1)=5+6.7=11.7, V_2(2)=10.95, V_2(3)=11.2, V_2(4)=6.7.

**Three periods to go.** G_3(y) = L(y) + 0.95 V_2(y−2) + 0.05 V_2(y−8):

| y | L | 0.95·V_2(y−2) | 0.05·V_2(y−8) | G_3(y) |
|---|---|---|---|---|
| 1 | 9.1 | 15.1525 | 4.665 | 28.9175 |
| 2 | 2.1 | 15.1525 | 3.965 | 21.2175 |
| 3 | 2.7 | 11.115 | 3.265 | 17.08 |
| 4 | 3.3 | 10.4025 | 2.565 | 16.2675 |
| 5 | 3.9 | 10.64 | 1.865 | 16.405 |
| 6 | 4.5 | 6.365 | 1.165 | 12.03 |

- x=1: best order costs 5 + G_3(4) = 21.2675 < 28.9175. Order.
- x=2: best order costs 5 + min(17.08, 16.2675, 16.405) = 21.2675 > 21.2175. Do not order.
- x=3: best order costs 5 + G_3(6) = 17.03 < 17.08. Order.

So O_3 contains 1 and 3 but not 2.

**Fractional orders do not help.** Allow real states and orders with integer demand and integer B. Claim: every V_t is continuous, and concave on each cell [n, n+1]. This holds for V_0. If it holds for V_{t−1}, then G_t is a sum of a function linear on cells and integer shifts of functions concave on cells, so it is concave on cells. For x in a cell, the integers in [x, x+B] are the same for all interior x, and a function concave on cells attains its minimum over [x, x+B] at x, x+B or an integer in between. So the inner minimum is a minimum of functions of x that are concave on the cell, and V_t is concave on the cell; continuity is clear. In particular, for integer x the minimum over [x, x+B] is attained at an integer. Hence values and optimal decisions at integer states equal those of the integer model, and the violation at 1, 2, 3 persists.

**Unit purchase cost.** With α=1 and unit cost c, if leftover stock is credited (and backlog charged) at c per unit, purchases add a policy-independent constant, so the instance works for every c.

**Other horizons.** `instances.json` lists the data for T=3–24, 28, 32, 36, 40, 44 with α=1 and for T=3 with α=0.9, 0.95. `verify.py` runs the recursion in integer arithmetic (probabilities, α, K, p are rationals with a common denominator) over every state reachable from the three listed states, and checks two strict "order" inequalities and one strict "do not order" inequality between them.

## Part 2: at most two periods to go

Write G_1 = L_1 (convex, minimiser S), M(u) = min_{u≤y≤u+B} G_1(y).

**Facts about M.**
(i) M(u) = G_1(u+B) for u ≤ S−B, G_1(S) for S−B ≤ u ≤ S, G_1(u) for u ≥ S; M is convex.
(ii) M − G_1 is nondecreasing and ≤ 0. The three pieces are G_1(u+B)−G_1(u), nondecreasing by convexity; G_1(S)−G_1(u), nondecreasing as G_1 is nonincreasing left of S; and 0. They agree at the joins.
(iii) m(u) := M(u) − G_1(u+B) is nonincreasing and ≤ 0. The pieces are 0; G_1(S)−G_1(u+B), nonincreasing since u+B ≥ S; and G_1(u)−G_1(u+B), nonincreasing by convexity.

**T=1.** x is in O_1 iff φ(x) := K + M(x) − G_1(x) < 0. By (ii) φ is nondecreasing, so O_1 is a down-set. Also φ = K ≥ 0 on u ≥ S, so u in O_1 implies u < S.

**Lemma.** Δ(u) := V_1(u) − V_1(u+B) is nonincreasing.
Three groups of u, from left to right because O_1 is a down-set:

- A: u+B in O_1 (so u in O_1). Then Δ(u) = M(u) − M(u+B), nonincreasing because M is convex. Moreover u+B < S, so M(u) = G_1(u+B) and Δ(u) = G_1(u+B) − M(u+B) > K.
- B: u in O_1, u+B not in O_1. Then Δ(u) = K + M(u) − G_1(u+B) = K + m(u) ≤ K, nonincreasing by (iii).
- C: u not in O_1. Then Δ(u) = G_1(u) − G_1(u+B), nonincreasing by convexity, and Δ(u) ≤ K + M(u) − G_1(u+B) = K + m(u) ≤ K.

A to B and A to C: values above K, then at most K. B to C, u_1 < u_2: Δ(u_2) ≤ K + m(u_2) ≤ K + m(u_1) = Δ(u_1). ∎

**T=2.** Since V_1 = K + M − φ⁺, we have G_2 = J − P with

- J(y) = L_2(y) + α E[K + M(y−D_2)], convex;
- P(y) = α E[φ⁺(y−D_2)], nondecreasing with 0 ≤ P ≤ αK ≤ K, since φ is nondecreasing and φ ≤ K.

Let x be in O_2: there is y with x < y ≤ x+B and G_2(x) − G_2(y) > K. Then
J(x) − J(y) = G_2(x) − G_2(y) − (P(y) − P(x)) > K − αK ≥ 0.
As J is convex and J(x) > J(y) with x < y, J is nonincreasing on (−∞, x].

*Case x' < x, x' ≥ y−B.* Then y is reachable from x', J(x') ≥ J(x), P(x') ≤ P(x), so
G_2(x') − G_2(y) = J(x') − J(y) + P(y) − P(x') ≥ J(x) − J(y) + P(y) − P(x) > K. So x' is in O_2.

*Case x' < y−B.* Put x_0 = y−B ≤ x. By the previous case (or trivially if x_0 = x), G_2(x_0) − G_2(x_0+B) > K. The function
G_2(z) − G_2(z+B) = [L_2(z) − L_2(z+B)] + α E[Δ(z−D_2)]
is nonincreasing in z by convexity of L_2 and the Lemma. So G_2(x') − G_2(x'+B) > K, and x' is in O_2.

Hence O_2 is a down-set. ∎

**Unit cost.** A unit cost c replaces G_t(y) by c·y + G_t(y) and V_t(x) by −c·x + (the same minimum). With W_1(x) = V_1(x) + c·x the lemma applies to L_1(y) + c·y, provided that has a minimiser. In step two, G_2(y) = L_2(y) + c·y + α E[W_1(y−D_2) − c(y−D_2)], and subtracting α E[φ⁺(y−D_2)] ∈ [0, αK] from a convex function gives it as before. The fixed-width difference G_2(z) − G_2(z+B) changes only by the constant −(1−α)cB, so the rest of the proof is unchanged.

**Where T=3 breaks.** The argument needs G_1 convex. G_2 is convex minus a nondecreasing function and is not convex in general: in Part 1, G_2(2), G_2(3), G_2(4) = 10.95, 11.2, 6.7.
