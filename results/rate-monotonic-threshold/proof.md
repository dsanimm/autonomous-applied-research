# Proof

## Setting
Periods 0 < T_1 <= ... <= T_n, deadlines equal to periods, synchronous release, one preemptive processor, rate-monotonic priorities (ties broken by index). Utilizations are u·V, where V=(V_1,...,V_n) is uniform on the simplex {v_j >= 0, sum v_j = 1}. Execution times are C_j = u V_j T_j.

For t>0 put a_j(t) = T_j·ceil(t/T_j)/t. For a vector x >= 0 define

  g(x) = max_{1<=i<=n} min_{0<t<=T_i} sum_{j<=i} x_j a_j(t).

By the standard exact test (Joseph–Pandya 1986; Lehoczky–Sha–Ding 1989) the set is schedulable iff for every i some t in (0,T_i] has sum_{j<=i} C_j ceil(t/T_j) <= t, that is, u·sum_{j<=i} V_j a_j(t) <= 1. Hence it is schedulable iff u <= λ, where

  λ = 1/f,  f = g(V).

Let 1 be the all-ones vector, f0 = g(1)/n and

  u* = 1/f0 = min_i max_{0<t<=T_i} n t / sum_{j<=i} T_j ceil(t/T_j).

So u* is the total utilization at which the set with n *equal* utilizations stops being schedulable. In particular n(2^{1/n}-1) <= u* <= 1 by Liu–Layland.

**The minimum is over a finite set.** Between consecutive multiples of the periods the numbers ceil(t/T_j) are constant (they change just after a multiple), so sum x_j a_j(t) decreases in t there and is smallest at the right end. Only t = T_i and multiples of some T_j, j<=i, matter. So g is a max-min of finitely many linear functions.

## Theorem
For every n and all periods:

(a) Var(f) <= 1/n. For 0<ε<1/2, the probability of schedulability falls from 1-ε to ε within a u-interval of length at most 2·sqrt((1-ε)/(ε n)).

(b) E|λ - u*| <= E|f - f0| <= 96/sqrt(n).

(c) The order 1/sqrt(n) in (a) cannot be improved for all periods: for even n, with n/2 periods equal to 1 and n/2 equal to 3/2, sqrt(n)(λ - 6/7) converges to a normal law with standard deviation 6/49.

Consequence of (b): for δ>0, by Markov's inequality, the set is schedulable at u=(1-δ)u* and unschedulable at u=(1+δ)u* except with probability at most 96/(δ u* sqrt(n)), and u* >= ln 2. So u* is a sharp threshold for any choice of periods, which may change with n.

## Lemma 1 (half range)
The minimum over (0,T_i] equals the minimum over (T_i/2,T_i]. For t in (T_i/2,T_i] and j<=i, 1 <= a_j(t) < 2.

Proof. ceil(2y) <= 2 ceil(y), so a_j(2t) <= a_j(t) for all j. Doubling t until it lies in (T_i/2,T_i] does not increase the sum. Clearly a_j >= 1. If T_j <= t then with y = t/T_j >= 1, a_j = ceil(y)/y < 1+1/y <= 2. If T_j > t then a_j = T_j/t <= T_i/t < 2. ∎

Consequences: f >= 1 (take i=n: every a_j>=1 and sum V_j=1), f < 2, and the same for f0. Since f,f0 >= 1, |λ-u*| = |f-f0|/(f f0) <= |f-f0|.

## Representation
Let E_1,...,E_n be independent Exp(1) and S = sum E_j. Then V = E/S is uniform on the simplex and independent of S, and g(E) = S f because g is homogeneous of degree 1. Also ES = n, ES² = n(n+1).

## Lemma 2 (one-dimensional inequality)
If X ~ Exp(1) and h is Lipschitz on [0,∞), then Var h(X) <= E[X h'(X)²].

Proof. Var h(X) <= E(h(X)-h(1))² = E(∫_1^X h')² <= E[ |X-1|·|∫_1^X h'(y)² dy| ] by Cauchy–Schwarz. By Fubini this is ∫_0^∞ h'(y)² K(y) dy, where K(y) = ∫_y^∞ (x-1)e^{-x}dx = y e^{-y} for y>1 and K(y) = ∫_0^y (1-x)e^{-x}dx = y e^{-y} for y<1. ∎

## Proof of (a)
g is Lipschitz and piecewise linear. By the Efron–Stein inequality and Lemma 2 in each coordinate,

  Var g(E) <= E sum_j E_j (∂_j g(E))².

At almost every point g coincides locally with one of its linear pieces, given by some (i,t) with t in (T_i/2,T_i] (Lemma 1). So ∂_j g = c_j with c_j = a_j(t) for j<=i and c_j = 0 for j>i. Thus 0 <= c_j <= 2 and sum V_j c_j = f. The gradient of a function homogeneous of degree 1 is homogeneous of degree 0, so c depends on V only and is independent of S. Therefore

  Var g(E) <= E[S]·E[sum V_j c_j²] = n E[sum V_j c_j²].

On the other hand Var g(E) = E[S²]E[f²] - (ES·Ef)² = n(n+1)E f² - n²(E f)² = n² Var f + n E f². Dividing by n,

  n Var f <= E[ sum V_j c_j² - f² ].

The bracket is the variance of the numbers c_j in [0,2] under the weights V_j, whose mean is f, so it is at most f(2-f) <= 1. Hence Var f <= 1/n.

Window: let σ² = Var f <= 1/n and r = sqrt((1-ε)/ε), and assume σ > 0 (if σ = 0 the probability jumps from 1 to 0 at one point). By Cantelli's inequality P(f <= Ef + σr) >= 1-ε and P(f <= Ef - σr) <= ε. The schedulability probability at u is P(λ >= u) = P(f <= 1/u). So it is at least 1-ε at u_1 = 1/(Ef + σr). If Ef - σr >= 1 it is at most ε at u_2 = 1/(Ef - σr), and u_2 - u_1 <= 2σr because x -> 1/x is 1-Lipschitz on [1,∞). If Ef - σr < 1, then Ef + σr - 1 < 2σr, so u_2 = 1 + δ with 0 < δ <= 2σr - (Ef + σr - 1) has probability 0 (as λ <= 1) and u_2 - u_1 <= (Ef + σr - 1) + δ <= 2σr. This proves (a). ∎

## Proof of (b)
Put ζ_j = E_j - 1 and P_m = ζ_1+...+ζ_m, P_0 = 0.

**Step 1.** A max-min changes by at most the largest change of the functions involved, so with Lemma 1

  |g(E) - g(1)| <= Z := max_i sup_{T_i/2 < t <= T_i} |sum_{j<=i} ζ_j a_j(t)|.

**Step 2 (splitting by the value of the ceiling).** Fix i and t in (T_i/2,T_i]. Write a_j = 1+b_j. Let J_0 = {j<=i : T_j >= t} and, for k>=1, J_k = {j : t/(k+1) <= T_j < t/k}. (If T_j < t then T_j < T_i, so j<i automatically.) The periods are sorted, so J_0,J_1,... are disjoint index intervals covering {1,...,i}. On J_0, b_j = T_j/t - 1 is in [0,1). On J_k, ceil(t/T_j) = k+1, so b_j = (k+1)T_j/t - 1 is in [0,1/k). On each interval b_j is nondecreasing in j.

If 0 <= b_p <= ... <= b_q <= β, summation by parts gives

  sum_{j=p}^q ζ_j b_j = b_p·sum_{l=p}^q ζ_l + sum_{m=p+1}^q (b_m - b_{m-1})·sum_{l=m}^q ζ_l,

so its absolute value is at most β·max_{p<=m<=q}|sum_{l=m}^q ζ_l|. Let Q_k be this maximum for J_k (0 if J_k is empty). It is |P_y - P_x| for some subinterval of J_k, and the subintervals for different k are disjoint. Hence

  |sum_{j<=i} ζ_j a_j(t)| <= |P_i| + Q_0 + sum_{k>=1} Q_k/k.

**Step 3 (Hölder).** Let V4 = sup (sum_r |P_{y_r}-P_{x_r}|^4)^{1/4} over all finite families of disjoint intervals (x_r,y_r] in [0,n]. By Hölder with exponents 4/3 and 4,

  Q_0 + sum_k Q_k/k <= H·V4,  H = (1+ζ(4/3))^{3/4} < 3.142  (ζ(4/3) = 3.60094).

The right-hand side does not depend on i or t, so Z <= max_i|P_i| + H·V4. This step is where a logarithm is avoided: bounding all Q_k by one maximum would leave the divergent sum of 1/k.

**Step 4 (bound on E V4).** Let N = 2^L be the smallest power of two with N >= n, and extend ζ by further independent copies to N terms; this can only increase V4. Every integer interval (x,y] in [0,N] is a disjoint union of dyadic intervals (m2^l,(m+1)2^l] with at most two of each length 2^l, 0<=l<=L. For disjoint intervals the dyadic pieces are also disjoint. By Minkowski's inequality over l and (a+b)^4 <= 8(a^4+b^4),

  V4 <= sum_{l=0}^L 2^{3/4}·( sum_{dyadic I, |I|=2^l} |ΔP(I)|^4 )^{1/4}.

A centred Exp(1) variable has variance 1 and fourth moment 9, so for a sum of m copies the fourth moment is 9m+3m(m-1) = 3m²+6m. By Jensen,

  E V4 <= 2^{3/4} sum_{l=0}^L [ (N/2^l)(3·4^l+6·2^l) ]^{1/4} = 2^{3/4}N^{1/4} sum_{l=0}^L (3·2^l+6)^{1/4}.

Use (a+b)^{1/4} <= a^{1/4}+b^{1/4}. The first part is at most 2^{3/4}·3^{1/4}·N^{1/2}/(1-2^{-1/4}) <= 13.92 sqrt(N). The second is 2^{3/4}·6^{1/4}·(L+1)·N^{1/4} <= 2.633·2.53·sqrt(N) <= 6.67 sqrt(N), because (L+1)2^{-L/4} is largest at L=5, where it is below 2.53. So E V4 <= 20.6 sqrt(N) <= 29.2 sqrt(n), as N < 2n (N = n = 1 when n = 1).

**Step 5.** By Doob's L² inequality E max_i|P_i| <= 2 sqrt(n). So E Z <= (2 + 3.142·29.2) sqrt(n) <= 93.8 sqrt(n).

**Step 6 (removing S).** S(f-f0) = (g(E) - g(1)) - f0(S-n), since g(1) = n f0. S and f are independent and f0 <= 2, so

  n E|f-f0| = E[S|f-f0|] <= E Z + 2E|S-n| <= 93.8 sqrt(n) + 2 sqrt(n) <= 96 sqrt(n). ∎

## Proof of (c)
Let A be the total V-weight of the period-1 tasks. Levels of period 1 give at most A <= 1 (at t=1). For a level of period 3/2 the only candidates in (3/4,3/2] are t=1 and t=3/2, and the last such level, i=n, is the largest. They give A + (3/2)(1-A) = 1+(1-A)/2 and (4/3)A + (1-A) = 1+A/3. So f = min(1+(1-A)/2, 1+A/3). A has the Beta(n/2,n/2) law, with mean 1/2 and variance 1/(4(n+1)), and is asymptotically normal. Near A=1/2 the second term is the smaller one, so f = 1+A/3 with probability tending to 1. Then sqrt(n)(f-7/6) has limiting standard deviation 1/6, and λ=1/f multiplies it by (6/7)², giving 6/49. ∎

**Harmonic periods have zero width.** If T_j divides T_i whenever j <= i, then a_j(T_i) = 1 for all j <= i. So level i gives at most sum_{j<=i} V_j <= 1, hence f = 1 (f >= 1 always), λ = 1 and u* = 1. ∎
