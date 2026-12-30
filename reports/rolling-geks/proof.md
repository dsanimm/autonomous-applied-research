# Proofs

## Setting

P(a,b) is the logarithm of a bilateral price index from period a to period b. Only two properties are used:

- (R) time reversal: P(a,b) = -P(b,a), hence P(a,a) = 0. Tornqvist, Fisher and Walsh have it, also on matched items.
- (B) |P(a,b)| <= R for all a, b. For Tornqvist, R = the largest |log price relative| of any product suffices, because the
  index is a weighted mean of log price relatives.

Window length W >= 2. In the window ending at t, i.e. periods t-W+1,...,t, the GEKS log index from a to b is

  G_t(a,b) = (1/W) * sum over k in window t of [P(a,k) + P(k,b)].

By (R), G_t(a,b) + G_t(b,c) = G_t(a,c). Link lag m, 1 <= m <= W-1. Let x_t be the published log index.

- Recalculated splice, lag m: x_t = x_{t-1} + d_t(m), d_t(m) = G_t(t-m,t) - G_{t-1}(t-m,t-1).
  Movement: m = 1. Window: m = W-1. Half: m = h, h = (W-1)/2 for odd W. Mean: d_t averaged over m = 1..W-1.
- Published splice, lag m: x_t = x_{t-m} + G_t(t-m,t). Mean on published: x_t = average over m of [x_{t-m} + G_t(t-m,t)].

## 1. An exact identity (any data)

Put F_t = sum_{k=t-W+1}^{t} P(k,t). Then

  **W d_t(m) = P(t-m,t) + P(t-W,t-m) + F_t - F_{t-1}.**      (1)

Proof. W G_t(t-m,t) = sum_{k=t-W+1}^{t} P(t-m,k) + F_t, and W G_{t-1}(t-m,t-1) = sum_{k=t-W}^{t-1} P(t-m,k) + F_{t-1}.
The two sums over k differ only in the terms k = t and k = t-W. So their difference is P(t-m,t) - P(t-m,t-W), and
-P(t-m,t-W) = P(t-W,t-m) by (R). QED

Summing (1) over t = s+1..T:

  W (x_T - x_s) = sum_t P(t-m,t) + sum_t P(t-W,t-m) + F_T - F_s,  |F_T - F_s| <= 2(W-1)R.      (2)

*Movement against window splice.* For m = 1 the right side of (2) holds the sums of P(t-1,t) and P(t-W,t-1). For m = W-1 it
holds the sums of P(t-W+1,t) and P(t-W,t-W+1). These are the same two sums with t shifted by one, and by W-1 periods. So the
two log indices, equal at s, differ at any T by at most [2R + 2(W-1)R]/W = 2R, for any data satisfying (B).
(The shift by one changes at most 2 terms; the shift by W-1 changes at most 2(W-1) terms.)

## 2. Repeating data

Let prices and quantities repeat with period L. Then P(a+L,b) = P(a,b) = P(a,b+L). Let S_j = sum of P(t-j,t) over one
cycle of t. Then S_0 = 0, S_{j+L} = S_j, and S_{-j} = -S_j (shift t by j and use (R)). S_1 is the log drift per cycle of the
index chained period by period.

F_t is periodic, so its increments sum to zero over a cycle, and (1) gives, for the drift per cycle D(m) of the recalculated
splice (the second sum is S_{W-m} after shifting t),

  **D(m) = (S_m + S_{W-m}) / W.**      (3)

Consequences.
(a) D(1) = D(W-1): movement and window splices drift equally for all repeating data.
(b) Mean splice: D_mean = (1/(W-1)) sum_m D(m) = 2/(W(W-1)) * sum_{j=1}^{W-1} S_j.      (4)

**Published splices.** Let A(m) = sum over a cycle of G_t(t-m,t). Summed over a cycle, G_{t-1}(t-m,t-1) gives A(m-1), with
A(0) = 0. So A(m) - A(m-1) = D(m), and

  A(m) = (1/W) sum_{i=1}^{m} (S_i + S_{W-i}).      (5)

(c) *Published, lag m.* Let Y_t = x_t + x_{t-1} + ... + x_{t-m+1}. Then Y_t - Y_{t-1} = x_t - x_{t-m} = G_t(t-m,t), so Y rises by
A(m) per cycle, and the m-period moving average Y_t/m rises by A(m)/m per cycle.
 - m = W-1: sum_{i=1}^{W-1}(S_i + S_{W-i}) = 2 sum_j S_j, so A(m)/m equals (4).
 - W odd, m = h = (W-1)/2: the indices i and W-i, i = 1..h, run once through 1..W-1, so A(h)/h = sum_j S_j/(W h), which equals (4).

 This is the drift of the m-period average. Single periods follow x_t = x_{t-m} + g_t separately in each residue class modulo
 gcd(m,L), and classes can grow at different rates (example in `size.py`: W=13, m=12, L=24).

(d) *Mean on published.* x_t = (1/(W-1)) sum_m x_{t-m} + c_t with c_t periodic of period L, sum of c_t over a cycle
 = (1/(W-1)) sum_m A(m). Let N = W-1 and Z_t = sum_{m=1}^{N} (N-m+1) x_{t-m+1}. Then
 Z_t - Z_{t-1} = N x_t - sum_{m=1}^{N} x_{t-m} = N c_t. (Coefficient of x_{t-i} for 1 <= i <= N-1: (N-i) - (N-i+1) = -1; of
 x_{t-N}: -1.) The weights of Z add to N(N+1)/2, so the weighted average level Z/(N(N+1)/2) rises per cycle by
 2 sum_m A(m)/(N(N+1)) = 2 sum_m A(m)/(W(W-1)). By (5), sum_{m=1}^{W-1} A(m) = (1/W) sum_{i=1}^{W-1} (W-i)(S_i + S_{W-i}) =
 (1/W) sum_i [(W-i)+i] S_i = sum_i S_i. So the drift equals (4).
 No divergence between periods: subtract from x a solution of the form (linear in t) + (L-periodic). One exists because the
 characteristic polynomial p(z) = z^N - (1/N)(z^{N-1}+...+1) has z = 1 as a simple root (p'(1) = N - (N-1)/2 = (N+1)/2 > 0) and no
 other root with |z| >= 1: |z| >= 1 and z^N = average of 1,z,...,z^{N-1} force |z| = 1 and all those powers equal, so z = 1
 when N >= 2 (for N = 1, z = 1 is the only root). What remains is a constant plus decaying terms.

So for odd W >= 3 the mean, mean-on-published, window-on-published and half-on-published splices have one common long-run
drift, (4). For even W this holds for the first three.

## 3. Unbounded drift for every window and every splice

Two products, period L >= 3, omega = 2 pi/L. Product 2 has constant price. Product 1 has log price a cos(omega t), a > 0, and
expenditure share s_t = 1/2 - b cos(omega t - phi), 0 < b < 1/2. Quantities (total spending 1) are share/price, positive and
periodic. Prices return to their starting values every cycle.

P(t-j,t) = (1/2)(s_{t-j} + s_t)(p_t - p_{t-j}). Over a cycle s_t p_t and s_{t-j}p_{t-j} cancel, so
S_j = (1/2) sum_t (s_{t-j} p_t - s_t p_{t-j}). The constant 1/2 contributes nothing. As L >= 3, terms in 2 omega t sum to zero, so
sum_t cos(omega(t-j)-phi) cos(omega t) = (L/2) cos(omega j + phi), and
sum_t cos(omega t - phi) cos(omega(t-j)) = (L/2) cos(omega j - phi). Hence

  S_j = (abL/4)[cos(omega j - phi) - cos(omega j + phi)] = (abL/2) sin(phi) sin(omega j).      (6)

**Theorem.** Fix W >= 2. Take phi in (0,pi) and any L >= max(3, 2W-1). Then S_j > 0 for j = 1..W-1. So by (3) every recalculated
splice, and every fixed nonnegative weighting of link lags (weights w_m adding to 1), rises by sum_m w_m D(m) > 0 in log every
cycle: the index grows without bound. For a published splice with lag m the m-period average rises by A(m)/m > 0 per cycle, and
for published weights w_m the same argument as (d) gives sum_m w_m A(m) / sum_m w_m m > 0. With phi in (-pi,0) every sign is reversed
and the (average) log index falls without bound.

Proof. For 1 <= j <= W-1 and L >= 2W-1, 0 < 2 pi j/L < pi, so (6) is positive. For published weights take
Z_t = sum_{i>=0} (sum_{m>i} w_m) x_{t-i}; Z_t - Z_{t-1} = x_t - sum_m w_m x_{t-m}, whose cycle sum is sum_m w_m A(m); the weights of Z add to
sum_m m w_m. An average with nonnegative weights over at most W-1 periods that is unbounded forces x to be unbounded. QED

Using (3) and (6), D(m) = (abL/W) sin(phi) sin(pi W/L) cos(pi(W-2m)/L).
The requirement L ≥ 2W−1 is sharp for all S_j positive. If L ≤ 2W−2, either S_L=0 lies in the range or the lags floor(L/2) and ceil(L/2) both occur and have opposite sums. Positive D(m) alone needs less in this example. For L ≥ max(3,W+1,2W−3), W<L and 2|W−2m|≤2W−4<L, so both trigonometric factors following sin(phi) are positive.

## 4. When drift is exactly zero (any number of products)

- L divides W: S_{W-m} = S_{-m} = -S_m, so every D(m) = 0 and every A(m) = 0.
- L divides W-1: sum_{j=1}^{W-1} S_j is a whole number of full cycles of S, and S_j + S_{L-j} = 0, S_0 = 0, so (4) is zero. But
  D(1) = D(W-1) = (S_1 + S_{W-1})/W = S_1/W: movement and window splices keep the fraction 1/W of the period-by-period chain drift.
  In this case the published window series repeats after W−1 steps. The published half series for odd W repeats after W−1 steps once both links apply. Write E = {t-W+1..t}: it holds
  every residue mod L equally often, plus residue t once more. So W G_t(t-m,t) = c sum_{all k}[P(t-m,k)+P(k,t)] + P(t-m,t),
  c = (W-1)/L. If L | m this is 0. If m = h and L does not divide h, then L | 2h, and adding the same expression at t-h (where
  t-2h ≡ t modulo L) cancels both parts by (R); so x_t = x_{t-2h}. The published half series need not match the initial window across the first join. When L divides 2h but not h, x_t=x_{t−2h} once both updates apply. For W=13,L=12,a=.2,b=.1,φ=π/2, starting at t=0, direct GEKS initialization gives x_13−x_1=−1/1300. The moving average still has zero cycle drift.
- L = 1 or 2: S_1 = S_{-1} = -S_1 = 0 and S_0 = 0, so all S_j = 0. L = 3 is the shortest cycle that can drift.
- Time-symmetric cycles: if some reflection t -> c-t leaves prices and shares unchanged, S_j = -S_j = 0 for all j.

Example, W = 2, L = 3: every splice is the period-by-period chain, with drift S_1 = (3ab/2) sin(phi) sin(2 pi/3) > 0.

## 5. Upper bound for Tornqvist

Let each product's log price stay in an interval of length Delta, centre c_i, and xi = p - c. The c_i terms cancel over a cycle, so
S_j = (1/2) sum_t sum_i (s_{i,t-j} xi_{i,t} - s_{i,t} xi_{i,t-j}). Since |xi| <= Delta/2 and shares add to 1, |S_j| <= L Delta/2. By (3) and (4) the
drift per period of any recalculated splice, and of the mean-type class, is at most Delta/W in absolute value. This needs a fixed
set of products.

## 6. A storage rule with a sharp maximum

Take the model in protocol.md. Regular quantities are b and 1−b, regular prices both 1.
Product A's quantities are b(1+kr) in month 0, b(1−r) in months 1 through k,
and b otherwise, modulo L. It costs 1−d in month 0. The stock held after
month 0 is krb and falls by rb each month until exhausted. Consumption is constant.

Let I(j) be 1 if j mod L is in 1,...,k and 0 otherwise. Put

    u(j) = I(j) − I(−j),    C = [−log(1−d)] rb(1−b) / [2(1−rb)].

**Then S_j = −C u(j).** For j nonzero modulo L, only comparisons into
and out of month 0 have price changes. The sale-month share cancels between
the two Törnqvist weights. The other share is b in regular months and
b(1−r)/(1−rb) in depleted months. Their difference is rb(1−b)/(1−rb).
If j is zero modulo L both sides vanish.

Consequently the signed annual log points equal −1200 C times the following factors
for recalculated lag m and for (4), respectively.

    [u(m)+u(W−m)]/(WL),     2 sum_{j=1}^{W−1} u(j) / [W(W−1)L].

The latter includes the published averages in §2. These are rates per unit
time over full cycles, not every trailing year's change. C is increasing in
d and r. The derivative of b(1−b)/(1−rb) has numerator 1−2b+rb² over a
positive denominator. Hence C is largest at d=.4, r=.75, b=.5 throughout
the continuous registered box. There C = .15 log(5/3).

For L=3,...,12 and k=1,...,min(3,L−1) the sharp absolute factors are

| W | movement and window | half | (4) |
|---|---:|---:|---:|
| 13 | 2/65 | 2/65 | 1/195 |
| 25 | 1/75 | 1/75 | 1/700 |

For the first two columns, the numerator is at most 2 in magnitude and
at most 1 if either lag is a multiple of L. At W=13 the latter applies
to movement for L=3,4 and half for L=3. At L=4, u(6)=0 as well.
At W=25 the smaller bound applies to both for L=3,4,6 and the sum is
zero for L=5 since L divides W. All remaining L give at most 2/(WL).
Equality holds for both columns at (L,k)=(5,2) for W=13, (3,1) for W=25.

For the last column, u has a positive run of length a=min(k,L−1−k)
starting at residue 1 and a negative run of equal length ending at L−1,
and vanishes elsewhere. Hence its sum through W−1 is min(a,q,L−1−q),
where q=(W−1) mod L. For W=13 this sum divided by L is zero at L=3,4,6,
at most 2/5 at L=5, at most 1/7 at L=7 and at most 3/8 thereafter.
For W=25 it is zero for L=3,4,5,6 and bounded by 3/L thereafter.
The maxima occur at (5,2) and (7,3), respectively. All indicated witnesses
have downward drift. The maxima apply only to this specified storage rule
and parameter region. No assumption on a distribution of buying habits is used.

**Why P2 can fail.** For W=13, L=7, k=2 we have u(1)=1, u(12)=−1 and sum_{j=1}^{12} u(j)=1. Thus S₁=−C, D(1)=D(12)=0 and (4) is −C/78. Both published lags 6 and 12 are coprime to 7, so each traverses all residues in seven updates. Their individual log levels have this same trend per cycle plus a bounded oscillation, and §2(d) gives the trend for published mean. Full-sample GEKS levels agree at identical endpoints. Hence even a last-12-month average has an eventually positive gap and a negative chain discrepancy.
