# Proofs

Notation: F(x) = e^{-x^2} int_0^x e^{u^2} du (Dawson), F' = 1 - 2xF. x0 = 0.92414 is the root of 2xF(x) = 1. It is the only positive root, because h(x) = e^{x^2} - 2x int_0^x e^{u^2}du has h(0) = 1 and h'(x) = -2 int_0^x e^{u^2}du < 0. Put L = 4 x0^2 = 3.4161 ("lambda_c").

## 1. Continuum model

**Model.** lambda >= 0. (Omega, P) is any probability space of fibres. Fibre w has tension T_w(s) >= 0, s in [0,1], absolutely continuous in s, jointly measurable and bounded, with T_w(0) = T_w(1) = 0 and (1) holding for almost every (w,s). A transfer pattern is a measurable S(w,s;v,t) in [-1,1] and

  T_w'(s) = lambda E_v int_0^1 [ S(w,s;v,t) T_v(t) - S(v,t;w,s) T_w(s) ] dt.   (1)

The published equation (2) is the case of one fibre type. An admissible state is a pair (T,S) satisfying (1). States that differ only on a null set of fibres are the same state, and a state is nonzero when E int T_w ds > 0. (The sign of lambda matters: replacing S by -S turns a state at lambda into one at -lambda.)

**Theorem 1.** If 0 <= lambda < L the only admissible state is T = 0. If lambda >= L a nonzero one exists. At lambda = L, every nonzero state has S(w,s;v,t) = sgn(t-s) for almost every argument with T_v(t) > 0.

*Certificate.* Let W(s) = - int_0^{s-1/2} exp(L y^2) dy and g = -W' = exp(L (s-1/2)^2) >= 1. Then

  int_0^1 |W(s) - W(t)| dt = g(s)/L for all s.   (2)

Proof of (2). W is decreasing, so the left side is A(s) = int_0^s W - int_s^1 W + (1-2s) W(s), hence A'(s) = 2W - 2W + (1-2s)W' = (2s-1) g(s), and g'(s) = L(2s-1) g(s). So A - g/L is constant. At s = 1/2, W(1/2) = 0 and W is odd about 1/2, so
A(1/2) = 2 int_0^{1/2} W = 2 int_0^{1/2} int_0^{y} e^{L z^2} dz dy = 2 int_0^{1/2} (1/2 - z) e^{L z^2} dz = int_0^{1/2} e^{L z^2}dz - (e^{L/4} - 1)/L.
(For s < 1/2, W(s) = int_0^{1/2-s} e^{L z^2}dz.) The required A(1/2) = 1/L reads L int_0^{1/2} e^{L z^2} dz = e^{L/4}. Substituting u = 2 x0 z and L = 4x0^2, this is 2 x0 int_0^{x0} e^{u^2} du = e^{x0^2}, i.e. 2 x0 F(x0) = 1. QED (2).

*No tension below L.* Multiply (1) by W(s), integrate over s and w, and integrate by parts using T_w(0) = T_w(1) = 0. Renaming variables in the second term,

  E int g T_w ds = lambda E E int int S(w,s;v,t) T_v(t) [W(s) - W(t)] ds dt
   <= lambda E int T_v(t) ( int |W(s) - W(t)| ds ) dt = (lambda/L) E int g T_v dt.   (3)

As g >= 1, 0 <= lambda < L forces E int g T = 0, so for almost every fibre T_w = 0 at almost every s, and then at every s because T_w is continuous. At lambda = L equality must hold in (3); W is strictly decreasing, so S = sgn(W(s) - W(t)) = sgn(t - s) almost everywhere on T_v(t) > 0.

*A state at and above L.* Let T0(s) = F'(x) with x = x0(2s - 1). F'' = -2F - 2xF' and F''' = -4F' - 2xF''. So, with ' = d/ds on the left, T0'' = L[(1-2s) T0' - 4 T0]. This is the s-derivative of

  T0'(s) = L int_0^1 sgn(t-s) [T0(s) + T0(t)] dt = L[ (1-2s) T0(s) + int_s^1 T0 - int_0^s T0 ],   (4)

and (4) holds at s = 1/2 as both sides vanish by symmetry; so (4) holds. T0(0) = T0(1) = 1 - 2x0F(x0) = 0. For 0 < x < x0, F > 0 and F' > 0, so F'' < 0: T0 increases on [0,1/2], is symmetric, 0 < T0 <= 1 inside, and T0'(0) = 2x0 F''(-x0) = 4 x0 F(x0) = 2. In particular T0(s) >= c1 min(s,1-s) with some c1 > 0. T0 with S = (L/lambda) sgn(t-s) is admissible for each lambda >= L. QED

## 2. Random contact model

**Model M(m,r,N).** m rows (m even) lie on a ring of rN columns. Each row is r fibres end to end, each with N pins at consecutive columns. Row offsets are independent and uniform. In every column the m pins are paired by an independent uniform random perfect matching; in each pair (contact k) one of the two fibres is chosen with probability 1/2 as over-wrapped; friction is e_k = e z_k with z_k independent, 0 <= z_k <= Z, mean 1. Everything is independent. T_{i,a} (a = 0..N) is the tension in fibre i between pins a and a+1, T_{i,0} = T_{i,N} = 0, T >= 0. At contact k between pin x = (i,a) and the over-wrapped pin y = (j,b),

  d_k := T_{i,a} - T_{i,a-1} = -(T_{j,b} - T_{j,b-1}),  |d_k| <= e z_k (T_{j,b-1} + T_{j,b})/2.   (5)

Here e >= 0. e* is the infimum of e for which some nonzero T exists (e* = infinity if none). Feasibility is monotone in e. Write n = mrN and lambda = N e/2.

**Theorem 2.** (a) If log(n)/min(m,N) -> 0 then for every eta > 0, P(N e* >= (1-eta) 2L) -> 1, with 2L = 8x0^2 = 6.83226... (b) If in addition r is bounded, N e* -> 8 x0^2 in probability. The law of z enters the limit only through its mean.

C denotes constants depending only on Z, and in (b) also on r and eta. s_a = (a - 1/2)/N, V_a = W(s_a).

### Proof of (a)
For eta >= 1 the claim is N e* >= 0, which is immediate. Let 0 < eta < 1. By monotonicity take lambda = (1-eta)L. For a pin x = (i,a) with contact k and partner y at position b put X_x = e z_k |V_a - V_b| if i is over-wrapped at k, else 0. Put mu_a = (1-eta) g(s_a)/N,

  R_{i,1} = 0, R_{i,a+1} - R_{i,a} = [(X_{i,a} - mu_a) + (X_{i,a+1} - mu_{a+1})]/2,  w_{i,a} = V_a - R_{i,a}.

*Step 1: R is uniformly small.* Given the offsets, distinct columns are independent, and a fibre's N pins are in distinct columns; X <= C/N. By Hoeffding and a union bound over at most n pairs (i,a), with probability -> 1 all partial sums of X_{i,a} - E[X_{i,a} | offsets] are at most C sqrt(log n / N). Next, E[X_{i,a}|offsets] = (e/2) avg_q |V_a - V_{b_q}| over the m-1 other rows, b_q being the position of row q in that column. Given row p's offset, the b_q are independent and uniform on 1..N. Hoeffding and a union bound over n pins give |avg_q|V_a - V_{b_q}| - (1/N) sum_b |V_a - V_b|| <= C sqrt(log n/m) for all pins w.h.p. The Riemann sum differs from int|W(s_a)-W(t)|dt = g(s_a)/L by C/N. As (e/2)/L = (1-eta)/N, |E[X|offsets] - mu_a| <= (C/N)( sqrt(log n/m) + 1/N ). Summing over at most N pins: rho := max|R| <= C( sqrt(log n/N) + sqrt(log n/m) + 1/N ) -> 0.

*Step 2: certificate.* Let C_x = e z_k |w_x - w_y| if x is the over-wrapped pin of contact k, else 0. Then |C_x - X_x| <= 2 e Z rho <= C rho/N. Summation by parts and (5) give, for an admissible T,

  sum_i sum_{a=1}^{N-1} T_{i,a}(w_{i,a} - w_{i,a+1}) = sum_i sum_a w_{i,a}(T_{i,a} - T_{i,a-1}) = sum_k d_k (w_x - w_y)
   <= sum_k e z_k |w_x - w_y| (T_{j,b-1}+T_{j,b})/2 = sum_j sum_{b=1}^{N-1} T_{j,b} (C_{j,b} + C_{j,b+1})/2.

But w_{i,a} - w_{i,a+1} = V_a - V_{a+1} + R_{i,a+1} - R_{i,a} = (X_{i,a}+X_{i,a+1})/2 + [V_a - V_{a+1} - (mu_a+mu_{a+1})/2], and the bracket is at least eta g_min/N - C/N^2 >= eta/N - C/N^2. So w_{i,a} - w_{i,a+1} - (C_{i,a}+C_{i,a+1})/2 >= (eta - C/N - C rho)/N > 0 for large n. Hence T = 0. QED (a)

### Proof of (b)
Only the upper bound is left. Let lambda = (1+eta)L, 0 < eta <= 1, i.e. e = 2(1+eta)L/N. Let 0 < theta < 1/8 be fixed (chosen below, depending on eta) and chi(s) = 1 on [theta,1-theta], 0 elsewhere.

*Step 1: first guess.* At contact k with pins at positions s (fibre i) and t (fibre j), let the fibre with the smaller position gain, and the other lose, the amount G_k = (2L/N) z_k chi(s_w) T0(s_w), s_w being the position of the over-wrapped pin (G_k = 0 if s = t). Let S_{i,a} be the sum of the signed gains of fibre i over pins 1..a. The conditional mean of the signed gain at a pin at s, given offsets, is (L/N) avg_q sgn(t_q - s)[chi(t_q)T0(t_q) + chi(s)T0(s)]. As in (a), w.h.p. for all i,a

  |S_{i,a} - tau(a/N)| <= rho' -> 0,  tau(s) = L int_0^s dt' int_0^1 sgn(t-t')[chi(t)T0(t) + chi(t')T0(t')] dt.

(The integrand has a jump and chi is discontinuous, which changes Riemann sums by C/N only.) By (4) and T0 <= C min(s,1-s), |tau - T0| <= C theta^2. The map (t,t') -> (1-t,1-t') changes the sign of the integrand, so tau(1) = 0. Hence |S_{i,N}| <= rho'. Since a gain is another fibre's loss, sum_i S_{i,N} = 0.

*Step 2: closing each fibre.* Call contact k useful if both its pins have positions in [1/8,7/8] and z_k >= 1/2. Since 1 = E z <= 1/2 + Z P(z >= 1/2), p0 := P(z>=1/2) >= 1/(2Z).

Lemma. With probability -> 1, for every set A of at most half of the M = mr fibres, the number e(A) of useful contacts between A and its complement is at least c N |A|, where c > 0 depends only on Z and r.

Given the lemma, there are corrections h_k on useful contacts, moving tension gain from one fibre to the other, |h_k| <= H/N with H = rho'/c, such that the net correction to each fibre i equals -S_{i,N}. This is the max-flow min-cut condition for supplies with sum zero: for each A, |sum_{i in A} S_{i,N}| <= rho' min(|A|,M-|A|) <= (H/N) e(A).

Let T_{i,a} be the partial sums of the corrected gains. Then T_{i,0} = T_{i,N} = 0, and |T_{i,a} - T0(a/N)| <= C theta^2 + rho' + H' where H' = H (at most N corrected pins, each at most H/N). 

*Step 3: signs.* Let a/N <= theta. Pins 1..a have positions s < theta < 1/8, so no correction acts on them. If such a pin is over-wrapped its amount is 0; otherwise the partner is over-wrapped and the amount is 0 unless the partner's position is in [theta,1-theta], hence beyond s, when fibre i gains. So T_{i,a} >= 0. For a/N >= 1 - theta, T_{i,a} = -(sum of gains on pins a+1..N), and by the mirror argument these gains are all <= 0; so T_{i,a} >= 0. In between, T_{i,a} >= c1 theta - C theta^2 - rho' - H, positive once theta is small and then n large.

*Step 4: caps.* Contacts with chi(s_w) = 0 transfer 0. Otherwise T0(s_w) >= c1 theta and the capping tension is at least T0(s_w) - E, E = C theta^2 + rho' + H + C/N. Non-useful contacts need L z T0 <= (1+eta) L z (T0 - E), which holds if eta c1 theta >= 2E. Useful contacts (z >= 1/2, T0(s_w) >= T0(1/8) > 0) need 2L z T0 + H <= 2(1+eta)L z (T0 - E), which holds if eta L T0(1/8) >= H + 4 L Z E. Choose theta = theta(eta) small enough that C theta^2 is at most a quarter of eta c1 theta and of eta T0(1/8)/(4Z); then let rho' -> 0. So T is admissible and nonzero w.h.p., i.e. N e* <= 2(1+eta)L. QED, given the lemma.

*Proof of the lemma.* Cut the ring into 4r cells of (up to rounding) N/4 columns. Each row has one fibre centre in a cell with probability 1/4 + O(1/N), independently over rows, so w.h.p. every cell holds between m/8 and m/2 centres. Two fibres with centres in the same or adjacent cells have centres less than N/2 + O(1) apart, so their middle parts (positions in [1/8,7/8], length 3N/4) share at least N/5 columns.

Let |A| <= M/2 and let a_l be the fraction of cell l's fibres in A. If all a_l <= 3/4, each member of A has at least m/32 non-members in its own cell. If some a_l > 3/4, some other a_l' <= 1/2, so two adjacent cells have a_x - a_y >= 1/(16r), so a_x >= 1/(16r), 1 - a_y >= 1/(16r), which gives at least (m/8)^2/(16r)^2 >= c_r m |A| member/non-member pairs, as |A| <= mr. Either way, with A_c, B_c the numbers of members and non-members whose middle part contains column c,

  sum_c A_c B_c >= c_r' N m |A|.

Fix A and the offsets. In column c, take the smaller of the two groups (size u; the other has size v >= u) and reveal the partners of its rows one at a time, skipping rows already revealed, for ceil(u/2) steps (always possible, since each step uses up at most two of the u rows). Before each step fewer than u/2 <= v/2 rows of the other group are used, so the partner is in the other group with conditional probability at least v/(2m), and z >= 1/2 independently with probability >= p0. So e(A) dominates a sum of independent Bernoulli variables with mean mu_A >= sum_c (u/2)(v/2m) p0 >= c'' N |A|. Chernoff: P(e(A) < mu_A/2) <= exp(-mu_A/8) <= exp(-c'' N|A|/8). The union over A costs at most sum_{k>=1} M^k exp(-c'' N k/8) -> 0, because log M / N -> 0. QED

## 3. Number of rows held fixed

**Theorem 3.** For every realisation of the model and every boundary between two columns, with D the sum over the m rows of the number of pins from that boundary to the nearer end of its fibre, e* >= 1/(Z D), where 1/0 means infinity. Consequently, for all N, r, and K >= 1/(mZ),

  P(N e* >= K) >= (m Z K)^{-(m-1)}.

So at a fixed m the threshold N e* does not converge in probability to any finite constant as N -> infinity. Moreover, for every finite m and N the threshold is infinite with probability at least N^{-(m-1)}, so its mean is infinite.

Proof. By (5), the total Q of the tensions over the m rows is the same at every boundary. Each tension is at most Q, so each |d_k| <= e Z Q. Counting from the nearer end of each fibre, Q <= e Z Q D. If Q > 0 then D > 0 and e >= 1/(ZD); if Q = 0 then T = 0. So when D = 0 no e allows a nonzero T, and e* = infinity. For the probability: let d = 1/(mZK) <= 1. Modulo N, the offsets of rows 2..m relative to row 1 are independent and uniform on N values; with probability at least d^{m-1} all lie in {0,...,floor(dN)} (that set has at least min(N, dN) values). Then at the boundary where row 1's fibres meet, each row is at most dN pins from a fibre end, and row 1 is at 0, so D <= (m-1) d N < m d N and N e* >= 1/(Z m d) = K. If N e* converged in probability to a constant q, P(N e* >= q+1) would tend to 0, contradicting the bound with K = max(q+1, 1/(mZ)). For the mean: with probability N^{-(m-1)} the offsets of rows 2..m all agree with that of row 1 modulo N. Then all rows have their fibre ends at the same boundary, D = 0 there, and e* = infinity. QED
