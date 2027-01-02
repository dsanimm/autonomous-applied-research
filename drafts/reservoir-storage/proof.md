# Model and notation

Periods t = 1..T, storage s_0 given, release u_t, inflow a_t >= 0, price p_t >= 0.
Head h(s) = h0 + alpha s with alpha >= 0 and h > 0 on every allowed storage interval [lo_t, hi_t].
Revenue of period t is p_t u_t (h(s_{t-1}) + h(s_t))/2. This is the exact integral of (release rate x head) when release and inflow are constant inside a period.
Terminal reward R(s_T), concave and nondecreasing (R = 0 when s_T is prescribed, i.e. lo_T = hi_T).

- Model N (no spill): s_t = s_{t-1} + a_t - u_t, L_t <= u_t <= U_t, lo_t <= s_t <= hi_t.
- Model S (free spill): s_t = s_{t-1} + a_t - u_t - v_t, v_t >= 0, same bounds.

Assume **a_t >= 0**, **p_t >= 0**, U_t >= 0 and **L_t <= a_t** (for instance L_t = 0). L_t may be negative. Here a_t is net inflow: a period in which evaporation and other fixed losses exceed inflow is not covered, whether or not pumping is possible (Proposition 2 (a'), (a'')).

Phi(s) = h0 s + alpha s^2/2, so Phi' = h > 0. Since s is a concave function of Phi,

(1) s - x <= (Phi(s) - Phi(x))/h(x) for all allowed s, x.

**Identity.** Without spill in period t, with s = s_{t-1}, s' = s_t, a = a_t, p = p_t:

(2) revenue = p[Phi(s) - Phi(s')] + (p alpha a/2)(s + s') + p a h0.

(Insert u = s - s' + a.) Summed over t, model N is a separable quadratic in s; the coefficient of s_t^2 is alpha(p_{t+1}-p_t)/2, so the objective is indefinite as soon as some price rises.

# Theorem 1. Under these assumptions, in models N and S every KKT point, hence every local maximum, is a global maximum.

All constraints are linear except that the objective is quadratic, so local maxima are KKT points.

**KKT system.** Fix a KKT point with storages s*, releases u*, spill v*. In one period write x = s*_{t-1}, y = s*_t, p = p_t, a = a_t. Multipliers: eta = eta^+ - eta^- for u (eta^+ >0 only if u*=U, eta^- >0 only if u*=L), nu = nu^+ - nu^- for s_t (nu^+ >0 only if y = hi_t, nu^- >0 only if y = lo_t); at most one of eta^+, eta^- is nonzero, likewise nu (if L=U or lo=hi the difference has either sign, and we call it eta^+ or eta^- by sign).
Let w_T = R'(s*_T) >= 0 (any supergradient occurring in the KKT system) and let w_{t-1} be the derivative of the period-t part of the Lagrangian with respect to s_{t-1}. If v* = 0, stationarity reads

(3) w_t - nu = p h(y) - p alpha a/2 - eta,  w_{t-1} = p h(x) + p alpha a/2 - eta.

Since alpha(x - y) = alpha(u* - a), (3) gives

(4) w_{t-1} = (w_t - nu) + p alpha u*.

In model S there is also a balance multiplier lambda >= 0 (lambda = 0 if v*>0) with, writing H = (h(x)+h(y))/2,

(5) lambda = p H - eta, w_t - nu = lambda - p alpha u*/2, w_{t-1} = lambda + p alpha u*/2.

**Two facts needed.**
(N1) w_t >= 0 for all t>=1.
(N2) if eta > 0 and a > U, then (w_t - nu)/h(y) <= w_{t-1}/h(x).

*Model S.* (N1): if eta <= 0 and v*=0 use (3); if eta>0 then u*=U>=0 and (5) gives w_{t-1}>=0; if v*>0, lambda=0 and eta = pH >= 0. When eta = pH > 0, u* = U >= 0, so w_{t-1}>=0. When eta = 0, p = 0 and w_{t-1}=0. (N2): here y - x = a - U > 0 so h(y) >= h(x). By (5), w_{t-1} >= 0 and w_{t-1} >= w_t - nu. If w_t - nu <= 0 the claim is clear, otherwise divide by h(x) <= h(y).

*Model N.* First replace, for t = T,...,2, hi_{t-1} by min(hi_{t-1}, hi_t - a_t + U_t). The feasible set does not change because u_t <= U_t implies this bound, and a KKT point stays one. Now if nu_t^+ > 0 and eta_t^+ > 0 then y = hi_t, u* = U_t, so x = hi_t - a_t + U_t >= hi_{t-1}, i.e. x = hi_{t-1}. Put theta = min(nu_t^+, eta_t^+), subtract theta from both, and (if t >= 2) add theta to nu_{t-1}^+ . By (3), w_t - nu_t + eta_t is unchanged, w_{t-1} rises by theta and w_{t-1} - nu_{t-1} is unchanged, so it is again a KKT system. (If nu_{t-1}^- was positive, netting leaves nu_{t-1} a valid signed multiplier: both signs positive means lo=hi.) Doing this for t = T,...,1 in order gives nu_t^+ eta_t^+ = 0 for all t. Then (N1) by backward induction: if eta <= 0, (3) gives w_{t-1} >= 0; if eta > 0 then nu <= 0 and (4) gives w_{t-1} >= w_t + p alpha U >= 0. (N2): eta>0, so w_t - nu >= w_t >= 0, w_{t-1} >= w_t - nu by (4), and h(y) >= h(x).

**Induction claim.** Put rho_t = w_t/h(s*_t) >= 0. Let Q_t* be the reward of the KKT point from periods t+1..T (with R). Then for every s in [lo_t,hi_t] and every feasible continuation from s, its reward is at most

(6) Q_t* + rho_t [Phi(s) - Phi(s*_t)].

For t = 0, s = s_0 this is the theorem. For t = T: R(s) - R(y) <= w_T (s-y) <= rho_T (Phi(s)-Phi(y)) by (1) and w_T >= 0.

**Step t -> t-1, v* = 0, competitor without spill.** The competitor goes from s to s'. Write delta = s - x, delta0 = s' - y, rho = rho_t, rho' = rho_{t-1}, k = p alpha a/2 >= 0, F(z) = (rho - p)Phi(z) + k z. By (2) and (6) it suffices that

Psi = F(s') - F(y) + (p - rho')[Phi(s) - Phi(x)] + k delta <= 0.

From (3), (p - rho')h(x) = eta - k, and Phi(s)-Phi(x) = h(x)delta + alpha delta^2/2. Hence

(7) Psi = F(s') - F(y) + eta delta + (eta - k) alpha delta^2/(2h(x)).

From (3), F'(y) = nu - eta. Also F'(z)/h(z) = rho - p + k/h(z) is nonincreasing in z, so F is nondecreasing and then nonincreasing: if F'(y) <= 0, F is nonincreasing to the right of y; if F'(y) >= 0, F is nondecreasing to the left of y.

*eta = 0.* F'(y) = nu. If nu>0, y = hi_t and F is nondecreasing on the left; if nu<0, symmetric; if nu=0, y maximizes F. So F(s') <= F(y), and (7) gives Psi <= -k alpha delta^2/(2h(x)) <= 0.

*Binding pairs, delta = delta0* (competitor has the same release as u*). Multiply out: with c = (w_t - nu)/h(y),
F(s')-F(y) = (rho-p)(h(y)delta + alpha delta^2/2) + k delta, and (rho - p)h(y) = nu - eta - k, so

(8) Psi = nu delta (1 + alpha delta/(2h(y))) + (alpha delta^2/2)(c - rho').

Check: the delta terms are (nu-eta-k)+k+eta = nu; the delta^2 terms are (alpha/2)[(nu-eta-k)/h(y) + (eta-k)/h(x)], and c - rho' = [-k-eta]/h(y) + [eta-k]/h(x) by (3).
The first term is <= 0: nu>0 forces y=hi_t, delta<=0; nu<0 forces delta>=0; and h(y)+alpha delta/2 = (h(y)+h(s'))/2 > 0.
Second term: rho' - c = k/h(x) + k/h(y) + eta(1/h(y) - 1/h(x)).
 - eta > 0, a <= U: y = x + a - U <= x, so h(y) <= h(x) and rho' - c >= 0.
 - eta > 0, a > U: (N2).
 - eta < 0: y = x + a - L >= x **because L <= a**, so 1/h(y)-1/h(x) <= 0 and rho' - c >= 0.
So Psi <= 0 on binding pairs.

*eta > 0, general.* u* = U, and the competitor's release is at most U, i.e. delta <= delta0. By (7), for fixed s',
dPsi/d delta = eta h(s)/h(x) - k alpha delta/h(x), which is positive for delta <= 0. (The formula is used for all s between the points named below; h>0 there, since h is positive at the ends and linear.)
 - delta0 <= 0: Psi increases in delta on delta <= delta0, so it is at most its value at delta = delta0, a binding pair. (The moved s = x + delta0 lies between the competitor's s and x, so h > 0.)
 - delta0 > 0, so y < hi_t, nu <= 0, F'(y) < 0, F nonincreasing right of y. For delta <= 0, Psi <= its value at delta = 0, which is F(s')-F(y) <= 0. For 0 < delta <= delta0, F(s') <= F(y+delta), so Psi is at most the value for the binding pair (x+delta, y+delta), with y+delta in [lo_t,hi_t].

*eta < 0, general.* u* = L and delta >= delta0. dPsi/d delta = eta h(s)/h(x) - k alpha delta/h(x) < 0 for delta >= 0.
 - delta0 >= 0: Psi <= value at delta = delta0, binding.
 - delta0 < 0, so y > lo_t, nu >= 0, F'(y) > 0, F nondecreasing left of y. For delta >= 0, Psi <= F(s')-F(y) <= 0. For delta0 <= delta < 0, F(s') <= F(y+delta), again binding.

This finishes model N.

**Model S, v* = 0, competitor with spill v'>0 in period t.** Raising s' at the expense of v' raises the revenue (p u' alpha/2 >= 0) and the bound (6) (rho >= 0). Stop when v' = 0 (done above) or s' = hi_t. Then raise u' at the expense of v' (p x head >= 0) until v'=0 or u'=U. What remains is s' = hi := hi_t, u' = U, v' > 0, so s > s_c := hi - a + U, and x <= s_c since y <= hi, u* <= U. The bound as a function of s, Q(s) = pU(h(s)+h(hi))/2 + rho[Phi(hi)-Phi(y)], obeys the claim at s_c (no-spill pair), and Q(s)-Q(s_c) = (p alpha U/2)(s-s_c). Since Phi(s)-Phi(s_c) >= h(s_c)(s-s_c), it is enough that rho' h(s_c) >= p alpha U/2.
 - eta > 0: u*=U and (5) give w_{t-1} >= p alpha U/2, and h(s_c) >= h(x).
 - eta <= 0, a >= U: w_{t-1} >= p alpha a/2 >= p alpha U/2.
 - eta <= 0, a < U: rho' h(s_c) >= p h(s_c) + p alpha a/2 = p h(hi) + p alpha(U - a/2) >= p alpha U/2.

**Model S, v* > 0.** lambda = 0. If p>0 and U>0: eta = pH>0, so u*=U, and nu = w_t + p alpha U/2 > 0 or alpha = 0. If nu>0 then y = hi_t. If alpha=0 and nu = w_t = 0, then rho=0. In both cases rho[Phi(s')-Phi(y)] <= 0. If p = 0 or U = 0 (then u' gives no positive revenue: u'<=0 or p=0; also u* = 0 or p = 0, since eta=pH>0 forces u*=U=0), nu = w_t and again rho[Phi(s')-Phi(y)] <= 0. The competitor's period revenue is at most pU(h(s)+h(s'))/2. If y = hi_t this is at most pU(h(s)+h(y))/2 = (revenue of the KKT point) + (p alpha U/2)(s-x), and if alpha=0 the same holds trivially. By (1), and rho' h(x) = w_{t-1} = p alpha U/2, this is at most rho'[Phi(s)-Phi(x)]. QED

**Corollary (model N).** Apply the theorem to the tail problem started at any feasible s: (6) then gives a supergradient, so the optimal value function V_t is concave as a function of Phi(s). In the recursion V_{t-1}(s) = p Phi(s) + k s + const + max_{s'} G(s'), G = V_t - p Phi + k s', G'/h is nonincreasing, so G is unimodal: the maximizer is the peak of G, or the nearest end of the window [s+a-U, s+a-L]. With quadratic (or linear) R the value function is piecewise quadratic, and one step cuts it at the peak and inserts one plateau. So V_{t} has O(T-t+1) pieces, all breakpoints are rational, and the optimum takes O(T^2) arithmetic operations, whatever the time variation of the limits.

# Proposition 2. The assumptions cannot simply be dropped

**(a) Forced release above inflow.** h(s) = 1+s, no inflow, s_0 = 10, s_3 = 0, prices (5,1,20), u_2 = 6 forced, 0<=u_1,u_3<=4. Then u_3 = 4-u_1 and
J(u_1) = 5u_1(11-u_1/2) + 6(8-u_1) + 20(4-u_1)(3-u_1/2) = 288 - 51u_1 + 7.5u_1^2.
J' <0 at 0 and J'(4) = 9 > 0: both ends are strict local maxima, J(0) = 288, J(4) = 204 (29% lower).
Insert after each copy an idle period (U=0) with inflow 10, and prescribe storage 0 at the end of each copy. k copies use 4k-1 periods and have 2^k strict local maxima.

**(a') Net loss, no compulsory release, no pumping.** h(s) = 1+s, s_0 = 10, s_3 = 0, prices (5,1,20), a = (0,-6,0), L = 0, U = (4,4,4). With u_2 = 0 and u_3 = 4-u_1,
J(u_1) = 5u_1(11-u_1/2) + 20(4-u_1)(1+(4-u_1)/2) = 240 - 45u_1 + 7.5u_1^2,
with J'(0) = -45 and J'(4) = 15. Releasing in period 2 does not help at either end: at u_1 = 4 moving release from period 1 to 2 changes revenue at rate 4 - 35 < 0; at u_1 = 0 moving it from period 3 to 2 changes it at rate 8 - 100 < 0. So both ends are strict local maxima, worth 240 and 180 (25% lower). Free spill does not remove them: at u_1 = 4 storage must be 6 after period 1, so spill can only replace release there, and at u_1 = 0 spill only takes water from period 3. Copies separated by idle periods as in (a) again give 2^k.

**(a'') Net loss with pumping (L <= a holds).** h(s) = 1+s, prices (2,3), a = (-1,-2), L = (-3,-2), U = (5,3), s_0 = 3, s_2 = 0. Then u_2 = -u_1 and J(u_1) = u_1 + u_1^2/2 on [-3,2]: both ends are strict local maxima, worth 1.5 and 4.

**(b) Negative price.** T=1, s_0=0, h=1+s, a=10, p=-1, 0<=u<=10, R=0: s_1 = 10-u, the average head is 1+(10-u)/2 = 6-u/2, so J(u) = -u(6-u/2). J'(u) = -(6-u): u=0 gives 0 and u=10 gives -10, both strict local maxima.

**(c) Head read at the start of the period.** Revenue p_t u_t h(s_{t-1}). With price 1, h = 1+s, no inflow, s_0=6, s_2 = 0, U=(6,5): J = const + (u_1^2+u_2^2)/2 on u_1+u_2=6, u_1 in [1,6]. Ends (6,0) and (1,5) are strict local maxima with 18 and 13 above the constant.

# Theorem 3. With start-of-period head the problem is NP-hard, even at constant price

(The reduction is from subset sum, so this is hardness with binary-coded data. Whether the problem is strongly NP-hard is not decided.)

Given positive integers U_1>=...>=U_n and B <= sum U_i. Take T=n, p_t=1, h(s)=1+s, limits 0<=u_t<=U_t, inflows a_t=(U_t-U_{t+1})/2 >= 0 (a_n=0), s_0 = B, s_n prescribed so that total release is B, storage bounds 0 and B+U_1 (never active, since storage is >= s_0 - B = 0).
s_{t-1} = s_0 + sum_{j<t}(a_j - u_j), sum_{j<t}a_j = (U_1-U_t)/2, and sum_{j<t}u_j u_t = (B^2 - sum u_t^2)/2. Hence

J = B(1 + s_0 + U_1/2) - B^2/2 - (1/2) sum_t u_t (U_t - u_t).

Each term of the last sum is >= 0 and zero only if u_t is 0 or U_t. So max J reaches B(1+s_0+U_1/2)-B^2/2 exactly when a subset of the U_t sums to B. Subset sum is NP-complete. The data double to integers.

More generally, let the head be read at (1-theta)s_{t-1}+theta s_t with theta<1/2. Insert idle periods (U=0) between items, each carrying inflow (1/2-theta)(U_t-U_{t+1}), and none in item periods. Then u_t[(1-theta)s_{t-1}+theta s_t] = u_t s_{t-1} - theta u_t^2, and the same computation gives J = const - (1/2-theta) sum u_t(U_t-u_t). So theta = 1/2 is the edge: hard for each rational theta<1/2, polynomial at theta = 1/2. For theta>1/2 nothing is proved here.
