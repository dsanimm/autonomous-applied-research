# Proofs

## 0. Setting and notation

FCFS single-server queue, i.i.d. interarrival times U >= 0, i.i.d. service times V >= 0, independent of each other. Unit of time: E U = 1.

- b = E U^2 = 1 + c, c = c_a^2 > 0; p = 1/b, so 1-p = c/(1+c).
- rho = E V in (0,1); Var V = rho^2 c_s^2 < infinity; eps = 1 - rho.
- W is the stationary waiting time, Y = W + V the sojourn time, U the next interarrival time (independent of Y), I = (U - Y)^+. The next waiting time is W' = (Y - U)^+ and the next sojourn time is Y' = (Y-U)^+ + V', with V' independent of (Y,U).
- J is geometric: P(J=j) = p(1-p)^j, j >= 0, so E J = c.
- m(x) = E[((x - rho J)^+)^2] = p sum_j (1-p)^j ((x - j rho)^+)^2.

**Theorem 1.** Let Theta in (0, 2(b-rho)) be the unique root of m(b - rho - Theta/2) = Theta^2/4. Then E I^2 >= Theta E I, and hence

    E W <= [c + rho^2 c_s^2 + eps^2]/(2 eps) - Theta/2.                          (T1)

Moreover Theta > eps(1+c), so (T1) is strictly below Daley's bound for all rho in (0,1), c > 0.

**Theorem 2.** Theta >= eps + 2(1 - ln 2) c. Hence for all rho in (0,1)

    E W <= [ (1 - 2(1-ln2)(1-rho)) c_a^2 + rho^2 c_s^2 ] / (2(1-rho)).           (T2)

**Theorem 3.** Formula (3.4) of Chen and Whitt (2020),
[ (2(1-rho)rho/(1-delta)) c_a^2 + rho^2 c_s^2 ]/(2(1-rho)) with delta in (0,1), delta = exp(-(1-delta)/rho), is an upper bound for E W for every such queue with 1/2 <= rho < 1 and c_a^2 <= 2.

**Proposition 4.** If a bound of the form (T2) with 2(1-ln2) replaced by a constant k holds for every GI/GI/1 queue, then k <= 2/3.

For general E U, multiply the right sides by E U. The case c = 0 of the bounds is Kingman's bound.

## 1. The idle-time identity (Marshall 1968; included for completeness)

Let X = V - U, so W' = W + X + I, and W + X = -I when I > 0. For K > 0 let phi_K(t) = t^2 for t < 0 and phi_K(t) = int_0^t 2 min(s,K) ds for t >= 0. Then phi_K(W+X) = phi_K(W') + I^2. phi_K grows linearly on [0,inf). First suppose E W < infinity (true because E V^2 < infinity). Stationarity gives E[phi_K(W+X) - phi_K(W)] = E I^2. The derivative phi_K' is nondecreasing and 2-Lipschitz, so phi_K(W+X) - phi_K(W) = 2 min(W,K) X + R_K with 0 <= R_K <= X^2, and R_K -> X^2 as K -> inf. X is independent of W and E X = -eps, so dominated and monotone convergence give

    2 eps E W = E X^2 - E I^2 = c + rho^2 c_s^2 + eps^2 - E I^2.                 (1)

Taking expectations in W' = W + X + I gives E I = eps. So a lower bound E I^2 >= T E I is the same as E W <= [c + rho^2c_s^2 + eps^2]/(2eps) - T/2.
With T = eps + k c the right side equals [(1 - k eps) c + rho^2 c_s^2]/(2 eps).    (2)

## 2. Properties of m

(i) m = 0 on (-inf,0]. (ii) m(x) = (1-p) m(x-rho) + p (x^+)^2. (iii) m'(x) = 2p sum_j (1-p)^j (x-j rho)^+ is >= 0, nondecreasing, convex, 2-Lipschitz, at most 2x^+, and m'(x) = (1-p) m'(x-rho) + 2p x^+. In particular m is convex and nondecreasing.

Root: T -> m(b-rho-T/2) is nonincreasing, T^2/4 is strictly increasing; at T=0 the first is larger, at T = 2(b-rho) it is 0. So the root Theta exists, is unique, and

    m(b-rho-T/2) >= T^2/4 with 0 <= T < 2(b-rho)  implies  Theta >= T.           (3)

Put a = b - Theta/2 > rho and f(y) = m(a - y) for y >= 0. Then f is bounded, convex, nonincreasing, f = 0 on [a,inf), and f(rho) = Theta^2/4.

## 3. Key lemma

**Lemma.** For every law of U >= 0 with E U = 1, E U^2 = b, and every y >= 0,

    E[ ((U-y)^+)^2 - Theta (U-y)^+ + f((y-U)^+ + rho) ] >= f(y).                 (4)

*Proof.* Let Phi(u) be the bracket at U = u. For u > y, since f(rho) = Theta^2/4, Phi(u) = (u - y - Theta/2)^2. For u <= y, Phi(u) = f(y-u+rho) >= 0.

If y >= a, then f(y) = 0 and Phi >= 0, so (4) holds.

Let 0 <= y < a and delta = a - y in (0,a]. For u > y, Phi(u) = (u - b + delta)^2. For u <= y, Phi(u) = m(delta - rho + u). Put
D0 = m(delta-rho), Delta = m(delta) - D0 = p(delta^2 - D0) by (ii), and q = p delta in (0,1). Define the quadratic

    Q(u) = D0 + beta u + gamma u^2,   beta = 2 Delta - 2 delta,   gamma = p (2 delta - Delta).

Then Q(b) = D0 + b Delta = delta^2, Q'(b) = 2 delta, and E Q(U) = D0 + beta + gamma b = D0 + Delta = m(delta) = f(y). It remains to show Phi >= Q on [0,inf).

*Range of gamma.* h(delta) = 2 delta - Delta has h(0) = 0 and h' = 2 - (m'(delta) - m'(delta-rho)) >= 2 - 2rho > 0. At delta = a, D0 = m(a-rho) = f(rho) = Theta^2/4, so Delta = p(a - Theta/2)(a + Theta/2) = p(b-Theta) b = b - Theta and h(a) = 2b - Theta - b + Theta = b. So 0 <= gamma <= 1.

*u > y.* Phi - Q = (u-b+delta)^2 - Q(u) vanishes to first order at u = b and has leading coefficient 1-gamma, so it equals (1-gamma)(u-b)^2 >= 0.

*0 <= u <= y.* Let s = m'(delta-rho) >= 0. By convexity Phi(u) - D0 >= s u. Since gamma >= 0, beta + gamma u <= beta + gamma y, so it suffices that beta + gamma y <= s. Now y = b - Theta/2 - delta <= b - delta, so y/b <= 1 - q, and 2delta - Delta >= 0, hence

    beta + gamma y = 2Delta - 2delta + (2delta - Delta) y/b <= (1+q) Delta - 2 q delta.

 - If delta < rho: s = 0, D0 = 0, Delta = p delta^2 = q delta, and the bound is -q(1-q) delta <= 0 = s.
 - If delta >= rho: m' is convex, so the trapezoid rule and (iii) give Delta = int_{delta-rho}^{delta} m' <= (rho/2)(s + (1-p)s + 2q) <= rho(s+q). Therefore
   (1+q)Delta - 2q delta - s <= s[(1+q)rho - 1] + (1+q) rho q - 2 q delta.
   Here (1+q)rho - 1 <= q and 0 <= s <= 2(delta - rho), so this is at most 2(delta-rho) q + (1+q) rho q - 2 q delta = -rho q (1-q) <= 0. QED

## 4. Theorem 1

Apply (4) with y = Y (independent of U) and take expectations:
E I^2 - Theta E I + E f((Y-U)^+ + rho) >= E f(Y). Since f is convex and E V' = rho, Jensen's inequality conditional on (Y,U) gives E f((Y-U)^+ + rho) <= E f((Y-U)^+ + V') = E f(Y') = E f(Y). All terms are finite because f is bounded. So E I^2 >= Theta E I, and (T1) follows from (1).

*Strictly better than Daley.* Daley's bound is (2) with T = eps b. For T = eps b, x = b - rho - T/2 satisfies x - rho c = eps b/2 > 0. By Jensen, m(x) >= (E(x-rho J)^+)^2 >= (x - rho c)^2 = T^2/4, and the first inequality is strict since (x-rho J)^+ is not constant. So Theta > eps b (T < 2(b-rho) because x > 0). QED

*Remark (dependence).* The proof uses only: a stationary sequence with E V^2 < inf, E W < inf; conditional on the past (including Y_n), U_n has mean 1 and second moment b; conditional on the past (including Y_n, U_n), V_{n+1} has mean rho. Then E[V_nU_n] = rho, and (1), (4) and the Jensen step hold unchanged with Var V the stationary variance. So service times may depend on the state or on one another through higher moments. Serially correlated interarrival times are not covered.

## 5. Theorem 2

Write l = ln 2, k0 = 1 - l, e = eps/2, T = 2(e + k0 c). Then x = b - rho - T/2 = e + l c > 0. By (3) we need

    G = E[((e + l c - rho J)^+)^2] - (e + k0 c)^2 >= 0,   where rho = 1 - 2e.

**(a) e >= k0.** By Section 4, Theta > 2e(1+c) >= 2e + 2 k0 c.

**(b) e < k0, 0 < c <= 2.** Keep the J = 0 term, of probability 1/(1+c). It suffices that h(c) = e + l c - sqrt(1+c)(e + k0 c) >= 0. As sqrt(1+c)(e+k0 c) = k0 (1+c)^{3/2} + (e-k0)(1+c)^{1/2} is convex, h is concave; h(0) = 0 and h(2) = 2l - 2 sqrt3 k0 - (sqrt3 - 1) e > 2l - k0(3 sqrt3 - 1) = 0.0987... > 0.

**(c) e < k0, c > 2.** Fix c and regard G as a function of rho in [0,1], e = (1-rho)/2. With D = e + l c - rho J, dD/drho = -(1/2+J), so
G' = -E[(1+2J) D^+] + e + k0 c and, almost everywhere, G'' = (E[(1+2J)^2; D>0] - 1)/2.
We show G convex, G(1) >= 0, G'(1) <= 0; then G >= 0 on [0,1].

*G(1) >= 0.* Let E be exponential with mean 1. Given E, let N be Poisson(cE); then N has the law of J and E[N|E] = cE. By conditional Jensen, E((lc - J)^+)^2 >= c^2 E((l-E)^+)^2 = c^2 [l^2 - 2l + 2(1-e^{-l})] = c^2(1-l)^2.

*Convexity.* For rho < 1, J <= l c implies D > 0. Let n = floor(l c) >= 1. If c <= 8, the terms J = 0,1 give (1+10c)/(1+c)^2 >= 1. If c > 8, then n >= 5 and (1-p)^j = (1+1/c)^{-j} >= e^{-j/c} >= 1/2 for j <= n, and sum_{j<=n}(1+2j)^2 = (n+1)(2n+1)(2n+3)/3 >= lc * 11*13/3 >= 33c, so the expectation is at least 33c/(2(1+c)) >= 1.

*G'(1) <= 0*, that is A(c) := E[(1+2J)(lc-J)^+] >= k0 c.
 - 2 <= c <= 5. The terms J = 0,1 give [l c(1+c) + 3c(lc-1)]/(1+c)^2, which is >= k0 c iff l(1+c) + 3(lc-1) - k0(1+c)^2 >= 0. This is concave in c and equals 0.476... at c=2 and 0.509... at c=5.
 - 5 <= c <= 7. Here lc > 3, and (1-p)^j >= (5/6)^3 for j <= 3, so A >= (125/216)(16 l c - 34)/(1+c). It is >= k0 c iff (125/216)(16lc-34) >= k0 c(1+c): linear against convex, true at c=5 (12.41 > 9.21) and c=7 (25.25 > 17.19), so true between.
 - c >= 7. E(lc-J)^+ >= c E(l-E)^+ = c(l - 1/2) as above. With x = lc and n = floor(x) >= 4: E[J(x-J)^+] >= (p/2) sum_{j<=n} j(n-j) = (p/2) n(n^2-1)/6 >= (p/12)(12/25) x^3, because n(n-1)/(n+1)^2 >= 12/25 for n >= 4. So 2E[J(x-J)^+] >= 0.08 l^3 c^3/(1+c) >= 0.08 l^3 (49/8) c = 0.163... c >= (3/2 - 2l) c = 0.1137... c, and A >= c(l - 1/2 + 3/2 - 2l) = k0 c. QED

(T2) is (2) with k = 2(1 - ln 2).

## 6. Theorem 3

Let eta = (1-delta)/rho, so rho = (1-e^{-eta})/eta, a decreasing bijection from (0,inf) to (0,1). Put
r = 1/eps - 2/eta. Then 1 - r eps = 2 eps/eta = 2 eps rho/(1-delta), so by (2) formula (3.4) is exactly the bound with T = eps + r c. By (3) and (T1) it is enough that G(rho,c) := m(b-rho-T/2) - T^2/4 >= 0.

*Monotonicity of r.* int_0^1 (1-s)e^{-eta s}ds = eps/eta and int_0^1 (1-s)^2 e^{-eta s}ds = (1-2eps/eta)/eta, so r is their ratio: the mean of 1-s under the density proportional to (1-s)e^{-eta s} on [0,1]. Raising eta shifts this law to smaller s in likelihood ratio order, so r increases in eta and decreases in rho. Its limits are 1 (rho -> 0) and 2/3 (rho -> 1).

*0 < c <= 0.9, rho >= 1/2.* Keep J = 0: it suffices that h(c) = e + (1-r/2)c - sqrt(1+c)(e + rc/2) >= 0, e = eps/2. Since e <= 1/4 < 1/3 < r/2, h is concave as in 5(b), and h(0) = 0. So h(0.9) >= 0 suffices; this one-variable inequality is checked on 400 intervals of eta covering [0,8/5].

*0.9 <= c <= 2, rho >= 1/2.* On a box eta in [e1,e2], c in [c1,c2], let rho+ = rho(e1), rho- = rho(e2), r+ = r(e2). As x = b-rho-T/2 = eps/2 + (1-r/2)c, and J is stochastically increasing in c,
G >= E[((x- - rho+ J_{c2})^+)^2] - ((1-rho-)/2 + r+ c2/2)^2,  x- = (1-rho+)/2 + (1-r+/2)c1.
`verify_region.py` finds a cover by 695 boxes on which the right side is >= 0, using rational numbers only, with the two integrals enclosed by alternating series. QED (computer-assisted in this section only)

## 7. Proposition 4

Take V = rho (c_s = 0) and U = b with probability 1/b, else 0. I > 0 only at the arrivals with U = b. Observed at those epochs and divided by b, the queue is a D/GI/1 queue with interarrival time 1 and service time (rho/b)N, N geometric on {1,2,...} with mean b. As b -> inf the service law converges, with its means, to an exponential with mean rho, so the stationary sojourn time converges in law to that of D/M/1, which is exponential with rate eta = (1-delta)/rho. Since I/b is a bounded continuous function of it, E I^2/(b E I) -> E((1-Y)^+)^2/E(1-Y)^+ = (1-2eps/eta)/eps = r(rho). A bound with constant k requires E I^2/E I >= eps + k(b-1); divide by b and let b -> inf: k <= r(rho). Let rho -> 1: k <= 2/3. QED
