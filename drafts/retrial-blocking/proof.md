# Proof

## Setting
Servers have C >= 2 places. With k jobs a server finishes work at rate mu_k, where 0 = mu_0 < mu_1 <= mu_2 <= ... <= mu_C. (mu_k = k is the loss model of arXiv 2611.06267; mu_k = 1 is a single-server queue with C places.) Arrivals come at rate lambda > 0 per server. Put c_j = mu_j - mu_{j-1} >= 0 for j >= 2.

All statements are about the mean-field fixed points, written with tails x_k = fraction of servers holding at least k jobs, x_0 = 1, x_{C+1} = 0.

**Least loaded of d** (integer or real d > 1): lambda(x_{k-1}^d - x_k^d) = mu_k(x_k - x_{k+1}), k = 1..C; blocking B_LL = x_C^d.

**Retrial with at most D attempts** (D >= 1, real D allowed): the law is pi_k proportional to a^k/(mu_1...mu_k) with a = lambda(1 + p + ... + p^{D-1}) = lambda(1-p^D)/(1-p), p = pi_C; blocking B_D = p^D.

For d or D that is not an integer there is no sampling rule behind these equations. They are then used only as equations, with (1-p^D)/(1-p) as the retrial factor.

Let alpha_k = (1 + d + ... + d^{k-1})/k and **A = d alpha_C = (d + d^2 + ... + d^C)/C**. alpha_k is nondecreasing in k and alpha_1 = 1.

## Theorem
For C >= 2 and d > 1:
1. If D >= A, then B_D < B_LL for every lambda > 0.
2. If 1 <= D <= d, then B_D > B_LL for every lambda > 0.
3. If d < D < A, then B_D > B_LL for all small enough lambda and B_D < B_LL for all large enough lambda.

So B_D < B_LL at every load iff CD >= d + ... + d^C. Also B_A < B_LL < B_d at every load.

## Step 0. Preliminaries

**(0a) Summed equations.** For a distribution with tails x, summation by parts gives, for k >= 1,
sum_{j>=k} mu_j(x_j - x_{j+1}) = mu_k x_k + sum_{j>k} c_j x_j =: L_k(x).
L_k has nonnegative coefficients and mu_k > 0. Summing the LL equations from k to C:
 lambda(x_{k-1}^d - x_C^d) = L_k(x). (LL)
For the birth-death law with parameter a and tails y (a(y_{k-1}-y_k) = mu_k(y_k-y_{k+1})):
 a(y_{k-1} - p) = L_k(y), p = y_C. (BD)
With k = 1: throughput m := L_1(y) = a(1-p). For retrial, m = lambda(1-p^D).

**(0b) LL by backward recursion.** Given z in (0,1], let X_C = z and compute X_{C-1},...,X_0 from (LL), X_{k-1}^d = z^d + L_k(X)/lambda. Every X_k is a continuous strictly increasing function of z, X_0 -> 0 as z -> 0, and X_0 > 1 at z = 1 (X_{C-1}^d = 1 + mu_C/lambda > 1, and X_{k-1} >= X_k by induction from the unsummed equations). So exactly one z gives X_0 = 1; this is the unique LL fixed point x_C. Consequently **X_0(z) < 1 implies z < x_C, and X_0(z) > 1 implies z > x_C.**

**(0c) Retrial.** In the family pi_k ∝ a^k/(mu_1...mu_k), larger a is strictly larger in likelihood ratio, so y_1,...,y_C strictly increase with a, hence so does m = mu_1 y_1 + sum_{j>1} c_j y_j, from 0 to mu_C. So p = P(m) with P continuous, strictly increasing, P -> 1 as m -> mu_C. The fixed point is a root of P(lambda(1-B))^D = B with B in (max(0,1-mu_C/lambda), 1). The left side minus the right is strictly decreasing in B, positive at the left end and negative at B = 1, so the root is unique. **B_D is strictly decreasing in D:** if D' > D and B' = B_{D'} >= B = B_D, then P(lambda(1-B')) <= P(lambda(1-B)) = B^{1/D} < B^{1/D'} <= B'^{1/D'}, contradicting the equation for B'.

**(0d) Tail geometric means.** For the birth-death law, y_k^{1/k} <= y_{k-1}^{1/(k-1)} for 2 <= k <= C.
Proof. pi_{k+i}/pi_k = a^i/(mu_{k+1}...mu_{k+i}) is nonincreasing in k (zero once k+i > C), so y_k/pi_k = sum_i pi_{k+i}/pi_k is nonincreasing in k. Hence rho_k = y_{k+1}/y_k = 1 - pi_k/y_k is nonincreasing in k. Since y_0 = 1, y_k^{1/k} is the geometric mean of rho_0,...,rho_{k-1}, the first k terms of a nonincreasing sequence, and so is nonincreasing in k.

**(0e)** For beta > 1, (1-r^beta)/(1-r) is strictly increasing on [0,1): it is the slope of the chord of the strictly convex t^beta from r to 1.

## Step 1. Part 1
By (0c) it is enough to treat D = A. Fix lambda. Let p, a, y be the retrial-of-A solution, m = a(1-p) = lambda(1-p^A). Run the recursion (0b) from z = p^{alpha_C}; note z^d = p^A. Then for k = C,...,1
 X_{k-1}^d = p^A + (1-p^A) L_k(X)/m. (1)

**Claim:** X_k <= y_k^{alpha_k} for k = 1..C, strictly for k < C.
For k = C it is equality. Suppose it holds for all j >= k, where 2 <= k <= C. Write y = y_{k-1}, beta = d alpha_{k-1} >= d > 1. Since k alpha_k = 1 + d(k-1)alpha_{k-1},
 k(alpha_k - 1) = (k-1)(beta - 1). (2)
For j >= k, alpha_j >= alpha_k and y_j <= y_k <= 1, so X_j <= y_j^{alpha_j} <= y_j y_k^{alpha_k-1}. By (BD),
 L_k(X)/m <= y_k^{alpha_k-1} L_k(y)/m = y_k^{alpha_k-1} (y-p)/(1-p) =: s < 1.
By (0d) and (2), y_k^{alpha_k-1} <= y^{beta-1}. Since beta <= d alpha_C = A, p^A <= p^beta, and t + (1-t)s is increasing in t. So (1) gives
 X_{k-1}^d <= p^beta + (1-p^beta) y^{beta-1} (y-p)/(1-p). (3)
Put r = p/y. Because p < y < 1, we have p < r < 1, and by (0e)
 y^beta - p^beta = y^{beta-1}(y-p)(1-r^beta)/(1-r) > y^{beta-1}(y-p)(1-p^beta)/(1-p).
Therefore X_{k-1}^d < y^beta = y_{k-1}^{d alpha_{k-1}}, i.e. X_{k-1} < y_{k-1}^{alpha_{k-1}}. This proves the claim.

Last step, k = 1 in (1): X_1 < y_1 (strict, as C >= 2), X_j <= y_j^{alpha_j} <= y_j, and the coefficient of X_1 in L_1 is mu_1 > 0. So L_1(X) < L_1(y) = m and X_0^d < p^A + 1 - p^A = 1. By (0b), p^{alpha_C} < x_C, that is B_A = p^A < x_C^d = B_LL. QED

## Step 2. Part 2
By (0c) it is enough to treat D = d. Let p, a, y be the retrial-of-d solution, m = a(1-p) = lambda(1-p^d), and start (0b) from z = p. Claim X_k >= y_k, strictly for k < C. If it holds for j >= k >= 2, then X_{k-1}^d = p^d + (1-p^d)L_k(X)/m >= p^d + (1-p^d)(y_{k-1}-p)/(1-p), which is the chord of t^d between p and 1 evaluated at y_{k-1} in (p,1), so it exceeds y_{k-1}^d strictly. For k = 1, L_1(X) > L_1(y) = m, so X_0 > 1. By (0b) p > x_C, and B_d = p^d > B_LL. QED

## Step 3. Part 3, light load
LL. From (LL), mu_k x_k <= lambda x_{k-1}^d, so x_k -> 0 for k >= 1 as lambda -> 0. Also x_{k+1}/x_k <= (lambda/mu_{k+1}) x_k^{d-1} -> 0 and x_C^d <= x_k^d <= x_k = O(lambda) x_{k-1}^d. Hence all terms of (LL) except lambda x_{k-1}^d and mu_k x_k are negligible and x_k ~ (lambda/mu_k) x_{k-1}^d. By induction x_C ~ K lambda^{1+d+...+d^{C-1}} with K = prod_j mu_j^{-d^{C-j}}, and B_LL ~ K^d lambda^{CA}.
Retrial. p -> 0, a ~ lambda, p ~ lambda^C/(mu_1...mu_C), so B_D ~ (mu_1...mu_C)^{-D} lambda^{CD}.
If D < A, B_D/B_LL ~ const * lambda^{-C(A-D)} -> infinity. QED

## Step 4. Part 3, heavy load (D > d)
In both models 1 - B = m/lambda <= mu_C/lambda, so as lambda -> infinity B -> 1 and all tails x_1..x_C -> 1, pi_C -> 1. LL: mu_k pi_k = lambda(x_{k-1}^d - x_k^d) = lambda d xi^{d-1} pi_{k-1} with xi -> 1, so pi_{k-1}/pi_k ~ mu_k/(d lambda). Retrial: pi_{k-1}/pi_k = mu_k/a ~ mu_k/(D lambda). Let r be the largest k with mu_k < mu_C. Then mu_C - m = sum_{k<=r}(mu_C - mu_k)pi_k is asymptotic to G (d lambda)^{-(C-r)} for LL and to G (D lambda)^{-(C-r)} for retrial with the same G = (mu_C-mu_r) mu_{r+1}...mu_C > 0. Since D > d and C - r >= 1, retrial has the larger m, hence the smaller B = 1 - m/lambda, for all large lambda. QED
(For mu_k = k this is Theorem 3 of arXiv 2611.06267; the argument above is independent of theirs.)

## Step 5. The light-load reversal needs many servers
Let N servers be fixed, d < D <= N, sampled servers distinct. Then as lambda -> 0, B_D/B_LL -> 0 (retrial wins), even if D < A.
*Retrial.* A block needs D full servers, so at least CD jobs in the system. The number of jobs goes up at rate at most N lambda and, when positive, down at rate at least mu_1, so P(at least n jobs) <= (N lambda/mu_1)^n and B_D = O(lambda^{CD}).
*LL.* Fix a set S of d servers. From the empty system (stationary probability -> 1), with probability at least const*lambda^{Cd} the next Cd+1 arrivals all sample exactly S with no departure between them; each of the first Cd joins S and the last is blocked. So B_LL >= const*lambda^{Cd}.
As D > d, the ratio tends to 0. QED
For D >= A this agrees with part 1. For d < D < A it is the opposite of part 3, which concerns N -> infinity at a fixed small load. Step 6 makes that precise.

## Step 6. Many servers at a fixed load
Let d >= 2 and D >= 1 be integers and fix lambda > 0. Let B_D^N and B_LL^N be the stationary blocking probabilities with N servers and distinct samples.

**Claim.** As N -> infinity, B_D^N -> B_D and B_LL^N -> B_LL. Hence, for d < D < A, the ratio B_D^N/B_LL^N tends to infinity if first N -> infinity and then lambda -> 0, but by Step 5 it tends to 0 if lambda -> 0 at any fixed N >= D. So the two limits do not commute in this range.

For mu_k = k the claim is known: arXiv 2611.06267 proves it for retrial (Theorem 1 and Proposition 3) and reports it for least loaded from Xie, Dong, Lu and Srikant (2015). The proof here covers all the rates mu_k above.

*The limiting flow.* Let S be the set of tails 1 >= x_1 >= ... >= x_C >= 0, and consider on S
 x_k' = F_k(x) = (arrival term) - mu_k(x_k - x_{k+1}), k = 1..C,
with arrival term lambda(x_{k-1}^d - x_k^d) for least loaded and lambda(x_{k-1} - x_k)(1 + x_C + ... + x_C^{D-1}) for retrial. F is Lipschitz on S. The flow stays in S, because the mass x_k - x_{k+1} at each level has outflow proportional to itself or smaller, and so cannot become negative. The fixed points of the flow are the solutions of the equations in the Setting, so there is exactly one, x*, by (0b) and (0c).

*Every start leads to x\*, uniformly.* For j different from k, F_k does not decrease when x_j increases, and S is convex. So the flow preserves the order "x_k <= y_k for all k" (Kamke's comparison theorem). Let e(t) and f(t) be the flows started from the all-empty point (the smallest in S) and the all-full point (the largest). As e(h) >= e(0), order preservation gives e(t+h) >= e(t): e increases, and likewise f decreases. Both converge, and by continuity their limits are fixed points, so both limits are x*. Every other flow lies between e(t) and f(t). Hence delta(t) = sup |x(t) - x*|, over all starting points in S, tends to 0.

*N servers stay close to the flow.* Let X(t) be the vector of tails for N servers. If samples were drawn with replacement, its drift would be exactly F(X). Distinct samples can be coupled with these so that they agree unless an index repeats, which has probability O(1/N). So the drift of X is F(X) + O(1/N), uniformly on S. Events occur at total rate at most N(lambda + mu_C), and each changes one coordinate by 1/N. So the martingale part of X has, by Doob's inequality, maximal size O((t/N)^{1/2}) in mean square over [0,t]. Gronwall's inequality then gives, for each fixed t, that the largest distance up to time t between X and the flow from the same start tends to 0 in probability, uniformly in the start.

*Conclusion.* Start the N-server system in its stationary law, so X(t) has that law too. For each fixed t, |X(t) - x*| is at most delta(t) plus a term that tends to 0 in probability as N -> infinity. As delta(t) can be made as small as we like, the stationary law concentrates at x*. An arrival sees the stationary law and is blocked with probability C(N X_C, n)/C(N, n) given X, where n is the number of distinct servers sampled (D or d) and C(.,.) is the binomial coefficient. This differs from X_C^n by O(1/N), so the blocking probability tends to (x*_C)^n, which is B_D or B_LL. Since B_LL > 0, the ratio converges to B_D/B_LL, and part 3 gives the limit lambda -> 0. QED
