# Setting and conventions
d >= 2 options share one divisible budget; an allocation is x in the simplex D = {x >= 0, sum x_j = 1}. An agent is a vector
u >= 0, u != 0, with utility u(x) = sum_j u_j x_j. No upper bound, normalization or Lipschitz constant is assumed. (Equivalently:
x is a lottery over d outcomes with arbitrary non-negative utilities.) For lam > 0 and agents u_1..u_m let

  x = argmax over D of  sum_i log u_i(x) + lam * sum_j log x_j.                                   (R)

The objective is strictly concave and tends to -infinity at the boundary, so x is unique and all x_j > 0. Write v_i = u_i/u_i(x), T = m + lam d.
Stationarity gives sum_i v_ij + lam/x_j = mu for all j; multiplying by x_j and summing gives mu = T. So

  sum_i v_ij + lam/x_j = T for every j.                                                          (K)

Hence for every y in D:  sum_i u_i(y)/u_i(x) + lam sum_j y_j/x_j = T.                              (K')
Also v_ij <= 1/x_j (since u_i(x) >= u_ij x_j), and x_j >= lam/T.
For a distribution P on agents, G_j(x) = E_P[u_j/u(x)] and M(x) = max_j G_j(x) = sup_{y in D} E_P[u(y)/u(x)] (linear in y).

**What M means.** (i) Markov: for every y in D and t > 0, P(u(y) >= t u(x)) <= M/t. (ii) Core: let S be a set of agents with
share P(S) = s > 0, and y >= 0 with sum y_j <= s (their proportional share of the budget). If u(y) >= g u(x) for all u in S then
g s <= E[1_S u(y)/u(x)] <= sum_j y_j G_j(x) <= s M, so g <= M. No group of any size can improve all its members by a factor above M.

# Theorem 1 (rival fixed in advance, expectation)
Let u_1..u_{n+1} be exchangeable, n >= 0, and x_n the rule (R) on the first n. For every fixed y in D, E[u_{n+1}(y)/u_{n+1}(x_n)] is at most
 (a) (1 + sqrt((d-1)/(n+1)))^2      with lam = sqrt((n+1)/(d-1));
 (b) 1 + d(d+2)/(n+1)               with lam = d+2.

Proof. Let x be (R) on all n+1 agents (T = n+1+lam d) and z = x^{-i} be (R) without agent i. By exchangeability
E[u_{n+1}(y)/u_{n+1}(x_n)] = E[ (1/(n+1)) sum_i a_i r_i ],  a_i = u_i(y)/u_i(x),  r_i = u_i(x)/u_i(x^{-i}).           (1)

Step 1, an identity. Fix i, r_k = u_k(x)/u_k(z), q_j = x_j/z_j. (K') for z at the point x: sum_{k!=i} r_k + lam sum_j q_j = T-1.
(K') for x at the point z: sum_{k!=i} 1/r_k + 1/r_i + lam sum_j 1/q_j = T. Add, and subtract 2(n + lam d) = 2T-2:
  sum_{k!=i} (r_k + 1/r_k - 2) + lam sum_j (q_j + 1/q_j - 2) = 1 - 1/r_i.                                            (2)
The left side is >= 0, so r_i >= 1.

Step 2, stability. Let q = max q_j; q >= 1, and r_i <= q since r_i is a weighted average of the q_j. (2) gives lam (q-1)^2/q <= 1 - 1/q = (q-1)/q,
so q <= 1 + 1/lam. Thus r_i <= 1 + 1/lam and 1 - 1/r_i <= 1/(1+lam). Now (2) gives lam (1-q_j)^2/q_j <= 1/(1+lam) for each j. The function
(1-t)^2/t decreases on (0,1] and equals 1/(lam(1+lam)) at t = lam/(1+lam). So every q_j >= c := lam/(1+lam), and every r_k >= c.

Step 3, part (a). By (K') and sum_j y_j/x_j >= sum_j y_j = 1: sum_i a_i <= n+1+lam(d-1). With Step 2 the expectation (1) is at most
(1+1/lam)(1+lam(d-1)/(n+1)), which equals (a) at the stated lam.

Step 4, leverage. Let e = x - z, so sum_j e_j = 0 and v_k.e = 1 - 1/r_k. Then r_k + 1/r_k - 2 = r_k (v_k.e)^2 and q_j + 1/q_j - 2 = q_j (e_j/x_j)^2.
Add r_i (v_i.e)^2 = r_i(1-1/r_i)^2 to both sides of (2). The right side becomes (1-1/r_i)(1 + r_i - 1) = r_i - 1, so with
H = sum_k v_k v_k^T + lam diag(1/x_j^2):  r_i - 1 >= c e^T H e.
Let h_i = max{(v_i.f)^2/(f^T H f): f != 0, sum f_j = 0}. Then (1-1/r_i)^2 <= h_i e^T H e <= h_i (r_i-1)/c. If r_i > 1, divide by r_i - 1:
r_i - 1 <= h_i r_i^2/c <= (1+1/lam)^3 h_i; if r_i = 1 this is trivial. On the (d-1)-dimensional space sum f_j = 0, sum_i h_i is the trace
of H^{-1} sum_i v_i v_i^T (both restricted), and sum_i v_i v_i^T <= H, so sum_i h_i <= d-1.

Step 5, part (b). a_i = sum_j y_j v_ij <= sum_j y_j/x_j =: B. So sum_i a_i(r_i - 1) <= B (1+1/lam)^3 (d-1). With lam = d+2 this is <= lam B, because
(d+3)^3 (d-1) = d^4+8d^3+18d^2-27 <= d^4+8d^3+24d^2+32d+16 = (d+2)^4. By (K') sum_i a_i = T - lam B.
Hence sum_i a_i r_i <= T = n+1+d(d+2). Divide by n+1. QED

# Theorem 2 (rival and group chosen after seeing x_n, high probability)
Let n >= 3, 0 < delta < 1, u_1..u_n i.i.d. from P. Put K = 1 + floor(log(n+d)/log(1+1/n)), L = d log K + log(d/delta), A = sqrt(dL/(2n)), lam = L/(2A).
With probability >= 1-delta the rule (R) on the sample satisfies
  M(x_n) <= (1+1/n) * (2A/(1-exp(-2A))) * (1+A).
The right side is 1 + 2A + O(A^2 + 1/n), so M <= 1+eps needs n of order d(d log n + log(d/delta))/eps^2.

Proof. Write k = 1/n, w = 2A, T = n+lam d. K >= 2 gives L >= d log 2, so lam^2 = nL/(2d) >= n log(2)/2 > 1 and T/lam <= n+d.
One point: fix z > 0 and j. W = z_j u_j/u(z) lies in [0,1] and has mean z_j G_j(z). By convexity E exp(-wW) <= 1-(1-e^{-w}) z_j G_j(z) <= exp(-(1-e^{-w}) z_j G_j(z)).
Markov's inequality for exp(-w sum W_i): with probability >= 1 - e^{-L}, w sum_i z_j u_ij/u_i(z) >= (1-e^{-w}) n z_j G_j(z) - L.             (3)
Net: let N be the vectors with all coordinates in {(lam/T)(1+k)^l : l = 0..K-1}. It is fixed before sampling and has K^d points. A union bound over N and j
costs d K^d e^{-L} = delta. So (3) holds for all z in N and all j with probability >= 1-delta.
Transfer: x = x_n has lam/T <= x_j <= 1. Round each x_j down to the grid: z in N with z_j <= x_j <= (1+k) z_j. Then u(z) <= u(x) <= (1+k) u(z), so G_j(x) <= G_j(z)
and sum_i u_ij/u_i(z) <= (1+k) sum_i v_ij = (1+k)(T - lam/x_j) by (K). Divide (3) by z_j >= x_j/(1+k):
 (1-e^{-w}) n G_j(x) <= w(1+k)(T - lam/x_j) + (1+k) L/x_j = w(1+k) T,
because w lam = L: the regularizer cancels the sampling error of every option exactly. Divide by n and use lam d/n = dL/(2An) = A. QED

# Theorem 3 (no rule beats order d/n)
For every rule, even randomized, that maps n >= 0 sampled agents to an allocation, there are a distribution P and a fixed option y = e_j with
 E[u(y)/u(x_n)] >= 1 + (2(sqrt2-1)d - 1)/(n+d+1).
Proof. Agents are single-minded: u = e_j with probability p_j, so E_u[u(e_j)/u(x)] = p_j/x_j. Draw p uniformly from D, then j with probability p_j. The worst case is at least
the average, E sum_j p_j^2/x_j. Given counts N_j, E[p_j^2] = (N_j+1)(N_j+2)/((n+d)(n+d+1)). By Cauchy-Schwarz, for x in D,
sum_j E[p_j^2]/x_j >= (sum_j sqrt((N_j+1)(N_j+2)))^2/((n+d)(n+d+1)). For a >= 1, sqrt(a(a+1)) - a is increasing, hence >= sqrt2-1 =: b.
So the sum of roots is >= m + bd with m = n+d, and (m+bd)^2/(m(m+1)) >= (m+2bd)/(m+1). QED

# Remarks
* Without the regularizer no such bound exists. Take u = e_1 or e_2 with probabilities p, 1-p. With probability (1-p)^n > 0 the sample misses the first type, the unregularized rule sets
  x_1 = 0, and the ratio for y = e_1 is infinite.
* Biased sampling: if agents are sampled from Q and dP/dQ <= B, then E_P[f] <= B E_Q[f] for f >= 0. All upper bounds hold for P after multiplication by B.
* Theorem 1 covers sampling without replacement from a finite population, for a random unsampled agent.
* Reading u as a vector of gross asset returns, x_n is a log-optimal portfolio with a log barrier and u(y)/u(x_n) is a rival's wealth relative to it.
* Trivial benchmark: x = (1/d,...,1/d) always has M <= d.
