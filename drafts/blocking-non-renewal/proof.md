# Limit of call congestion over time congestion in MAP/M/s/0

## 1. Setting

Arrivals: a Markovian arrival process (MAP) with phases 1..m. D0 holds the rates of phase changes without arrival (and the negative diagonal), D1 >= 0, D1 != 0, the rates of phase changes with one arrival (i = j allowed). D = D0 + D1 is an irreducible generator with stationary law pi. Time is scaled so that the arrival rate is pi D1 1 = 1 (1 also denotes the column of ones). An MMPP is the case D1 = diag(rates).

There are s servers and no waiting room; service is exponential with mean alpha = alpha_s, independent of arrivals. Assume alpha_s -> infinity and s/alpha_s -> gamma in (0, infinity). gamma = 1 is the regime of Li and Whitt's Corollary 3 and Conjecture 1.

State: (n, i), n = number of free servers, i = phase. An arrival takes n to n-1 if n >= 1 and is blocked if n = 0 (the phase still changes). A service completion takes n to n+1 at rate (s-n)/alpha_s. From any state every (0,j) is reachable (follow a path of D with many arrivals; once at level 0 stay there), and from level 0 every level is reachable, so the finite chain is irreducible. Let x_n be the row vector of stationary probabilities at level n and q_s = x_0/(x_0 1). Then

 B_T = x_0 1 (time congestion), B_C = x_0 D1 1 / 1 (blocked arrivals per arrival), **B_C/B_T = q_s D1 1.** (1)

**Conjectured limit.** U(t) is the expected number of arrivals in (0,t] after an arbitrary arrival. The phase just after an arbitrary arrival has law p = pi D1, and the integral of e^{-t} dU(t) is the expected number of arrivals in an independent Exp(1) time, so

 U^(1) = p (I - D)^{-1} D1 1. (2)

For a renewal process this is f^(1)/(1-f^(1)). Conjecture 1 says B_C/B_T -> U^(1) when gamma = 1.

**Limit chain.** Same transitions on levels n = 0,1,2,... but with constant upward rate gamma. Its transitions from n >= 1 do not depend on n.

Notation for the limit chain: G(i,j) = P(the first visit to level 0 is in phase j | start (1,i)); G_N(i,j) = the same with "and level N is not visited before" (N >= 2). G_N increases to G as N -> infinity. By homogeneity, first passage from level k to k-1 before level N has matrix G_{N-k+1}. Conditioning on the first jump from (1,i),

 D1 + (D0 - gamma I) G + gamma G^2 = 0. (3)

**G is the minimal nonnegative solution of (3).** Equation (3) can have several nonnegative solutions; for Poisson arrivals (m = 1) they are 1 and 1/gamma. Let H >= 0 be any of them. Let F_n(i,j) be the probability that the limit chain started at (1,i) reaches level 0 within n jumps and first does so in phase j, so F_0 = 0. Let L be the diagonal matrix with entries gamma - D0(i,i), the total jump rates, and let D0' be D0 with its diagonal set to zero. Condition on the first jump. It is an arrival (level 0 is reached), a phase change without arrival (level 0 must then be reached within n jumps), or a completion (the chain must then pass from level 2 to 1 and from 1 to 0, and each passage takes at most n jumps). Hence

 F_{n+1} <= L^{-1} [ D1 + D0' F_n + gamma F_n^2 ] entry by entry.

The right side does not decrease when F_n is increased, and (3) says that it equals H when F_n is replaced by H. As F_0 = 0 <= H, induction gives F_n <= H for all n. Since F_n increases to G, G <= H.

## 2. Result

**Theorem 1.** Let eta be the largest eigenvalue of G and g >= 0 its left eigenvector, g G = eta g, g 1 = 1 (unique by Lemma 1). Put M = gamma I - D0 - gamma G. Then for every gamma in (0, infinity)

 B_C/B_T -> R = eta / ( g M^{-1} 1 ), (4)

and the phase just after a blocked arrival converges in law to g. For gamma <= 1, eta = 1. If D1 is invertible, R = 1/(g D1^{-1} 1).
Equivalently R = gamma u (gamma I - D)^{-1} D1 1, where u is the limiting law of the phase at the start of a full period; the conjecture has p in place of u.

**Theorem 2 (two-state MMPP, gamma = 1).** Arrival rates a > 1 > b >= 0, mean rate 1, and r = sum of the two switching rates. Let c = (a-1)(1-b) (the variance of the rate) and let z be the smaller root of z^2 - (a+b+r) z + ab = 0. Then 0 <= z < 1 and

 B_C/B_T -> 1 + c/(1 + r - z), while U^(1) = 1 + c/(1 + r). (5)

z = 0 exactly when b = 0 (interrupted Poisson, a renewal process). So Conjecture 1 fails, always by being too small, for every two-state MMPP with two different positive rates. For fixed a > 1, with b = 1-e, r = e^2, e -> 0, the true limit tends to a and U^(1) tends to 1.

**Corollary (hyperexponential renewal stream plus Poisson stream).** Two independent streams of rate 1/2, one Poisson, one renewal with hyperexponential H2 gaps, balanced means, squared coefficient of variation 4. Then B_T/B_C -> 1/(1 + 0.15/(0.2+sqrt(0.35))) = 0.84070, while 1/U^(1) = 8/9 = 0.88889.

## 3. Lemmas

**Lemma 1.** Let J be the set of j such that column j of D1 is not zero. For N >= m+1 and for G itself, entry (i,j) is positive if j is in J and zero otherwise. For N >= 2, G_N has no zero row. Hence G has a simple eigenvalue eta in (0,1] equal to its spectral radius, a unique left eigenvector g as above, positive exactly on J, and every row of G^K divided by its sum tends to g as K -> infinity.

Proof. Level 0 is entered by an arrival, so its phase lies in J. Let j be in J and D1(k,j) > 0. Take a path without repeated phases from i to k in the graph of D, using a <= m-1 arrivals. Starting at (1,i), make a service completions first (level 1+a <= m), follow the path (level 1, phase k), then the arrival k -> j. This has positive probability, stays at levels 1..m, and ends at (0,j). No zero row: D is irreducible and D1 != 0, so from every phase an arrival can occur before the next service completion. The rest is Perron-Frobenius: a left eigenvector of G for a nonzero eigenvalue is supported on J, the nonzero eigenvalues of G are those of the positive square block G_JJ, and for K >= 1 the columns J of G^K are (columns J of G)(G_JJ)^{K-1}, while its other columns are zero. []

**Lemma 2.** If gamma <= 1, G 1 = 1 and eta = 1. If G 1 != 1, every row sum of G is < 1 and eta < 1.

Proof. Until level 0 is hit, the level is a free walk: completions at rate gamma minus arrivals of a MAP of rate 1. We observe it at times that split it into i.i.d. pieces. If m = 1, observe it at integer times: the increments are differences of independent Poisson variables with means gamma and 1. If m > 1, wait until a fixed phase is first hit, which takes a finite time, and then observe the walk at the successive returns to that phase after leaving it. The phase process is finite and irreducible, so the pieces between returns are i.i.d. with finite mean length, and by renewal reward the mean increment is (gamma-1) times that length. In both cases the increments are i.i.d. and integrable, have mean <= 0, and are not constant because the completions are Poisson and independent of the arrivals. If the mean is negative, the walk tends to -infinity by the strong law of large numbers; if it is zero, a nonconstant i.i.d. walk oscillates and has lim inf = -infinity. The level goes down only in steps of one, so level 0 is hit almost surely. If some row sum is < 1, say from phase l, then from (1,i) the chain can reach (1,l) without touching level 0 (completions first, then a path from i to l), so row i also has sum < 1; then eta <= the largest row sum < 1. []

**Lemma 3.** Let T_N(i,j) be the probability, for the limit chain started at (N-1,i), of hitting level 0 in phase j before visiting level N. Then max_i || T_N(i,.)/(T_N 1)(i) - g || -> 0 as N -> infinity.

Proof. Passing down one level at a time, T_N = G_2 G_3 ... G_N. No factor has a zero row, so neither has T_N. Fix K. For N > K+1, T_N = Y P with P = G_{N-K+1}...G_N and Y >= 0, so each normalised row of T_N is a convex combination of normalised rows of P. As N -> infinity, P -> G^K, whose rows are nonzero; so the limit superior of the distance in the lemma is at most the largest distance of a normalised row of G^K from g. Let K -> infinity and use Lemma 1. []

**Lemma 4.** Let Gs(i,j) be the probability that the finite chain with s servers, started at (1,i), first hits level 0 in phase j. Then, as s -> infinity, Gs -> Gbar := G + (1 - G 1) g.

Proof. Fix N and let s > N. Let Gs_N and Ts_N be the finite-s versions of G_N and T_N. The finite chain hits level 0 with probability one: either before visiting N, or after one or more visits to N. In the second case consider the successive times at which it steps from N down to N-1; the attempt that succeeds starts at (N-1,l) for some l and hits 0 before N. By the strong Markov property, the probability of hitting level 0 in phase j on the r-th attempt started in phase l is P(r-th attempt occurs, in phase l) Ts_N(l,j). Hence row i of Gs equals

 Gs_N(i,.) + (1 - (Gs_N 1)(i)) w_i, with w_i a convex combination of normalised rows of Ts_N.

Gs_N and Ts_N are absorption probabilities of a chain on the finitely many levels below N whose rates converge, (s-n)/alpha_s -> gamma for each n < N, to those of a chain that is absorbed almost surely; so they converge to G_N and T_N. Therefore limsup_s || Gs - G_N - (1 - G_N 1) g || <= the quantity in Lemma 3 for this N. Let N -> infinity. []

## 4. Proof of Theorem 1

Watch the finite chain only while it is at level 0. It changes phase with rates D0 + D1 (blocked arrivals included) and leaves upward at rate s/alpha_s, returning with phase law Gs. So q_s is the stationary law of the generator K_s = D - (s/alpha_s)(I - Gs). By Lemma 4, K_s -> K = D - gamma (I - Gbar). Gbar is stochastic, so K is a conservative generator, irreducible because D is. Its stationary law q is unique, so q_s -> q, and by (1) B_C/B_T -> R := q D1 1. The phase after a blocked arrival has law q_s D1/(q_s D1 1) -> q D1/R. (R > 0 since q > 0.)

Identify q D1. By (3), M G = D1. M is minus the generator of the limit chain watched at level 1 and killed when it hits level 0 or never returns to level 1; killing can be reached from every phase, so M is invertible and M^{-1} >= 0. Further K = D1 - M + gamma (1 - G1) g, so q K = 0 reads

 q M = q D1 + k g, k = gamma q (1 - G1) >= 0. (6)

Multiply on the right by G: q D1 = q D1 G + k eta g.
If G1 = 1, then k = 0 and q D1 is a nonnegative nonzero left eigenvector of G for the eigenvalue 1, so q D1 = R g. If not, eta < 1, I - G is invertible, and q D1 = k eta g (I-G)^{-1} = (k eta/(1-eta)) g, again a multiple of g, so q D1 = R g.
Now (6) gives q = (R+k) g M^{-1}; summing, R + k = 1/(g M^{-1} 1); and R g = q D1 = (R+k) g M^{-1} D1 = (R+k) g M^{-1} M G = (R+k) eta g. So R = eta/(g M^{-1} 1). If D1 is invertible, q = R g D1^{-1} and q 1 = 1 gives R = 1/(g D1^{-1} 1).

Full periods: each starts with phase law proportional to x_1 D1 and the level-0 balance is x_0((s/alpha_s) I - D) = x_1 D1. Hence q_s = (s/alpha_s) u_s ((s/alpha_s) I - D)^{-1}, with u_s the phase law at the start of a full period, and the last form in Theorem 1 follows in the limit, with u = q(gamma I - D)/gamma = q Gbar. []

**Renewal check.** For phase-type renewal arrivals D1 = d a with d = -D0 1 and a a probability vector. Every arrival, hence every start of a full period, leaves the phase with law a; also p = pi d a = a. So u = p and R = gamma a (gamma I - D)^{-1} D1 1 = gamma f^(gamma)/(1 - f^(gamma)), the known formula.

## 5. Proof of Theorem 2

Here gamma = 1, L = diag(a,b), D0 = Q - L, Q = [[-r1, r1],[r2, -r2]], r = r1 + r2. Mean rate one means (r2 a + r1 b)/r = 1, so

 r1 = r (a-1)/(a-b), r2 = r (1-b)/(a-b), pi = ((1-b), (a-1))/(a-b), variance of the rate = (a-1)(1-b) = c.

*Conjectured value.* Let y = (a-1, b-1)^T. pi y = 0 and a vector with pi y = 0 satisfies Q y = -r y. The rate vector is 1 + y, so (I-Q)^{-1}(1+y) = 1 + y/(1+r), and (2) is pi L (1 + y/(1+r)) = 1 + c/(1+r).

*True value, b = 0.* Arrivals leave the phase in state 1, so the process is renewal and R = U^(1); also z = 0. So (5) holds.

*True value, b > 0.* Both columns of D1 = L are nonzero, so G is a positive 2x2 stochastic matrix (Lemmas 1, 2). It has eigenvalue 1 and a second real eigenvalue w, |w| < 1, with right eigenvector v; and g v = 0 because g belongs to eigenvalue 1. Applying (3) to v gives P(w) v = 0 with

 P(w) = L + w(Q - L - I) + w^2 I = (1-w) L + w Q - w(1-w) I.

Since r1 r2 cancels and r2(a-w) + r1(b-w) = r(1-w),

 det P(w) = [(1-w)(a-w) - w r1][(1-w)(b-w) - w r2] - w^2 r1 r2 = (1-w)^2 [ (a-w)(b-w) - r w ].

The bracket f(w) = w^2 - (a+b+r)w + ab has f(0) = ab > 0 and f(1) = -(c + r) < 0, so one root z is in (0,1) and the other exceeds 1. Hence w = z.
Use r z = (a-z)(b-z), which also shows z < b. The first row of P(z) v = 0 is [(1-z)(a-z) - z r1] v1 + z r1 v2 = 0, and g1 v1 + g2 v2 = 0, so g1/g2 = [(1-z)(a-z) - z r1]/(z r1). Here

 z r1 = (a-z)(b-z)(a-1)/(a-b),
 (1-z)(a-z) - z r1 = (a-z)[(1-z)(a-b) - (b-z)(a-1)]/(a-b) = (a-z)(1-b)(a-z)/(a-b).

So g is proportional to ( (a-z)(1-b), (b-z)(a-1) ). By Theorem 1, R = 1/(g1/a + g2/b) = ab(g1+g2)/(b g1 + a g2). For these unnormalised entries

 g1 + g2 = (a-b)(1-z), b g1 + a g2 = (a-b)[ab - z(a+b-1)],

so R = ab(1-z)/(ab - z(a+b-1)). From f(z) = 0, ab = z(a+b+r-z). Hence R = (1-z)(a+b+r-z)/(1+r-z). Put t = a+b+r-z, the larger root. (1-z)(1-t) = f(1) = -(c+r), so (1-z) t = (1-z) + (1-z)(t-1) = 1 - z + c + r and R = 1 + c/(1+r-z).

*Comparison.* 1 + r - z > 0 and z > 0, c > 0, so R > U^(1).

*Unbounded error.* Fix a, let b = 1-e, r = e^2, so c = (a-1)e. From (a-z)(b-z) = r z with z < b < 1, 0 < b - z = r z/(a-z) < e^2/(a-1). So 1 + r - z = e + O(e^2), R -> 1 + (a-1) = a, and U^(1) = 1 + (a-1)e/(1+e^2) -> 1. []

*Corollary.* H2 with balanced means, rate 1/2, squared coefficient of variation 4 mixes exponential rates h and 1-h with probabilities h and 1-h, where h = (1+sqrt(0.6))/2. Its gap transform is (0.8 x + 0.1)/(x^2 + x + 0.1), using h^2+(1-h)^2 = 0.8 and h(1-h) = 0.1. An interrupted Poisson process with on-rate l, on-to-off rate o1 and off-to-on rate o2 has gap transform (l x + l o2)/(x^2 + (l+o1+o2) x + l o2); l = 0.8, o1 = 0.075, o2 = 0.125 gives the same. So the stream is this interrupted Poisson process, and adding a Poisson stream of rate 0.5 gives a two-state MMPP with a = 1.3, b = 0.5, r = 0.2 and mean rate 0.8*0.125/0.2 + 0.5 = 1. Then c = 0.15, z^2 - 2z + 0.65 = 0, z = 1 - sqrt(0.35), and R = 1 + 0.15/(0.2 + sqrt(0.35)) = 1.18949, U^(1) = 1 + 0.15/1.2 = 1.125. []
