# Statement and proof

**Assumptions.** (X_i,Y_i), i=1..n, iid from P_X x K; (X,Y) from Q_X x K, independent; Y real; K any label law given inputs. P_X, Q_X may be known to the rule.
Q_X = w P_X + Q_s (Lebesgue decomposition, Q_s mass where the source has none). A rule maps (data, X, independent randomness) to a measurable set C.
Let N=n+1, W_1..W_N iid copies of w(X) under P_X, V_k = E[k-th largest W]/N, and
V = Q_s(all) + V_1 = int_0^1 n(1-s)^(n-1) R(s) ds, where R(s) = max target mass of a possibly randomized region with source mass <= s (best ROC curve; randomization at the cutoff is needed when w has atoms).
In words: V is the chance that the target input ranks above all n source inputs in w, ties broken at random.

**1. Lower bound.** For every rule, sup_K [ P(Y not in C) + P(|C| = infinity) ] >= V. So a rule with a.s. finite-length sets has worst-case miss >= V, and a
rule with miss <= alpha for all K returns infinite-length sets with target probability >= V - alpha for some K (up to an arbitrarily small amount).
Proof. Order (w(X),U), U uniform, lexicographically and cut into M cells of source mass 1/M, T=1..M; put Q_s in cell M+1. Given T=t let Y be uniform on [0,L_t].
Choose L_1<L_2<... in turn. The joint law of (data, X) given T=t and all calibration cells < t involves only L_1..L_(t-1), and C does not see Y. Hence there is B_t
with P(B_t < |C| < infinity | that event) <= e; take L_t >= B_t/e. Then P(Y in C, |C|<=B_t | event) <= e. So P(miss) >= P(T > max T_i) - P(|C|=infinity) - 2e.
P(T>max T_i) = sum_t Q(T=t)((t-1)/M)^n + Q_s -> int a^n w*(1-a) da + Q_s = V as M grows (w* = decreasing rearrangement of w). QED.

**2. Attained.** C = {y : s(X,y) <= max_i s(X_i,Y_i)} for any fixed score s misses only if the test score is strictly above all others, so by change of measure
miss <= Q_s + E[ w(X_N) 1{N strict top} ] = Q_s + (1/N) E[ sum_i W_i 1{i strict top} ] <= Q_s + E[max W]/N = V, for every K. With s=|y-f(x)| the set is finite.
Hence finite sets at level 1-alpha for all K are possible iff V <= alpha. No shift: V=1/(n+1).

**3. Fewest infinite sets when V > alpha (Q_s=0).** Use the set in 2, but return the whole line with probability f_i=(1-tau/W_i)_+ for the test point, tau a function of the bag.
Miss <= E[max_i W_i(1-f_i)]/N <= E[tau]/N; infinite rate = E[sum_i (W_i-tau)_+]/N. With tau = W_(1) - lam (W_(1)-W_(2)), lam=(V-alpha)/(V-V_2), valid when V_2 <= alpha:
miss <= alpha and infinite rate = V-alpha, matching 1 exactly. If V_2 > alpha, going down to the k-th largest gives rate sum_{j<k} j(V_j-V_(j+1)) + k(V_k-alpha),
which is only an upper bound; the gap to V-alpha is open.

**4. Finite sets that use the slack.** Let a>=0 solve E[max(a sum W, max W)]/N = alpha (a solution with a<=alpha exists iff V<=alpha when Q_s=0; if the left side at a=alpha is alpha, a=alpha).
Run weighted conformal with the bag-dependent level max(a, max W / sum W). Given the unordered bag, miss <= that level and the test weight share never exceeds it, so the
threshold is finite; averaging over bags (weight sum W / N) gives miss <= alpha. Needs the law of w under P_X (unlabelled source inputs), as well as w.

**5. Unknown w.** For any fixed function g of the input, P(g(target) > g of all n source inputs) <= V (same strict-top argument as in 2; with atoms in g use this probability itself, not a randomized ROC integral). It is estimable without labels.

**6. Known scale bound removes the threshold.** Class B(k), 1 <= k < infinity, k known: some unknown law F on [0,inf) has, for every x, s(x,Y)|x stochastically
between S0 ~ F and k*S0, where s=|y-f(x)|, f fixed. Then the smallest worst-case miss of finite rules is 1/(n+1) for every k and every w (also when the target leaves the source).
Attained: C={s<=k max_i s(X_i,Y_i)}. By quantile coupling s_i >= S0_i and s_test <= k S0_test with S0_1..S0_n, S0_test iid, so miss <= P(S0_test > max S0_i) <= 1/(n+1).
(With the j-th smallest score, j=ceil((1-alpha)(n+1)), the same coupling gives miss <= alpha.)
Lower bound: Y = f(X)+E, E independent of X, is in B(k) for every k>=1. Let E be uniform on [0,L_T], T uniform on 1..M, L_1<<...<<L_M chosen as in 1, with T now independent of X.
A finite rule misses up to small terms whenever T > max T_i, with probability sum_t (1/M)((t-1)/M)^n -> 1/(n+1).
If k is finite but not known, V returns: use the construction in 1 with Y = f(X) + L_T U', U' uniform on [0,1]. It has finitely many cells and finite L_t, so with F uniform on [0,L_1] each instance lies in B(L_(M+1)/L_1).

**Credit.** V is the case "one target row, top rank" of Hoeffding's 1951 rank-probability formula; 2 is that formula plus the weighted-exchangeability argument of Tibshirani et al. 2019.
The labels-changed-where-unseen idea in 1 is that of Bhattacharyya and Barber, Prop. A.1, here with ordered scales in place of unseen groups.

**Scope notes from the referee.** Sets have almost surely finite length under every admissible law; f and s are fixed, not fitted on the calibration rows. In 3 put f_i = 0 when W_i = 0. In 4 the averaging needs Q_s = 0; with Q_s > 0 solve the equation for alpha - Q_s instead. The order-statistic version in 6 needs 1/(n+1) <= alpha < 1.
