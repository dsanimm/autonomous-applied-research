# Statement

P: maximize sum_{t=1}^T (c_t s_t^2 + d_t s_t) subject to lo_t <= s_t <= hi_t and A_t <= s_{t-1} - s_t <= B_t, s_0 given; c_t, d_t of any sign.

**Theorem.** P can be solved with a number of arithmetic operations and comparisons polynomial in T (O(T^4)), for arbitrary data, and in polynomial time for rational data.

By (2) of proof.md this covers the no-spill reservoir problem with average head, prices of any sign, any minimum releases, and limits varying by period.

# Recursion

f_T = g_T, W_{t-1}(s) = max{ f_t(x) : s-B_t <= x <= s-A_t }, f_{t-1} = W_{t-1} + g_{t-1} on [lo_{t-1},hi_{t-1}], where g_t = c_t s^2 + d_t s. Here x runs over the domain of f_t, and domains shrink to the points that have a feasible continuation, which form an interval. If a domain is empty, P is infeasible. If it is a single point, f_t has one value and W_{t-1} is constant. The optimum of P is W_0(s_0). All these functions are continuous and piecewise quadratic. If A_t = B_t the step is a shift.

A *knot* is a point where the quadratic changes. An *up-knot* is a knot where the slope strictly increases from left to right. The proof first counts pieces for costs in general position, then passes to arbitrary costs, then treats running time and bit length.

# Counting pieces for costs in general position

**Assumption (G).** No sum c_i + ... + c_j of consecutive c's is zero. For every t, all one-sided slopes of f_t at the knots of f_t and at the ends of its domain (if it is not a single point) are nonzero.

Every cost vector can be changed by an arbitrarily small amount to satisfy (G). First perturb the c's off finitely many hyperplanes. Then fix d_T, d_{T-1}, ... in this order: when d_t is chosen, W_t is already fixed and has finitely many knots, and adding d_t s moves every slope by d_t, so only finitely many values of d_t are forbidden.

Until further notice assume (G). Each quadratic piece of f_t has second derivative 2(c_t + ... + c_j) for some j (by induction backwards from T, see Labels), so it is strictly convex or strictly concave. So there are no flat stretches, and every stationary point lies inside a piece. Call an isolated local maximizer of f_t a *hill*: the top of a concave piece, a knot where the slope changes from + to -, or an end of the domain. Call an interior local minimizer a *valley*: the bottom of a convex piece, or an up-knot where the slope changes from - to +. Hills and valleys alternate, so there are at most (valleys + 1) hills.

**Shape of W_{t-1}** (for A_t < B_t). Let x(s) be the leftmost maximizer in the window [s-B_t, s-A_t]. It is nondecreasing in s. (If s < s' and x(s') < x(s), both points lie in both windows, so they have equal height, and x(s) was not leftmost.) If x(s) is not a hill, it is an end of the window: either the right end s-A_t, where f_t increases, or the left end s-B_t, where f_t decreases. So the domain of W_{t-1} splits into three kinds of parts:
 - *ascending* parts, W_{t-1}(s) = f_t(s-A_t);
 - *descending* parts, W_{t-1}(s) = f_t(s-B_t);
 - *plateaus*, W_{t-1}(s) = f_t(q) for a hill q.
Since x(s) is monotone, each hill gives at most one plateau. In one increasing stretch of f_t, once the right end of the window is the maximizer it stays so until the stretch ends, because it only gets higher. So the stretch is used in one interval, and likewise a decreasing stretch. So each monotone part of a piece of f_t is used at most once.

**Joins.** W_{t-1} is continuous. At a point s where two parts meet, let x1 <= x2 be the limits of x(.) from the left and from the right.
 - If x1 = x2, this point is a hill at the end of its own plateau. The slope goes from positive to 0 or from 0 to negative (or is continuous, if the hill is the top of a concave piece). This is not an up-knot.
 - If x1 < x2, then f_t(x1) = f_t(x2) = W_{t-1}(s), and f_t is no higher in between, because both points lie in the closed window at s. The part on the left is descending or a plateau, since an ascending part has x1 = s-A_t, the right end of the window. In the same way the part on the right is ascending or a plateau. So the slope goes from <= 0 to >= 0. If both parts are plateaus they have the same height and there is no knot at all. Otherwise one of the two slopes is not zero, since by (G) stationary points are tops or bottoms of pieces and neither x1 at the end of a descending part nor x2 at the start of an ascending part can be one. So there is an up-knot, which we call a *cut*. In either case f_t has a valley strictly between x1 and x2, and we say that the jump skips it. The skipped open intervals of different jumps are disjoint, because x(.) is monotone.
All other knots of W_{t-1} are knots of f_t inside an ascending or descending part, with the same change of slope.

**Counting up-knots.** Let J_t be the number of up-knots of f_t. Adding g and restricting the domain create none. An up-knot of W_{t-1} is either an up-knot of f_t inside a monotone stretch, which is not a valley, or a cut, which skips a valley that no other cut skips. So

J_{t-1} <= (J_t - number of valleys at up-knots) + (number of valleys) = J_t + K_t,

where K_t is the number of valleys at the bottom of a convex piece. For A_t = B_t, J_{t-1} <= J_t. We now show K_t <= T-t+1.

**Labels.** Follow the maximizers from s at time t: s_t = s, s_{j+1} = x_j(s_j), where x_j is the map x(.) for W_j. The label of s is the first tau > t for which s_tau is a hill reached through a plateau, and T+1 if there is none. So there are at most T-t+1 labels. Before tau, every move is s_{j+1} = s_j - A (ascending) or s_j - B (descending), where A and B belong to that step; if A = B the move is one common shift and we give it no type. Leave out the finitely many s for which some s_j with j < tau is a knot, a join or a stationary point. Then f_t'(s) = sum_{j=t}^{tau-1} g_j'(s_j), and f_t'' = 2C_t with C_t = c_t+...+c_{tau-1}. This also proves the statement on second derivatives above.

**Key lemma.** Let s < s' be two such points with the same label tau. Put D_j, D'_j for the slopes f_j' along the two paths, Delta_j = s'_j - s_j, C_j = c_j+...+c_{tau-1}. Then D'_t - D_t >= 2 C_t Delta_t.

Proof. First, Delta_j > 0 for all j < tau. This holds for j = t. Maximizers are monotone, so Delta_{j+1} >= 0. Two moves of the same type shift both points equally and keep Delta. Two moves of different types cannot end at the same point, since f_{j+1} would be both increasing and decreasing there.

At j = tau-1 both points lie on plateaus of W_{tau-1} (or tau-1 = T and f_T = g_T). So D_j = g_j'(s_j), D'_j = g_j'(s'_j), and equality holds. Now go backwards. Suppose lambda := D'_j - D_j >= 2C_j Delta_j. At the previous time, Delta_{j-1} = Delta_j + (shift' - shift), and D'_{j-1}-D_{j-1} = lambda + 2c_{j-1}Delta_{j-1}. It suffices that lambda >= 2C_j Delta_{j-1}. If both moves have the same type or no type, Delta_{j-1} = Delta_j and this is clear. Otherwise:
 - lambda>0: left path ascending (D_j > 0) with right path descending (D'_j < 0) would give lambda<0. So the left path is descending (shift B), the right path ascending (shift A), and Delta_{j-1} = Delta_j-(B-A) < Delta_j. Then lambda >= 2C_j Delta_{j-1} if C_j>=0; it is trivial if C_j<0.
 - lambda<0: then C_j<0, and left descending with right ascending is impossible, so Delta_{j-1} > Delta_j and 2C_jDelta_{j-1} < 2C_jDelta_j <= lambda.
 - lambda=0: impossible here, since the two slopes have opposite signs. QED

**One convex bottom per label.** Let a < a' be bottoms of convex pieces of f_t, and suppose the points just left of a and the points just left of a' have the same label. Both pieces then have the same C_t > 0. Take s just left of a and s' just left of a'. The slopes at both tend to 0 as s -> a and s' -> a', so the lemma gives 0 >= 2C_t(a'-a) > 0, a contradiction. So K_t <= T-t+1.

**Totals.** J_T = 0, so J_t <= sum_{i>t} (T-i+1) = O(T^2). Valleys number at most J_t + K_t = O(T^2), and so do hills. Cutting the pieces of f_t at their stationary points adds at most one part per hill or valley, and each part is used at most once in W_{t-1}, which also has at most one plateau per hill. So the number of pieces grows by O(T^2) per step, and f_t has O(T^3) pieces.

# Arbitrary costs

Drop (G). Let costs (c^n, d^n) satisfying (G) converge to (c, d), with the same lo, hi, A, B, and so the same domains. The domains are bounded, so g^n -> g uniformly, and taking window maxima does not increase the largest difference between two functions. So f_t^n -> f_t uniformly. Each f_t^n has at most m = O(T^3) pieces. Pass to a subsequence along which all knots converge. On each open interval between consecutive limits, f_t^n is eventually a single quadratic on any closed subinterval. Its values at three points converge, so its coefficients converge, and f_t is a quadratic there. So f_t also has at most m pieces.

# Running time

Let f_t be given by its minimal list of N pieces in order. Call these points *critical*: knots that are not up-knots, stationary points of nonconstant pieces, and ends of the domain. Let x be the leftmost maximizer of f_t in a window, and suppose x is neither an end of the window nor an end of the domain. Then f_t is strictly lower just to the left of x and no higher just to the right. So x is not inside a constant piece. It is a stationary point of a nonconstant piece, or a knot with left slope >= 0 >= right slope, which is not an up-knot. In all cases x is critical. So

(*) W_{t-1}(s) = max of f_t(s-A_t), f_t(s-B_t) (each only if its argument lies in the domain) and M(s), the largest height of a critical point in the window.

Here every term is a value of f_t in the window, so the right side is never too large.

Sort the points at which s-A_t or s-B_t passes a knot or a critical point. This is a merge of two sorted lists and takes O(N) comparisons. Between two such events, M is constant and the other two terms are single quadratics, so W_{t-1} is the upper envelope of at most three quadratics, with O(1) pieces. Since critical points enter and leave the window in order, M is kept up to date in O(N) total time by the usual decreasing queue: a new point removes all points that are not higher. Joining neighbours with the same quadratic restores the minimal list. So a step takes O(N) = O(T^3) operations, and the total is O(T^4).

# Rational data

**Knots that are not up-knots are rational.** This holds for f_T, and the ends of all domains are rational. Suppose it holds for f_t. Then all critical points of f_t are rational. Let s be a knot of W_{t-1} that is not an up-knot, and suppose s is not a critical point of f_t shifted by A_t or B_t. Near s, M is constant, and each other term in (*) is either one quadratic or has an up-knot at s. So each term has left slope <= right slope. Among the terms attaining the maximum at s, the left slope of W_{t-1} is the smallest left slope, and its right slope is the largest right slope. The slope of W_{t-1} does not increase at s, so all these terms have one common slope at s, and none has an up-knot there. Two quadratics with equal value and slope at s differ by a multiple of (x-s)^2, so the larger one is the same on both sides, and s is not a knot. This is a contradiction. So s is a critical point shifted by A_t or B_t, and it is rational. Adding g and restricting the domain keep this true.

**Bit length.** By this argument every critical point is a box end or a stationary point of some piece, plus a sum of at most T of the numbers A_j, B_j. By (*), every piece of f_t has, for some tau with t < tau <= T+1, the form

sum_{j=t}^{tau-1} g_j(s - sigma_j) + f_tau(q),

where each sigma_j is a sum of at most T of the numbers A_j, B_j, and q is a critical point of f_tau (no constant if tau = T+1). Its stationary point is the ratio of two sums of at most T products of input numbers, so it has polynomial bit length, whatever q is. So all critical points have polynomial bit length, with no build-up from step to step. Applying the same formula to f_tau(q), on a piece of W_tau next to q, and repeating, writes f_tau(q) as a sum of at most T terms g_j(q_i - sigma), where the q_i are critical points. So all coefficients of all pieces have polynomial bit length.

**Up-knots.** An up-knot may be irrational. It is a root of the difference of the two neighbouring quadratics, whose coefficients are rational of polynomial length, and a shift of it is a root of the shifted difference. So no nested square roots arise. Comparing two such roots, or a root and a rational number, takes O(1) arithmetic operations (sign tests and squaring) and polynomial time. Heights are only ever needed at critical points, which are rational.

**Optimal schedule.** Start at s_0 and go forward. Given s_{t-1}, take for s_t a window end or a critical point that attains (*). Each s_t is then s_0 or a critical point, minus a sum of A's and B's, so it is rational of polynomial length. QED

The count is crude; `verify.py` prints the largest numbers of pieces seen in random instances.
