# Statement

P: maximize sum_{t=1}^T (c_t s_t^2 + d_t s_t) subject to lo_t <= s_t <= hi_t and A_t <= s_{t-1} - s_t <= B_t, s_0 given; c_t, d_t of any sign.

**Theorem.** P can be solved with a number of arithmetic operations and comparisons polynomial in T (O(T^4)), for arbitrary data, and in polynomial time for rational data.

By (2) of proof.md this covers the no-spill reservoir problem with average head, prices of any sign, any minimum releases, and limits varying by period.

# Recursion

f_T = g_T, W_{t-1}(s) = max{ f_t(x) : s-B_t <= x <= s-A_t }, f_{t-1} = W_{t-1} + g_{t-1} on [lo_{t-1},hi_{t-1}] (g_t = c_t s^2 + d_t s; domains shrink to points with a feasible continuation, always an interval). These are continuous piecewise quadratics. If A_t=B_t the step is a shift and adds no piece, so let A_t<B_t.

Call a maximal interval of local maximizers of f_t (domain ends included) a *hill*. For a window without a hill the maximum is at the right end (f_t ascending there) or the left end (descending). So W_{t-1} consists of: ascending branches of f_t shifted by A_t, descending branches shifted by B_t, and constants (plateaus) at heights of hills. The leftmost maximizer x(s) is nondecreasing in s. Consequently each monotone part of a piece of f_t appears at most once and each hill gives at most one plateau.

Consecutive parts of W meet (i) at an old breakpoint inside a branch, (ii) at an end of a plateau next to its own branch, where the slope does not increase (>=0, 0, <=0), or (iii) at a *cut*, where the maximizer jumps over one or more valleys; there the slope goes from <=0 to >=0. Adding g does not alter slope jumps.

**Labels.** Follow the maximizers from s at time t: s_t=s, s_{j+1}=x_j(s_j). The label of s is the first tau for which the maximizer s_tau is a hill used through a plateau; label T+1 if none (treat the end as tau with no further terms). Up to tau, moves are s_{j+1}=s_j-A (ascending) or s_j-B (descending). On a piece with label tau, f_t'(s) = sum_{j=t}^{tau-1} g_j'(s_j), and f_t'' = 2C_t with C_t = c_t+...+c_{tau-1}.

**Key lemma.** Let s<s' be interior points of pieces of f_t with the same label tau. Put D_j, D'_j for the slopes f_j' along the two paths, Delta_j = s'_j - s_j, C_j = c_j+...+c_{tau-1}. Then D'_t - D_t >= 2 C_t Delta_t.

Proof. Paths keep their order, and Delta_j>0 for j<tau: two different interior points that both use window ends have different maximizers (same kind of end: equal shifts; different kinds: one maximizer lies on a descending, the other on an ascending branch). At j=tau-1 both points lie on plateaus, D_j = g_j'(s_j), and equality holds. Suppose lambda := D'_j - D_j >= 2C_j Delta_j. At the previous time, Delta_{j-1} = Delta_j + (shift' - shift), and D'_{j-1}-D_{j-1} = lambda + 2c_{j-1}Delta_{j-1}. It suffices that lambda >= 2C_j Delta_{j-1}.
 - lambda>0: the combination (left path ascending, right path descending) would give lambda<=0. So Delta_{j-1} differs from Delta_j only by left descending (shift B), right ascending (shift A), which gives Delta_{j-1} = Delta_j-(B-A). Hence Delta_{j-1}<=Delta_j, and lambda >= 2C_j Delta_{j-1} if C_j>=0; it is trivial if C_j<0.
 - lambda<0: then C_j<0, left descending with right ascending is impossible, so Delta_{j-1}>=Delta_j and 2C_jDelta_{j-1}<=2C_jDelta_j<=lambda.
 - lambda=0: C_j<=0, trivial. QED

**Counting valleys.** A valley is a maximal interval of local minimizers in the interior of the domain. The slope is negative just left and positive just right of it. A valley that contains no cut point: slopes do not increase at other breakpoints, so the slope must climb to 0 inside (or at the right end of) a strictly convex piece that is negative to the left. By the lemma, the slope is strictly increasing over the union of all label-tau pieces with C>0, so for each tau at most one such piece exists: two of them at places a<a' would give negative slopes left of a', yet larger than slopes approaching 0 at a. So f_t has at most J_t + (T-t+2) valleys, J_t being its number of cut points. New cut points arise only from valleys; every cut point of W_{t-1} is either an old one inside a branch or replaces at least one valley. A valley with an old cut point gives at most one, replacing it. Hence J_{t-1} <= J_t + (T-t+2), so J_t = O(T^2). Hills number at most valleys+1 = O(T^2). Pieces of f_{t-1} exceed those of f_t by at most O(hills+valleys) (one plateau per hill, one split at each stationary point), and clipping adds none. So f_t has O(T^3) pieces, each step is linear in the number of pieces, and the total is O(T^4).

**Rational data.** Plateau heights and hills are stationary points or ends of plateaus or domain ends; they never sit at a cut (slope rises there). Hence each piece is a quadratic whose coefficients come from sums of shifts and one plateau height, all rational of polynomial size (a plateau height is the value of a path with at most one stationary point per label segment, a sum of at most T such rational terms). A cut is a root of the difference of two such quadratics, and is not used to build later coefficients. Comparing such a root with a rational number, or two such roots, takes polynomial time. QED

The count is crude; `verify.py` prints the largest numbers of pieces seen in random instances.
