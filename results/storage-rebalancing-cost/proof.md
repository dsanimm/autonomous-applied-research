# Setting

k >= 2 copies (or erasure-code shards) of every item sit on k different nodes of a finite set U, |U| = n >= k+2. Node i has weight w_i > 0.
A *placement* D on U is a probability distribution over k-subsets S of U: D(S) is the fraction of items whose copies sit exactly on S. Any
algorithm (hash, table, balancer) induces one. The load of i is P(i in S), in units of "copies per item"; loads add up to k.

*Fair* loads: pi_i = min(1, L w_i) with L chosen so that the sum is k. If no w_i exceeds 1/k of the total this is just k w_i / sum(w).
For x in U let pi^x be the fair loads on U-x. At the L of U the loads of U-x add up to at most k, so L does not decrease on removal: pi^x_i >= pi_i for i != x.

When x is removed, each item goes from S to some S' in U-x, |S'| = k, and costs |S'\S| copy placements. If x in S at least one is needed (the lost
copy). So the cost is P(x in S) + e_x, e_x >= 0, where e_x is the *extra movement*. If D is fair, P(x in S) = pi_x, which is also the sum of
the load increases of the other nodes: the usual volume lower bound. "Extra" is movement above that bound.

D is fixed before x is known. That is the only link between different x. (No assumption of hashing or history independence is made.)

# Theorem 1 (bound for any weights)

Let D be fair on U, T a subset of U with t = |T| <= k, M = sum_{i in T} (1 - pi_i). If for every x not in T the placement after removing x is fair, then

  sum_{x notin T} e_x  >=  sum_{x notin T} [pi^x(T) - pi(T)]  -  (k-t) min(1,M)  -  M.      (1)

Proof. Fix x not in T and an item S -> S'. Its contribution to the rise of T's load is |S' cap T| - |S cap T| <= |(S'\S) cap T| <= |S'\S|.
If x notin S, |S'\S| is that item's extra movement. If x in S, |S'\S| = 1 + extra; and if in addition T is contained in S the rise is <= 0 <= extra.
So rise <= extra + 1[x in S and T not contained in S]. Averaging over items: pi^x(T) - pi(T) <= e_x + P(x in S, T not in S). Sum over x notin T:
sum_x P(x in S, T not in S) = E[ |S\T| ; T not in S ], and |S\T| = k - t + |T\S|. Hence it equals (k-t) P(T not in S) + E|T\S| <= (k-t) min(1,M) + M,
because E|T\S| = M and P(|T\S| >= 1) <= min(1,M). QED

# Theorem 2 (the volume bound is off by a factor up to 2 - 1/k)

Let m >= 3. Take k-1 heavy nodes of weight m-1 and m light nodes of weight 1. Whatever fair D is used, the average over the m light nodes x of
(copies placed when x is removed, fairness restored) / (copies lost with x) is at least

  1 + (k-1)(m-2)/(k m),

and one placement attains this for every light x. The supremum over m is 2 - 1/k.

Proof. Let W = (k-1)(m-1) + m = k(m-1) + 1. Heavy load k(m-1)/W = 1 - 1/W < 1, light load k/W < 1 (W >= 2k+1). No cap applies.
After removing a light x the total weight is k(m-1), so heavy load is exactly 1 and light load 1/(m-1) <= 1/2. No node ever exceeds 1/k of the weight.
Use (1) with T = heavy nodes, t = k-1: M = (k-1)/W < 1, each of the m terms pi^x(T) - pi(T) is (k-1)/W, so
sum e_x >= m(k-1)/W - 2(k-1)/W = (k-1)(m-2)/W. Copies lost with each x: k/W. Divide by m k/W.

Attained: with probability 1-M let S = all heavies + a uniform light; for each heavy h, with probability 1/W, S = the other k-2 heavies + a uniform pair
of lights. Heavy load is 1 - 1/W; the lights share 1 - M + 2M = 1 + M = m k/W equally [1 + (k-1)/W = (k(m-1)+k)/W]. Fair.
Remove light x. Where all heavies are present and x is lost, refill with a uniform other light. Where h is missing and x is lost (probability 2/(mW) per h) refill with h.
Where h is still missing (probability (1-2/m)/W per h) replace one of the two lights, chosen uniformly, by h: this is the extra movement, (k-1)(m-2)/(mW) in total.
Now every item has all heavies and one light, uniform by symmetry. Fair. QED

Smallest case k=2, m=3: weights (2,1,1,1), extra 1/6. By hand: the big node must rise from load 4/5 to 1 when any small node goes, so all of the
1/5 of items not on it would have to lose a copy at every one of the three removals; but each such item has copies on only two of the three.

# Theorem 2' (approximate fairness)

Same fleet. Suppose every load before and after is within a factor 1-eps to 1+eps of fair. Then the average extra movement over light x is at least
(k-1) [ (m-2)/(mW) - 2 eps ].
Proof. Let p(T) be the actual heavy load before and M = (k-1) - p(T). Then M >= (k-1)(1/W - eps). After removal heavy load is >= (k-1)(1-eps), a rise
of at least M - (k-1)eps. The argument for Theorem 1 gives sum e_x >= m(M - (k-1)eps) - 2M = (m-2)M - m(k-1)eps >= (k-1)[(m-2)/W - (2m-2)eps]. Divide by m. QED
So the constant 2 - 1/k survives in the limit eps -> 0 (first eps, then m), but for any fixed eps > 0 this lower bound says nothing once m is large (referee_report.md shows that the excess then really disappears).

# Theorem 3 (one node of a different size: exact answer)

k >= 2, n >= k+2, one node h of weight r > 0, the others weight 1. Let p, q be the fair load of h in U and after removing another node. The least
possible average extra movement over the n-1 removals x != h is

  e = max(0, (q-p) - (1-p) k/(n-1)),

attained by a single fair placement for all x at once, with no extra movement if h itself is removed. e > 0 exactly when r* < r < (n-1)/(k-1), where

  r* = [ sqrt( (n-2)^2 + 4(n-1)(n-2)/(k-1) ) - (n-2) ] / 2 .

Proof. Lower bound: (1) with T={h}: sum e_x >= (n-1)(q-p) - k(1-p); also e_x >= 0.
Construction: with probability p, S = h + uniform (k-1)-set of the others; otherwise a uniform k-set of the others. Fair by symmetry. Remove x != h.
Lost copies of items that have h (they hold h, x and k-2 others): refill with a uniform unused other node (n-k >= 2 available). Lost copies of items without h have
probability (1-p)k/(n-1) =: c. If q-p <= c, refill a fraction (q-p)/c of them (all of them arbitrary if c = 0) with h and the rest with a uniform unused node (n-1-k >= 1 available): no extra.
If q-p > c, refill all with h; items still without h have probability (1-p) - c >= (q-p) - c as q <= 1; in a uniformly chosen part of size (q-p)-c replace a uniform
copy by h: extra (q-p)-c. In all cases h has load q and the others are exchangeable, hence fair. If h is removed, refill with a uniform unused node (n-k available): the others are exchangeable.
Threshold. (a) r <= (n-2)/(k-1): p = kr/(r+n-1), q = kr/(r+n-2). e > 0 iff (n-1)(q-p) > k(1-p) iff (n-1) r > (r+n-2)(n-1-(k-1)r) iff
(k-1)r^2 + (k-1)(n-2) r - (n-1)(n-2) > 0 iff r > r*. (For r = (n-2)/(k-1) the left side is (n-2)[(n-2)/(k-1) - 1] > 0 since n > k+1; so r* < (n-2)/(k-1).)
(b) (n-2)/(k-1) < r < (n-1)/(k-1): q = 1 > p and e = (1-p)(1 - k/(n-1)) > 0. (c) r >= (n-1)/(k-1): p = q = 1, e = 0. QED
(At r = 1 the quadratic is (n-1)(k+1-n) < 0, so r* > 1.)
Examples: n=5,k=3: r* = (sqrt(33)-3)/2 = 1.372, upper end 2. At r=1.5: p = 9/11, q = 1, e = 1/22 against 6/11 lost: 1/12. n=16,k=14: r* = 1.072, upper end 1.154.

# Proposition 4 (adding is always free)

Let D have loads k w_i/W (all <= 1) and add node y with weight w, k w/(W+w) <= 1. Then only copies that end on y need to move, whatever D is.
Proof. For each item independently of S, with probability k w/(W+w) replace a uniform one of its k copies by y. Load of i becomes
(k w_i/W)(1 - w/(W+w)) = k w_i/(W+w); load of y is k w/(W+w). QED

# Proposition 5 (slack that removes the problem, weights (2,1,1,1), k=2)

If only lost copies are re-created, some node must exceed its fair load, before or after some removal, by a factor of at least 20/19 (5.3%); 20/19 is enough.
Proof. Let p be the big node's load before; p <= (4/5)f if all loads are within factor f. After removing x its load is at most p + P(x in S, big notin S); the average of the
last term over x is 2(1-p)/3. So for some x the big node ends with <= 2/3 + p/3 and the two small ones carry >= 4/3 - p/3 against a fair total of 1:
f >= 4/3 - p/3 >= 4/3 - 4f/15, f >= 20/19. The symmetric placement with p = 16/19, refilling every item without the big node by it, attains it: small nodes 20/19 of fair
after removal (total 4/3 - 16/57 = 20/19), below fair before. QED
