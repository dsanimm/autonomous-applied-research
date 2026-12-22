# Proofs

Notation. P is a polyline with vertices p_0..p_{n-1}, seen as a map on [0,n-1]. A simplification is a subsequence
Q = (q_0..q_k), q_j = P(v_j), 0 = v_0 < v_1 < … < v_k = n-1, k ≥ 1; it has k edges and k+1 vertices. *Global*: Fréchet distance
d_F(P,Q) ≤ ε. *Local at error r*: d_F(P[v_j..v_{j+1}], q_j q_{j+1}) ≤ r for every j. Two standard facts:

(F1) d_F(segment ab, segment a'b') ≤ max(|a−a'|,|b−b'|), since the norm of an affine function is convex.
(F2) If d_F(P[i..j], P_iP_j) ≤ r then each P_m, i<m<j, is within r of the segment P_iP_j.

## Theorem A (linear gap for constant c)

The norm is Euclidean. Scale so that ε = 1. Let 0 < t ≤ 1/8, h = 1−t, M ≥ 10/t (so M ≥ 80), m ≥ 0 an integer (the gap is strict for m ≥ 1), and let P be

q0=(0,−M), v1=(0,0), w=(t,−(2−t)), z_i=(2t+iM, (−1)^i h) for i=0..m, p=(2t+(m+1)M, 0).

So n = m+5. For t = 1/8, M = 80, multiplying by 8 gives the integer coordinates of the claim with ε = 8.

**A1. The global optimum has 3 vertices.** (q0,v1,p) is a global simplification. Match as follows.
- q0→v1 of P with q0→(0,−1) of Q, along the identity up to (0,−1); then Q waits at (0,−1) while P goes on to v1
  (distance ≤ 1).
- v1→w with Q still at (0,−1): |v1−(0,−1)| = 1 and |w−(0,−1)|² = t²+(1−t)² ≤ 1; distance to a point is convex.
- w→z0 with (0,−1)→(0,0), affinely: |z0|² = 4t²+(1−t)² = 1−2t+5t² ≤ 1 because t ≤ 2/5. Use F1.
- z0→z1 (or z0→p if m=0) with (0,0)→ the point of the x-axis below/above z1 (or p): distances |z0| ≤ 1 and h ≤ 1. Use F1.
- every later edge with its vertical projection on the x-axis: distance ≤ h.

Two vertices do not suffice: v1 is farther than 1 from segment q0p. Indeed for X ≥ M and |y| ≤ h the distance from the
origin to the line through (0,−M) and (X,y) is MX/√(X²+(M+y)²). This increases in X, so it is at least
M²/√(M²+(M+1)²) ≥ M/1.5 > 2.   (1)

**A2. Shortcuts that fail at local error δ = 2−8t (hence also at any smaller error).** Note 1 ≤ δ < 2. By F2 one skipped
vertex farther than δ is enough.
- q0→w skips v1. The segment lies in y ≤ −(2−t), so v1 is at distance ≥ 2−t > δ.
- q0→z_i (i ≥ 1) and q0→p skip v1, at distance > 2 by (1).
- v1→z0 skips w. The segment lies in y ≥ 0, so w is at distance ≥ 2−t > δ.
- v1→B with B = z_i (i ≥ 1) or p skips w. B=(X,y) with X ≥ M, |y| ≤ h. The line has slope of size ≤ 1/M and height ≥ −t/M
  at x = t, so w is at distance ≥ (2−t−t/M)/√(1+1/M²) ≥ (2−2t)(1−t²/200) > 2−8t.
- w→B with B = z_i (i ≥ 1) or p skips z0. B=(X,y), X ≥ M+2t. The slope is between 0 and 3/M, so the line at x = 2t has
  height ≤ −(2−t)+3t/M. The vertical gap to z0 is ≥ h+2−t−3t/M = 3−2t−3t/M, and the distance is
  ≥ (3−2t−3t/M)/√(1+9/M²) > 2.
- z_a→B, where B is z_{a+k}, or p with k = m+1−a, and k ≥ 2, skips z_{a+1}. Measure heights in the direction of z_a.
  z_a has height h, B has height ≥ −h, so the line at z_{a+1} has height ≥ h(1−1/k)−h/k, while z_{a+1} has height −h.
  The vertical gap is ≥ 2h(1−1/k). If k = 2, B is z_{a+2} (height h, gap 2h) or p (height 0, gap 3h/2). The slope has
  size ≤ 2h/(kM) ≤ 1/M. So the distance is
     ≥ 2h(1−1/k)(1−t²/200) for all k ≥ 2, and ≥ (4/3)h(1−t²/200) for all k ≥ 2.   (2)

**A3. Local error 1.** By (2) and h ≥ 7/8 the distance is ≥ 1.16 > 1 for every k ≥ 2. So the only shortcut skipping
vertices that is not excluded is q0→z0. It is valid: v1 and w can both be matched to the point of the segment q0z0 at
height −1+t/2, whose x-coordinate lies in [0,2t]. Its squared distance to v1 is ≤ 4t²+(1−t/2)² = 1−t+17t²/4 ≤ 1 since
t ≤ 4/17, and to w it is ≤ t²+(1−t/2)² ≤ 1. The remaining pieces follow from F1. Hence the unique optimal local
simplification is (q0,z0,z1,…,zm,p), with m+3 = n−2 vertices, against 3 for the global optimum.

**A4. Local error δ for any fixed δ in [1,2).** Take t = (2−δ)/8 and K = ⌈4/(2−δ)⌉ = ⌈1/(2t)⌉, so 1/K ≤ 2t. For k ≥ K, (2)
gives distance ≥ 2(1−t)(1−2t)(1−t²/200) ≥ 2(1−3t) = 2−6t > 2−8t = δ. [(1−t)(1−2t) = 1−3t+2t², and the last factor removes
at most t²/200.] By A2, w is left only towards z0, v1 only towards w, and q0 only towards v1 or z0. So every local
simplification at error δ contains z0, and from z0 each edge advances the index by at most K−1. It has at least
(m+1)/(K−1) = (n−4)/(K−1) edges, against 2 global edges at error 1.

**A5. Packedness, density, edge lengths.** After v1, P is x-monotone. Each of the edges q0v1, v1w, wz0 meets a disk of radius r
in length ≤ 2r. The part from z0 on is x-monotone with slopes of size ≤ 2/M ≤ 1/40, so its length in the disk is
≤ 2r√(1+1/1600) < 2.001r. Total < 8.01r: P is c-packed with c < 8.1, for all m and t.
Low density: let a disk of radius r be given and count edges of length ≥ r that meet it. Edges after z0 have consecutive
x-ranges of length M and length ≤ 1.001M, so r ≤ 1.001M for them. The disk's x-range is ≤ 2.002M wide, and five consecutive
edges meeting it would need width ≥ 3M; so at most 4. With the first three edges, at most 7.
Edge lengths: |v1w| = √(t²+(2−t)²) lies in [2−t, 2); |wz0| = √(t²+(3−2t)²) > 2; all others ≥ M. So exactly one edge has length
≤ 2ε, and t → 0 brings it arbitrarily close to 2ε, with A3 still valid. ∎

## Theorem B (all edges longer than 2ε: no gap)

*Let P be a polyline in R^d, any norm, with every edge longer than 2ε. Then every global simplification at error ε is a
local simplification at error ε.* So the optima are equal.

Let f:[0,1]→[0,n−1] and g:[0,1]→[0,k] be continuous, nondecreasing and onto, with |P(f(τ))−Q(g(τ))| ≤ ε for all τ (if the
infimum is only approached, a minimising pair exists by the standard compactness of closed free space). Pick τ_0=0, τ_k=1 and
τ_j with g(τ_j)=j otherwise; put s_j=f(τ_j). The τ_j increase.

**B1. |s_j−v_j| < 1 for all j.** Suppose s_j ≥ v_j+1 for some j; take the smallest. Since s_0=0=v_0, j ≥ 1. Then
s_{j−1} < v_{j−1}+1 ≤ v_j. Since f(τ_{j−1}) < v_j < v_j+1 ≤ f(τ_j), there are τ_{j−1} < τ' < τ'' ≤ τ_j with f(τ')=v_j and
f(τ'')=v_j+1. Let x=Q(g(τ')), y=Q(g(τ'')). Both lie on the edge q_{j−1}q_j, with y between x and q_j. As P(v_j)=q_j,
|x−q_j| ≤ ε, so |y−q_j| ≤ ε. Then |P(v_j+1)−P(v_j)| ≤ |P(v_j+1)−y|+|y−q_j| ≤ 2ε, a contradiction.
The bound s_j > v_j−1 follows by reversing both curves (s_k = n−1 = v_k starts that argument).

**B2. Each shortcut is locally valid.** Fix j. If v_{j+1}=v_j+1 the shortcut is an edge of P. Otherwise v_{j+1} ≥ v_j+2. Define
σ=τ_j if s_j ≥ v_j; if s_j < v_j let σ > τ_j be a time with f(σ)=v_j. Define σ'=τ_{j+1} if s_{j+1} ≤ v_{j+1}; otherwise let
σ' < τ_{j+1} be a time with f(σ')=v_{j+1}. By B1, f(σ)=max(s_j,v_j) < v_j+1 ≤ v_{j+1}−1 < min(s_{j+1},v_{j+1})=f(σ').
So τ_j ≤ σ < σ' ≤ τ_{j+1}, and on [σ,σ'] Q∘g stays on the edge q_jq_{j+1}. Match P[v_j..v_{j+1}] with q_jq_{j+1}:
- Start, s_j ≥ v_j: keep Q at q_j while P runs from v_j to s_j. This is part of one edge of P (B1) with ends q_j and P(s_j),
  and |P(s_j)−q_j| ≤ ε, so all of it is within ε of q_j.
- Start, s_j < v_j: keep P at P(v_j)=q_j while Q runs from q_j to Q(g(σ)). That end is within ε of P(f(σ))=q_j, so all of it is.
- Middle: use (f,g) on [σ,σ'].
- End: the same as the start, reversed.
All distances are ≤ ε. ∎

"Longer than 2ε" cannot be replaced by "longer than βε" for any β < 2: by A5 and A3 the gap is then linear. Nor by "at least 2ε": for ε = 1 on the line, P = (0,2,0,2,10)
has edges 2,2,2,8, and Q = (0,2,10) using vertices 0, 1, 4 is a global but not a local simplification.

## Theorem C (doubling the error removes the gap)

*If a global simplification at error ε has k edges, there is a local simplification at error 2ε with at most 2k−1 edges (k ≥ 1, any dimension, any norm).*

Take f, g, τ_j, s_j as above. Assign each vertex P_i to one j with s_j ≤ i ≤ s_{j+1}, using the smallest such j, but assign
P_{n−1} to j=k−1. Assignment is monotone in i. For each j with assigned vertices let a_j ≤ b_j be the first and last. Then
P[a_j..b_j] is within Fréchet distance ε of a (possibly degenerate) subsegment e' of q_jq_{j+1}. The segment P_{a_j}P_{b_j} is
also within ε of e' by F1, so the shortcut a_j→b_j is valid at error 2ε. The next assigned vertex after b_j is b_j+1, so the
connecting shortcut is an edge of P. There are at most k shortcuts and k−1 connecting edges, and the first and last vertices
of P are used. ∎

By A4 the factor 2 cannot be lowered, even for c-packed polylines with c ≤ 8.1.

Related: Agarwal, Har-Peled, Mustafa and Wang (2005) prove that error 4ε suffices with no extra vertices, even against global
simplifications whose vertices are free (Lemma 4.1), and that a sub-shortcut has at most twice the error of the shortcut
containing it (Lemma 3.3). The second is the same triangle-inequality step as above.
