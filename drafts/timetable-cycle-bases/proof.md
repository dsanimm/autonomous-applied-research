# Minimum-width integral cycle basis is NP-hard (weakly), already on necklaces

## Definitions (as in arXiv 2204.13501, Sec. 2.3 and Def. 4.26-4.27)
A PESP instance is (G, T, l, u) with a digraph G, period T in N, integer bounds l <= u on arcs.
Activity weights play no role in the width; set them all to 1.
An oriented cycle is gamma in {-1,0,1}^A with (incidence) gamma = 0 whose support is a circuit.
Two conventions of 2204.13501 differ from what is used here. Its Sec. 2.1 assumes a simple, 2-connected
graph without antiparallel arcs, while the network below has parallel arcs. And the formula in its
Sec. 2.3, read literally, admits every gamma in {-1,0,1}^A with (incidence) gamma = 0, connected or not.
The section "The conventions of 2204.13501" after the theorem shows that the result holds under both.
For gamma put a(gamma) = gamma_+^T l - gamma_-^T u and b(gamma) = gamma_+^T u - gamma_-^T l and
w(gamma) = floor(b/T) - ceil(a/T) + 1 = number of multiples of T in [a, b].
An integral cycle basis B is a mu-tuple of oriented cycles generating the cycle lattice over Z;
W_B = prod_{gamma in B} w(gamma). The variant of arXiv 2507.17566 uses W'_B = prod (w(gamma) - 1).

*Shift invariance.* Replacing (l_e, u_e) by (l_e + kT, u_e + kT) changes a and b of every cycle
through e by the same multiple of T (sign gamma_e * kT), so every w(gamma) is unchanged. Hence
below we may give lower bounds as arbitrary integers; reducing them into [0, T) changes nothing.

## Reduction from Subset Sum
Input: integers q_1..q_k >= 1, target B with 0 <= B <= Q := sum q_i (NP-complete, Karp 1972;
B > Q is a trivial no-instance). Append zero items q = 0 until the list has at least one zero,
even length n, and n >= 4 (this changes neither Q nor the answer). Set
  M = ceil((nQ + 1)/2),  T = 2nM,  d = nM + 2M - 1 = T/2 + T/n - 1,  t_i = nM + n q_i = T/2 + n q_i.
As n is even, nQ + 1 is odd, so M = (nQ + 2)/2 and T = n(nQ + 2). Then 2M - 1 = nQ + 1 >= nQ, M > Q (as n >= 4, Q >= 1), n < T, and T/2 <= d < T - 1 for n >= 4.
The numbers have O(log n + log Q) bits, so the construction is polynomial.

Network G: vertices v_0..v_{n-1}; for each i two parallel arcs e_i^0, e_i^1 from v_i to
v_{i+1 mod n} ("link i"). Bounds, all of span u - l = d:
  e_i^0: [c_i, c_i + d],   e_i^1: [c_i - t_i, c_i - t_i + d],   with c_0 = 1 + nB, c_i = 0 (i >= 1).
G is a cycle C_n with every edge doubled: outerplanar, series-parallel, mu = n + 1.

## Lemma 1 (circuits)
The circuits of G are, up to sign, the n digons D_i = chi(e_i^0) - chi(e_i^1) and the 2^n long
cycles L_sigma = sum_i chi(e_i^{sigma_i}), sigma in {0,1}^n.
*Proof.* If a circuit contains both arcs of some link, these two arcs already form a circuit,
so it is that digon. Otherwise it uses at most one arc per link, so its image in C_n is a
circuit of C_n, i.e. all of C_n; it uses exactly one arc per link, all in the same direction.

## Lemma 2 (digon widths)
a(D_i) = c_i - (c_i - t_i + d) = t_i - d = n q_i - 2M + 1, and b(D_i) = t_i + d = T + 2M - 1 + n q_i.
Since n q_i <= nQ <= 2M - 1 we get -T < a(D_i) <= 0; since 2M - 1 + n q_i <= 4M - 2 < 2nM = T
we get T <= b(D_i) < 2T. The multiples of T in [a, b] are exactly 0 and T: w(D_i) = 2.

## Lemma 3 (long-cycle widths)
Let s_sigma = sum_{sigma_i=1} q_i and |sigma| = #{i : sigma_i = 1}. Then
a(L_sigma) = A_sigma := sum_i l(e_i^{sigma_i}) = 1 + nB - |sigma| nM - n s_sigma, and
b(L_sigma) = A_sigma + nd = A_sigma + (n/2 + 1)T - n.
Write A_sigma = mT + r, 0 <= r < T. Multiples of T in [mT + r, (m + n/2 + 1)T + r - n]:
 - r = 0: mT, ..., (m + n/2)T (the next one exceeds the right end as n > 0): n/2 + 1 of them;
 - 1 <= r <= n - 1: (m+1)T, ..., (m + n/2)T: n/2 of them;
 - n <= r < T: (m+1)T, ..., (m + n/2 + 1)T: n/2 + 1 of them.
So w(L_sigma) = n/2 if 1 <= r <= n-1, and n/2 + 1 otherwise. Because A_sigma = 1 (mod n) and n | T,
r = 1 (mod n); with 1 <= r <= n-1 this means r = 1. Hence w(L_sigma) = n/2 iff A_sigma = 1 (mod T)
iff n(B - s_sigma - |sigma| M) = 0 (mod 2nM) iff B - s_sigma - |sigma| M = 0 (mod 2M).
As |B - s_sigma| <= Q < M: for |sigma| even this holds iff s_sigma = B; for |sigma| odd it would
need B - s_sigma = M (mod 2M), impossible. So
  w(L_sigma) = n/2  iff  s_sigma = B and |sigma| even;  otherwise w(L_sigma) = n/2 + 1.
Because a zero item exists, a subset of sum B exists iff one of even cardinality exists. So
min_sigma w(L_sigma) = n/2 if the Subset Sum instance is a yes-instance and n/2 + 1 otherwise.

## Lemma 4 (feasible instance; all cycle widths >= 2)
For link i and any integer x in W_i = [c_i + T/2 - n q_i, c_i + T/2 + 2M - 1]: x lies in
[c_i, c_i + d] (as T/2 - n q_i >= 0 and T/2 + 2M - 1 = d), and x - T lies in
[c_i - t_i, c_i - t_i + d] = [c_i - nM - n q_i, c_i + 2M - 1 - n q_i] (lower end: x - T >=
c_i - nM - n q_i; upper end: x - T <= c_i - nM + 2M - 1 <= c_i + 2M - 1 - n q_i since q_i < M).
So both arcs of link i admit periodic tension x mod T. The sumset W_0 + ... + W_{n-1} is an
integer interval of length sum_i (2M - 1 + n q_i) = T - n + nQ >= T - 1 (Q >= 1), hence contains
a multiple of T. Pick x_i in W_i with sum x_i = 0 (mod T), and put pi(v_0) = 0 and
pi(v_j) = (x_0 + ... + x_{j-1}) mod T for 1 <= j < n. Then pi(v_{i+1}) - pi(v_i) = x_i (mod T) for
i <= n-2, and on the closing link pi(v_0) - pi(v_{n-1}) = -(x_0 + ... + x_{n-2}) = x_{n-1} (mod T),
since sum x_i = 0 (mod T). So pi is an integral periodic timetable, with tensions x_i on e_i^0 and
x_i - T on e_i^1 (moved by the same multiple of T if the bounds were shifted). Consequently every cycle
vector has w >= 1; by Lemmas 1-3 every circuit in fact has w >= 2 (n/2 >= 2).

## Lemma 5 (structure of integral bases)
phi(gamma) := gamma(e_0^0) + gamma(e_0^1) is a Z-linear map on the cycle lattice with
phi(D_i) = 0 and phi(L_sigma) = 1, so a generating set must contain a cycle with phi != 0,
i.e. by Lemma 1 some +-L_sigma. Conversely, for any sigma, {D_0, ..., D_{n-1}, L_sigma} is an
integral basis: the tree {e_i^{sigma_i} : i <= n-2} gives the fundamental basis
{D_0..D_{n-2}, L_sigma, L_sigma'} (sigma' = sigma with the last bit flipped), and
L_sigma' = L_sigma +- D_{n-1} is a unimodular change.

## Theorem
min_B W_B = 2^n * n/2 on yes-instances and 2^n * (n/2 + 1) on no-instances; min_B W'_B =
n/2 - 1 resp. n/2. *Proof.* Any integral basis has n+1 circuits, each with w >= 2 (Lemma 4),
one of them a long cycle (Lemma 5), so W_B >= 2^n min_sigma w(L_sigma) and
W'_B >= min_sigma w(L_sigma) - 1. The basis {D_0..D_{n-1}, L_sigma*} with sigma* minimizing
w(L_sigma) attains both bounds (Lemmas 2, 5). Apply Lemma 3. QED
The no/yes ratio is (n/2 + 1)/(n/2) for W_B and (n/2)/(n/2 - 1) for W'_B; both tend to 1.

## The conventions of 2204.13501
**Every {-1,0,1} vector allowed as a cycle.** Let gamma be a nonzero {-1,0,1} vector with
(incidence) gamma = 0. Conservation at the vertices makes h = gamma(e_i^0) + gamma(e_i^1) the same number
for every link i, and |h| <= 2.
 - h = +-1: each link has one coefficient h and one 0, so gamma = +-L_sigma for some sigma.
 - h = 0: each link has coefficients (0,0), (1,-1) or (-1,1), so gamma is a sum of r >= 1 signed digons
   with no common arc. Then a(gamma) and b(gamma) are the sums of the digons' values. By Lemma 2 the
   interval of D_i contains 0 and T and that of -D_i contains -T and 0. With j digons +D_i and r - j
   digons -D_i, [a(gamma), b(gamma)] contains -(r-j)T, ..., jT, so w(gamma) >= r + 1 >= 2.
 - h = +-2: all coefficients equal h/2, so gamma = +-(L_sigma + L_sigma') with sigma' the complement of
   sigma, and these two cycles have no common arc. Each interval contains at least n/2 >= 2 consecutive
   multiples of T, so their sum contains at least 3, and w(gamma) >= 3.

The map gamma -> h is linear on the cycle lattice and takes the value 1, so a generating set contains a
vector with h odd, which is some +-L_sigma. All others have w >= 2. So both lower bounds in the
theorem hold unchanged, and the basis attaining them consists of circuits.

**Simple graph, 2-connected, no antiparallel arcs.** Put a new vertex y_i on each arc e_i^1: replace it by
v_i -> y_i with the bounds of e_i^1 and y_i -> v_{i+1} with bounds [0, 0]. (Lindner and Reisch 2022,
Remark 4.8, remove parallel arcs by subdivision in the same way.) Call the new graph G'.
 - G' has 2n vertices and 3n arcs, so again mu = n + 1. No two arcs join the same pair of vertices, as n >= 4.
 - v_0 y_0 v_1 y_1 ... v_{n-1} y_{n-1} is a closed walk through every vertex once, so G' is 2-connected.
   The remaining arcs e_i^0 are chords of this ring, each cutting off only y_i, so they do not cross and
   G' is outerplanar.
 - Conservation at y_i gives both halves of e_i^1 the same coefficient. Repeating the coefficient of e_i^1
   on both halves therefore maps the cycle lattice of G one-to-one onto that of G', circuits onto circuits
   and {-1,0,1} vectors onto {-1,0,1} vectors. Integral bases correspond as well.
 - The second half adds 0 to a and to b, so every width is unchanged.
 - A timetable of G extends to G' by pi(y_i) = pi(v_{i+1}), so G' is feasible.

So the theorem holds word for word for G', whose bounds satisfy 0 <= l < T and 0 <= u - l < T. Only the
statement on spans changes: the n new arcs have span 0, and the other 2n have span between T/2 and T - 2.

## Complexity
Hence deciding "is there an integral cycle basis of width <= K" is NP-hard under either width
definition, even for feasible, outerplanar (series-parallel) instances in which every cycle has
w >= 2 (w - 1 >= 1 in the variant). With doubled arcs every arc has span between T/2 and T - 2; in the
simple graph G' the n added arcs have span 0. The decision problem lies in NP
(integrality of a given basis is a determinant test on a mu x mu submatrix; W_B has polynomially
many bits), so it is NP-complete. This is NP-hardness for numbers written in
binary, because Subset Sum is hard only in that sense: T = n(nQ + 2) can grow exponentially in the bit
length of the Subset Sum instance. The argument does not settle strong NP-hardness, or the case of fixed
T, for general networks. On the instances built here the minimum can be found in O(nT) operations:
b(L_sigma) - a(L_sigma) is the same for all sigma, so w(L_sigma) depends only on A_sigma mod T; go round the
ring and keep the set of reachable values of the partial sums of lower bounds mod T, using either arc at
each link. The best final value gives min_sigma w(L_sigma), and the theorem then gives both products.
