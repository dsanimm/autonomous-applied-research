# Conjecture 4.6 of Clampitt and Noll (arXiv:1707.02370): proof

## Definitions and statement

Words are over {a,b,c}; F3 is the free group on a,b,c. For a substitution σ, Definition 3.1 of the paper forms three two-letter substitutions:

- f: a ↦ σ(a), c ↦ σ(bc), with the letter b replaced by c in the images;
- g: b ↦ σ(ab), c ↦ σ(c), with a replaced by b;
- g̃: a ↦ σ(ab), b ↦ σ(c), with c replaced by a.

σ is *authentic* if all three are special Sturmian morphisms, i.e. products of G: x↦x, y↦xy; G~: x↦x, y↦yx; D: x↦yx, y↦y; D~: x↦xy, y↦y, where (x,y) is (a,c), (b,c), (a,b) respectively.

For k ≥ 0, n ≥ 1 let N = 2(n+1)(k+2) − 1 and

v = v_{k,n} = (a^k b a · a^k c a)^n · a^k b a · a^k c  (length N).

R_m(v) is v with its first m letters moved to the end, divided as (first k+2 letters | next k+2 | rest). The table in Proposition 4.5 is the list R_0(v),…,R_{N−1}(v): rows m = 0,…,N−k−4 are called morphic, m = N−k−3 is bad\*, rows m = N−k−2,…,N−2 are good, m = N−1 is bad\*\*.

**Theorem.** Let σ be authentic. The following are equivalent.
(i) σ extends to an automorphism of F3.
(ii) (σ(a)|σ(b)|σ(c)) = R_m(v_{k,n}) for some k ≥ 0, n ≥ 1, 0 ≤ m ≤ N−k−4, possibly after exchanging b and c.
(iii) σ is a product of letter permutations and the maps A_xy: x↦xy and P_xy: x↦yx (other letters fixed).

"Up to letter permutation" in the conjecture allows nothing beyond b↔c, see Step 7.

**Standard facts used.**
(S) If h is a special Sturmian morphism on letters x,y, then |h(x)|_x |h(y)|_y − |h(x)|_y |h(y)|_x = 1, both images are nonempty and both letters occur in h(xy); and h(xy) is a conjugate of a Christoffel word: if it has length N and Q letters y, there is an integer s such that position j carries y exactly when (Qj+s) mod N < Q. (Lothaire, Algebraic Combinatorics on Words, ch. 2; Berthé, de Luca, Reutenauer 2008.)
(W) Whitehead 1936: let w be a cyclically reduced word of length > 1 in a free group of finite rank, and let its Whitehead graph have vertices x, x⁻¹ for all letters and, for each two-letter factor xy of the cyclic word w, an edge from x to y⁻¹. If w is primitive (member of a basis), the graph is disconnected or has a cut vertex. (See Lyndon–Schupp, Combinatorial Group Theory, I.4; Stallings 1999.)
(H) Three elements that generate F3 form a basis (Hopf property).

## Step 0. Counting

Let w = σ(abc), N = |w|, l = |σ(a)|, M = |σ(ab)|, q_b = |w|_b, q_c = |w|_c. For a two-letter morphism h with second letter y, total length N, Q letters y in h(xy) and r of them in h(x), the determinant in (S) equals (|h(x)|−r)(Q−r) − r(N−|h(x)|−Q+r) = |h(x)| Q − rN. Hence

l(q_b+q_c) − r N = 1 (r = number of non-a letters in σ(a)),
M q_c − r' N = 1 (r' = number of c in σ(ab)),
M q_b − r'' N = 1 (r'' = number of b in σ(ab)).

So q_b ≡ q_c ≡ M⁻¹ mod N, and both lie in [1,N−1]; write q = q_b = q_c. Then 2lq ≡ 1 mod N, so **N is odd**. Also M ≡ M·2lq = 2l·(Mq) ≡ 2l mod N. Since 0 < l < M < N, either M = 2l, or M = 2l−N; the latter gives l > N, impossible. So **|σ(a)| = |σ(b)| = l, and 2l < N**. Then r' = r'' = r, so σ(ab) has 2r non-a letters and σ(a), σ(b) have r each. Moreover:

- rN = 2lq−1 is positive and odd, so **r ≥ 1 is odd**;
- 2l(q−r) = r(N−2l)+1 > 0, so q > r and **q ≥ 2**;
- a occurs, and N is odd, so N ≥ 2q+1.

## Step 1. The letters b and c alternate around the cyclic word w

By (S) for f there is s such that position j is a non-a exactly when (2qj+s) mod N < 2q. Extend j to all integers. Position j is a non-a iff 2qj+s = tN+i with t an integer and 0 ≤ i < 2q. Each interval [tN, tN+2q) contains exactly one number 2qj+s, so non-a positions are indexed by t in increasing order; write j_t, i_t. Since N is odd and 2q even, i_t ≡ s+t mod 2: **the parity of i_t alternates**.

Put ρ(j) = qj mod N, a bijection on residues mod N (gcd(q,N)=1), and let h = (N+1)/2, the inverse of 2. The non-a positions with i_t = 2u (0 ≤ u < q) have ρ = −hs+u, those with i_t = 2u+1 have ρ = −hs+h+u. These are two arcs of q consecutive residues, separated by gaps of h−q = (N+1)/2−q ≥ 1 and N−h−q = (N−1)/2−q ≥ 0 residues. By (S) for g̃ and g, the b positions and the c positions are also arcs of q consecutive residues under ρ; they are disjoint with the same union. If both gaps are positive, the union has exactly two maximal arcs, of size q, and an arc inside the union lies in one of them, so the b arc and the c arc are these two. If the second gap is 0, the union is a single arc of 2q residues, which splits into two arcs of length q in only one way. In either case one letter sits at even i_t and the other at odd i_t. So b and c alternate.

## Step 2. Runs of a

Write N = 2qL+m with 0 < m < 2q. Here L ≥ 1, and gcd(m,2q) = 1 because 2lq ≡ 1 mod N. Call j_t − j_{t−1} − 1 the gap before the t-th non-a letter: it is the number of a's there. From 2q(j_t−j_{t−1}) = N + i_t − i_{t−1} and N = 2qL+m:

- i_t = i_{t−1}−m+2q and the gap is L, when i_t ≥ 2q−m;
- i_t = i_{t−1}−m and the gap is L−1, when i_t < 2q−m.

Over one period i_t takes each value 0,…,2q−1 once. So the short gaps (L−1) correspond to the 2q−m integers 0,…,2q−m−1, the long gaps to the m integers 2q−m,…,2q−1. The parity of i_t tells whether the letter is b or c.

**Claim A. If, for each of b and c, both gap lengths occur, then σ(abc) is not primitive, so σ is not an automorphism.**
The automorphism b ↦ a^{−(L−1)}b, c ↦ a^{−(L−1)}c, a ↦ a sends the cyclic word w to the cyclic word w' with each gap shortened by L−1, so with gaps 0 and 1; w' is positive, hence cyclically reduced. Since b and c alternate, the two-letter factors of w' are: cb (gap 0 before b), ca and ab (gap 1 before b), bc (gap 0 before c), ba and ac (gap 1 before c). All six occur and no other does. The Whitehead graph is therefore, ignoring multiplicities, the hexagon b – c⁻¹ – a – b⁻¹ – c – a⁻¹ – b through all six vertices. It is connected without a cut vertex. By (W) w' is not primitive, hence neither is w = σ(abc).

**Claim B. Otherwise r = 1, l = L+1, N = 2ql−1, and exactly one gap is short. Conversely r = 1 puts us in this case.**
If all gaps before one of the letters are equal, then the set of short indices or the set of long indices contains only one parity. Each is a nonempty set of consecutive integers, so one of them has size 1: m = 2q−1 or m = 1.
If m = 1: 2qL ≡ −1, so l ≡ −L mod N, l = N−L, and 2l < N gives N < 2L; but N > 2qL. Impossible.
If m = 2q−1: N = 2q(L+1)−1, so 2q(L+1) ≡ 1, l = L+1, and r = (2lq−1)/N = 1. The number of short gaps is 2q−m = 1.
Conversely, r = 1 gives N = 2lq−1 = 2q(l−1)+(2q−1), so m = 2q−1.

Consequence: **if r ≥ 3, σ is not an automorphism.**

## Step 3. The case r = 1 is the table

Let r = 1, k = L−1 = l−2 ≥ 0, n = q−1 ≥ 1. Then N = 2(n+1)(k+2)−1. The cyclic word w has 2n+2 alternating letters b, c, with gap k+1 everywhere except one gap k. After exchanging b and c if needed, the short gap is before a b. The cyclic word v_{k,n} has the same description (its short gap is between the final c and the initial a^k b). So w is a rotation of v_{k,n}, and since |σ(a)| = |σ(b)| = k+2, (σ(a)|σ(b)|σ(c)) = R_m(v) for some m.

The non-a letters of v are at positions k+t(k+2), 0 ≤ t ≤ 2n+1, the last being N−1. Followed cyclically, the next is at N+k. Let U, V be the two windows [m, m+k+1] and [m+k+2, m+2k+3].

- m = N−k−3: V = [N−1, N+k] holds two non-a letters, but r = 1. Not authentic.
- m = N−1: U = [N−1, N+k] holds two. Not authentic.
- 0 ≤ m ≤ N−k−4: U and V lie in [0, N+k−1], where the non-a letters are all positions ≡ k mod (k+2). So each has one non-a letter, **at the same offset** i.
- N−k−2 ≤ m ≤ N−2: U contains position N−1 at offset i = N−1−m, 1 ≤ i ≤ k+1, and V contains position N+k at offset N+k−m−(k+2) = **i−1**.

So it remains to prove: equal offsets give a product of the maps A, P and permutations (Step 4), and offsets i, i−1 give no automorphism (Step 5). Let y and z be the non-a letters of σ(a) and σ(b), so {y,z} = {b,c}.

## Step 4. Equal offsets: σ is a product of elementary maps

U = a^i y a^{k+1−i}, V = a^i z a^{k+1−i}, 0 ≤ i ≤ k+1. Let Z_e = U for e even and V for e odd. The word (UV)^{n+1} = Z_0 Z_1 … Z_{2n+1} has length N+1, its letters alternate y, z, it starts with a^i y and all its inner gaps are k+1. The word UVW, with W = σ(c), starts with the same a^i and has the same letters and gaps, except that one gap is k: either the gap before letter number t (letters numbered from 0; t ≥ 2 as the gap between U and V is k+1), or the gap running from the end of W around to the start of U. So UVW is (UV)^{n+1} with one a deleted there.

In the free group, W is thus Z_2…Z_{t−1} a⁻¹ Z_t…Z_{2n+1}, or Z_2…Z_{2n+1}a⁻¹. So the subgroup ⟨U,V,W⟩ contains a, then y and z, and is F3; with (H) σ is an automorphism. For (iii) we need a product of positive maps.

*Left form:* the short gap is before letter t and i ≥ 1. Put Y = a^{i−1} y a^{k+1−i}, Z = a^{i−1} z a^{k+1−i}. Then U = aY, V = aZ and W = pDs, where p = Z_2…Z_{t−1}, s = Z_{t+1}…Z_{2n+1}, and D = Y if t is even, Z if t is odd.

*Right form:* all other cases. Then k+1−i ≥ 1: if the short gap is the one around the end, it consists of some number ≥ 0 of a's ending W and the i a's starting U, so i ≤ k; otherwise i = 0. Put Y = a^i y a^{k−i}, Z = a^i z a^{k−i}. Then U = Ya, V = Za and W = pDs, where D is the block Z_e without its last a; here e = 2n+1 for the gap around the end and e = t−1 for i = 0. In the latter case t ≥ 3, since with i = 0 the block V already ends in k+1 a's, so the gap before letter 2 is not short. So e ≥ 2 and p = Z_2…Z_{e−1}, s = Z_{e+1}…Z_{2n+1}.

Let ψ: a↦a, y↦Y, z↦Z, a product of maps P_ya, P_za, A_ya, A_za. In the left form with D = Y:
ψ∘P_za∘A_ay∘π, where π: a↦a, b↦z, c↦y, sends a ↦ aY = U, b ↦ aZ = V, c ↦ Y = D.
With D = Z take ψ∘P_ya∘A_az∘π', π': a↦y, b↦a, c↦z, which sends a ↦ aY, b ↦ aZ, c ↦ Z. In the right form replace P_za, A_ay by A_za, P_ay (and P_ya, A_az by A_ya, P_az), giving a ↦ Ya, b ↦ Za, c ↦ D.
Finally compose on the right with maps P_ca, P_cb, A_ca, A_cb: they leave the images of a and b as U and V and multiply the image of c on the left or on the right by U or V. As p and s are products of U's and V's, they turn D into pDs = W. So σ is such a product. This is (iii), and (iii) ⇒ (i) is clear.

## Step 5. Offsets i and i−1: σ is not an automorphism

U = a^i y a^{k+1−i}, V = a^{i−1} z a^{k+2−i}, 1 ≤ i ≤ k+1. The gap between y and z is k, so it is the only short one. All others are k+1, so W = a^{i−1}(y a^{k+1} z a^{k+1})^n a^{−i} (written in the free group; the word itself ends in z a^{k+1−i}).

Conjugate all three by a^{i−1} (x ↦ a^{−(i−1)} x a^{i−1}), and use the basis a, Y = y a^{k+1}, Z = z a^{k+1} of F3:

U ↦ a y a^k = aYa⁻¹, V ↦ z a^{k+1} = Z, W ↦ (YZ)^n a⁻¹.

Let C = (YZ)^n a⁻¹. Then C, Y, Z is a basis of F3, and a = C⁻¹(YZ)^n. Hence aYa⁻¹ = C⁻¹ T C with T = (YZ)^n Y (YZ)^{−n}, and σ(F3) is conjugate to ⟨C, Z, T⟩. If this were F3, sending C to 1 would give ⟨Z,T⟩ = F(Y,Z), the free group on Y, Z. But ⟨Z,T⟩ is the set of labels of closed paths at vertex 0 in this labelled graph: vertices 0,1,…,2n; edges 2j → 2j+1 labelled Y and 2j+1 → 2j+2 labelled Z (0 ≤ j < n); a loop Z at vertex 0; a loop Y at vertex 2n. No vertex has two outgoing or two incoming edges with the same label: vertex 0 has out Z, in Z, out Y; an odd vertex has in Y, out Z; an even vertex strictly between has in Z, out Y; vertex 2n has in Z, out Y, in Y. In such a folded graph a reduced word lies in the subgroup iff its path from vertex 0 exists and closes. The path of Y goes from 0 to 1 ≠ 0. So Y is not in ⟨Z,T⟩, a contradiction. σ is not an automorphism.

## Step 6. Conclusion

(iii) ⇒ (i) is clear. (i) ⇒ (ii): r = 1 by Step 2, and by Steps 3 and 5 the row index is at most N−k−4. (ii) ⇒ (iii): a listed row has equal offsets by Step 3, and Step 4 applies; exchanging b and c composes σ with a letter permutation. ∎

## Step 7. Remarks

**Letter permutations.** A listed mode has letter counts |a| = N−2q, |b| = |c| = q. Since 2lq−rN = 1, gcd(q,N) = 1, and q ≥ 2, so N−2q ≠ q. Any authentic σ has |b| = |c| ≠ |a| likewise. So a letter permutation taking a listed mode to an authentic one fixes a.

**The determinant carries no information.** Let b₁, c₁ be the numbers of b and c in σ(a). As b₁+c₁ = r and σ(ab) has r of each, σ(b) contains c₁ letters b and b₁ letters c. σ(a) and σ(b) have equally many a's. Subtracting columns, the determinant of the 3×3 incidence matrix is ±(b₁−c₁) times the determinant of f, which is 1. By alternation and r odd, b₁−c₁ = ±1. So the incidence matrix of every authentic σ has determinant ±1.

**Primitive words.** For r ≥ 3, Claim A shows that not even σ(abc) is a member of a basis. For r = 1 the cyclic word of σ(abc) is that of v, which is primitive since R_0(v) is an automorphism.

**Smallest case with r ≥ 3**: 13 letters, e.g. σ(a) = abacb, σ(b) = acabc, σ(c) = abc (found by enumeration).
