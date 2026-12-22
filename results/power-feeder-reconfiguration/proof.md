# Setting and notation

G=(V,E) connected (parallel lines allowed), source 0, r_e>0, load currents d_v at v≠0. The *resistive flow* f of a
connected graph H is the unique flow meeting the loads with f_e = (potential drop along e)/r_e. E(H)=Σ r_e f_e².
A tree has only one flow meeting the loads, so E(tree) is its loss.
k=|E|−|V|+1. The heuristic (MF) goes G=G_k ⊃ G_{k−1} ⊃ … ⊃ G_0=T, where G_{j−1}=G_j−e_j and e_j has the smallest
|f_j| among the non-bridge lines of G_j. Write f_j, E_j for G_j, and μ_j=|f_j(e_j)|. OPT is the least tree loss.

Standard fact (O). If f is the resistive flow of H and g any flow in H meeting the same loads, Σ r f g = E(H), because
Σ r f (g−f) sums potential drops around cycles. Hence E(H) ≤ Σ r g². In particular E_k ≤ OPT.

# Theorem 1 (lower bound)

For every integer p≥2 and δ>0 there is a planar network with n=p+2, k=p, loads in {0,1}, on which MF opens a strictly
smallest current at every step and E(T) > (p−δ)·OPT.

**Network.** Nodes 0 (source), 1,…,p, x.
Feeders (0,i), resistance R_i=1+iη, i=1..p. Ties (i,i+1), i=1..p−1, and (p,x), each of resistance ε. Direct line (1,x),
resistance 2pε. Loads: 1 at nodes 2,…,p and at x; 0 at node 1. Total load p. There are 2p+1 lines, so k=2p+1−(p+2)+1=p.
The graph is a cycle 1-2-…-p-x-1 with the source joined to all its nodes but x, hence planar.

Fix η>0 small, then let ε→0. All currents are at most p in size (total load). So potentials of non-source nodes differ
by O(ε), and with g_i=1/R_i, when feeders 1..q are present each feeder current tends to
f_i = p g_i/(g_1+…+g_q). These satisfy f_1>f_2>…>f_q and Σf_i=p. Remaining currents follow from conservation (and, in
step 1, from the ring equation, in which ε cancels). Strict inequalities in the limit hold for all small ε>0.

**Step 1 (q=p).** Let s be the current 1→x on the direct line and t_i=f_1+…+f_i−(i−1). Tie (i,i+1) carries t_i−s, tie
(p,x) carries 1−s. The ring equation is 2p·s = Σ_{i<p}(t_i−s)+(1−s), so s=(1+Σ_{i<p}t_i)/(3p). As η→0, f_i→1, t_i→1,
s→1/3, while every tie carries →2/3 and every feeder →1. So for small η the direct line is the strict minimum. It is not
a bridge. MF opens it.

**Later steps (feeders 1..q left, 2≤q≤p).** The ties now form the path 1-2-…-p-x.
- Feeder q carries the least feeder current, and f_q < p/q (strictly below the average).
- Tie (i,i+1) with i<q carries t_i=f_1+…+f_i−(i−1) ≥ i·p/q−(i−1) = 1+i(p/q−1) ≥ p/q > f_q, using that the i largest
  feeder currents average at least p/q, and i≥1, p≥q.
- Ties beyond node q, including (p,x), are bridges.
So feeder q is the strict minimum among non-bridges, and MF opens it. This repeats for q=p,p−1,…,2.

**Result.** T consists of feeder 1 and the path of ties, so E(T) ≥ p²R_1 = p²(1+η). The tree with all p feeders and the
direct line carries 1 on every line used, so OPT ≤ p+ηp(p+1)/2+2pε. The ratio is at least
p²(1+η)/(p+ηp(p+1)/2+2pε) → p as η,ε→0. ∎

**Consequences.** Since k=p=n−2 on this family, no guarantee c·OPT with constant c holds, nor any guarantee g(k)<k for
some k≥2, nor h(n)<n−2 for some n≥4.

**Corollary (identical lines, positive loads).** The ratio stays unbounded if all lines have equal resistance and all loads
are positive. Take η, ε rational, scale so all resistances are integers, and replace a line of resistance R by R unit
lines in series with zero-load joints. Segments of one line carry equal current, so MF's comparisons between different
lines are unchanged. Whichever segment of the chosen line is opened, what is left of that line is two dead ends carrying
no current, all bridges. Losses are therefore as before. Now put a load θ>0 on every zero-load node. For small θ all
strict comparisons between different lines persist (there are finitely many possible runs), and losses are continuous in
θ, including the loss of the reference tree. ∎

# Theorem 2 (upper bound)

Let λ_j≥1 be the number of edge-disjoint paths in G_{j−1} joining the ends of e_j. For loads of any sign,
E(T) ≤ E(G)·Π_{j=1..k}(1+1/λ_j) ≤ 2^k E(G) ≤ 2^k OPT.

**Proof.** Fix j; orient e_j=(u,v) along f_j, so f_j(e_j)=μ_j≥0. Let D be the potential drop from u to v in G_{j−1} under
f_{j−1}.

(a) *E_{j−1}−E_j=μ_j D.* By (O) in G_j, where f_{j−1} is also a flow meeting the loads, Σ_{G_{j−1}} r f_j f_{j−1}=E_j.
On the other side, f_j restricted to G_{j−1} meets the loads except that μ_j units from u to v are missing. Pairing with
the potentials of f_{j−1} gives Σ_{G_{j−1}} r f_{j−1} f_j = E_{j−1}−μ_j D. Equate.

(b) *Signs.* On G_{j−1}, f_{j−1}−f_j is the resistive flow sending μ_j from u to v, so its size on any line is at most μ_j.
On non-bridges of G_j, |f_j|≥μ_j by the rule. So there f_{j−1} is zero or has the sign of f_j. On bridges of G_j the two
flows agree, since the crossing current is fixed by the loads. Thus f_j f_{j−1}≥0 on every line of G_{j−1}.

(c) Every path P in G_{j−1} from u to v closes a cycle with e_j, so its lines are non-bridges of G_j and |f_j|≥μ_j on them.
Also Σ_P r|f_{j−1}| ≥ |D|. Summing over λ_j edge-disjoint paths and using (b),
E_j = Σ_{G_{j−1}} r|f_j||f_{j−1}| ≥ μ_j Σ_{paths}Σ_P r|f_{j−1}| ≥ λ_j μ_j|D| ≥ λ_j(E_{j−1}−E_j).

So E_{j−1} ≤ (1+1/λ_j)E_j. Multiply over j. G_{j−1} is connected, so λ_j≥1. ∎

The refined product is attained: k+1 equal parallel lines feeding one load have λ_j=j and E(T)=(k+1)E(G). (There the
heuristic is still optimal; the gap is to the meshed loss, not to OPT.)

# What is routine

The energy identity (a) is Lemma 3 of Gupta et al. in another form. The new parts are the family in Theorem 1 and the use
of the minimum-current rule in (b)-(c). Opening instead the line with least loss *increase* gives E(T)≤(k+1)E(G): their
averaging proof of Theorem 1 (RIDe) bounds the mean increase, so also the least. That is a direct consequence of their
argument and is not claimed here.
