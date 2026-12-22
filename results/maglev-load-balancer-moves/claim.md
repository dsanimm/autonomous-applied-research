**Claim.** Maglev hashing fills a load balancer's M-entry table by letting N backends take turns claiming slots from their own preference lists. When r backends are removed, about rM/N entries must move. Maglev also moves entries between surviving backends. For independent uniformly random lists, fixed N and r, and M → ∞, the expected number of these extra moves is c(N,r)·√M, with c in closed form (`proof.md`). For fixed r, c → 1.0477·√r as N then grows.

So with M → ∞ first and N large afterwards, extra moves are about 1.05·N/√(rM) times the unavoidable ones. This suggests, but does not prove, that holding the ratio needs M to grow roughly as N². The usual "M > 100N" rule is there to balance load; in simulation it does not hold this ratio fixed (next section).

**Evidence.**
- Uniform lists, M=40009, N=10, r=1: 144.2±2.2 simulated, 141.1 predicted.
- Cilium v1.16.0's hash and seed, five configurations fixed beforehand (N=30–80, r=1–8, M=32749–131071): the formula is 0–7% low in those five. In a later configuration (N=30, r=1, M=32749) it was 11% low.
- M≈100N, r=1, simulated ratio of extra to unavoidable moves: about 0.25, 1.6 and 5.6–5.7 for N=10, 100, 1000.

**Scope.** Equal weights, one rebuild. The proof does not cover Maglev's real lists (offset + j·skip mod M); agreement there is empirical. With randomly drawn offsets and skips the formula was too high in a case with few backends (N=5, M=65537, r=1: 113 predicted, 72 simulated) and too low in one with N/√M not small (N=100, M=65537, r=1: 258 against 371). Specially chosen offsets and skips can break it in either direction.

**Closest prior work.** Eisenbud et al. (NSDI 2016, §5.3) plot changed entries for N=1000 and report that larger tables help; they give no formula. The AnchorHash paper (ToN 2021), Slesarev et al. (arXiv 2211.00741), the LRH preprint (arXiv 2512.23434) and the open-source project maglev_ex measure the excess for particular sizes. I found no earlier rate or constant.
