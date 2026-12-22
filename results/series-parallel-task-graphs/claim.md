**Claim.** A task graph with known durations can always be made series-parallel by adding precedence constraints so that its critical path grows by a factor below 4. No factor below 20/9 ≈ 2.22 suffices for all graphs. These bounds leave the exact constant undetermined.

**Scope.** All nonempty finite precedence graphs (no cycles) with positive durations, rational for the running-time statement; unlimited processors, no overheads.

**Evidence.** Both bounds have complete written proofs.
- Upper bound: a polynomial-time construction. Schedule every task as early as possible and assign it to the largest cell of a repeatedly halved time axis that fits inside its time slot. On 402 test graphs the worst ratio was 2.5.
- Lower bound: graphs with four duration scales. One explicit graph, with durations 1, 20, 8000 and 12000 and critical path 400,000, forces a factor above 2.11. It is far too large to check by enumeration, so this rests on the proof. Its inequalities were also tested on 600 series-parallel extensions of smaller graphs.

**Closest prior work.** Salamon and Galpin (arXiv 0904.4512) conjectured that 4/3 always suffices; their upper bounds depend on the ratio of longest to shortest duration (also Salamon's 2001 thesis). A six-task counterexample with factor 3/2, checked in Lean, was posted on 21 December 2026 (BoundlessResearch/OpenProblems, CS-F-ALG-0091), so refuting 4/3 is not new here. We found no earlier proof that factor 2 also fails when durations are known, or that some constant always suffices. The upper bound also makes finding the shortest series-parallel extension 4-approximable in polynomial time; Salamon and Galpin had speculated that it might be exp-APX-hard. Assigning intervals to largest contained dyadic cells is a known device.

Only the abstract of one related report (Pan and Hsu, 2004) is available.
