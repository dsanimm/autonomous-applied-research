> **What this is.** The report of GPT-6.3 Astra, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee report on Q2 and nested approval committees

22 December 2026 · Review of the supplied claim, proof, verifier and data

**The two finite theorems hold.** All 4,206 certificate cases pass independently. Rule A has **exact** worst ratio 428/429 for both the core and EJR+, including arbitrary legal ties. Below I give a matching 429-voter election. For B the certificates give an upper bound; no sharpness claim follows. Specify one consistent chain per profile, qualify the literature claim and correct the size-2 rounding.

## 1. Definitions — PROVED

[Lackner and Skowron, §§3.3, 4.1–4.4, Definitions 3.2, 4.3 and 4.10](https://rohitvaish.in/data/Papers/%5BLackner%2CSkowron%5D%20Multi-Winner%20Voting%20with%20Approval%20Preferences.pdf) use the stated Hare core. A nonempty group V can afford s seats exactly when s ≤ floor(k|V|/n), including equality. Every group member must strictly improve. T may overlap W, including common members approved by the group. A larger-than-k T is unaffordable even for all voters, and an empty T improves nobody. For fixed nonempty T use the entire set of strict gainers, since removing voters cannot improve affordability. Hence the test is k·g < s·n for every T. Equality violates the core.

By [Brill and Jannik Peters, Definition 10 and Proposition 4](https://wrap.warwick.ac.uk/id/eprint/177752/1/WRAP-robust-verifiable-proportionality-axioms-multiwinner-voting-Bril-2023.pdf), EJR+ forbids a losing candidate approved by at least ceil(ℓn/k) voters each with fewer than ℓ representatives. The same maximal-group argument works. Higher ℓ than k cannot qualify. Ordinary EJR requires a voter with at least ℓ representatives in each group meeting that size threshold and sharing at least ℓ approved candidates. In an EJR violation at least one common candidate must be missing, witnessing an EJR+ violation. JR is the ℓ=1 case. These tests include exact quota ties. The argument assumes n ≥ 1 and positive feasible k. With zero candidates there are no requested sizes.

## 2. Rule A reduction — PROVED

Write b_j for a voter's approval bit for member j, u for their count at the current size. At size j the difference in (D) is (b_{j−1} − b_{i′})/u for u>0, zero otherwise. The chosen deletion maximizes remaining score, so this alternative minus chosen sum is nonpositive even in a tie. At size 7 the contribution for swapping out q is +1/(u+1) for an approved entrant and unapproved q, −1/u for the opposite pair, zero otherwise. Across h outsiders it is t/(u+1) if q is unapproved, and −(h−t)/u otherwise. This gives exactly (S) without assuming the outsiders have identical supporters. The same set O is used for every voter. Summation may discard constraints, which is safe when proving an upper bound.

Let H denote the chain length here. For each k and blocking size s=1,…,k, take each internal bitmask M with r=|M|≤s and h=s−r. The only void cases removed are h=0 and M contained in the prefix. The count for that s is Σ_{r=0}^s binom(H,r) − binom(k,s). This includes all-outside sets, later members, mixed sets, and s=k. For EJR+ there are k(H−k+1) choices, including one representative for any non-chain candidate. Testing cases requiring more candidates than actually available only strengthens the check. For each mask of chain approvals every t=0,…,h occurs in the check. No joint distribution assumption is needed.

For m<7, embed **each given run** by deleting the unapproved padding first. Zero loss is minimal even if some original members also cost zero. Any original violation survives. For m≥7 a global maximum exists and is swap-stable. Use one chain for all lengths, with any fixed choice among tied chains for the resolute definition. Independent tie draws on different calls need not nest. For example, on three universally approved names one could separately output {a} and {b,c}. Every individual chain has the proved guarantees.

## 3. Rule A certificates — PROVED, with a table correction

I used the standard-library checker `referee.py`. It imports no part of the provided verifier. It constructs the 21 deletion and 7 swap rows by marginal changes, generates cases by total size and masks, removes each key exactly once, validates the row family, positive denominator and nonnegative integer multipliers, and tests every residual with unbounded Python integers. For each voter type the weighted comparison sum is computed first at outsider approval bits 0 and 1. With h>0 the sum for t approvals is (h−t) times the former plus t times the latter. Internal moves thus receive the factor h too. For h=0 only the internal comparisons occur. The per-type upper bound Qv ≤ μ + Σ y_s r_s sums to Qg ≤ nμ because every aggregate row is nonpositive. No solver tolerance is involved.

**1,441 core + 84 EJR+ certificates, 499,840 case/type evaluations.** Exact maxima of the supplied bounds follow.

| k | Core cases | EJR+ cases | Core | EJR+ |
|---|---:|---:|---:|---:|
|1|7|7|0.573002506266|0.573002506266|
|2|34|12|0.83549881012|0.83549881012|
|3|94|15|0.95675676012|0.95675676012|
|4|185|16|0.99766900128|0.99766900128|
|5|289|15|0.9821428596|0.9821428596|
|6|384|12|0.90322580876|0.85714286364|
|7|448|7|0.9545454555|0.8750000014|

Both .836 entries should read .835 to nearest thousandth, or use .835499 to avoid double rounding. Label the table as rounded, since several displayed entries round down. In the example use ≈ for μ/Q. The file gives 0.24941725032. Its ratio is below one by 0.00233099872, equivalent to 0.00058274968 of the electorate below the quarter quota. The supplied near-tight election gives 24,940,341/100,000,000 strict gainers, ratio 0.99761364. Only the prefix through size 4 is needed. In a full continuation the final survivor is 1, not 0.

### Exact sharpness, independently reconstructed

Take k=4, members 0,…,6 and outsider 7. For the unscaled harmonic differences use the following nonzero multipliers, **all divided by 429**.

| Row | Numerator |
|---|---:|
|D(5,i), i=0,…,3|66 each|
|D(6,i), i=0,…,3|41 each|
|D(6,4)|39|
|D(7,4), D(7,5)|50, 94|
|S(4), S(5), S(6)|282, 150, 144|

I reconstructed these rational values from the file and verified v − Σ y·difference ≤ 107/429 on all 256 ballots using exact fractions. The indicator here is approval of 7 and no approval in 0,…,3. The checker separately verifies that every other A case, except the identical EJR+ test, has file bound strictly below 428/429.

For equality let X={0,1,2,3}. Each row gives the indicated multiplicity **per subset** of X of the given size, with exactly the listed extra approvals.

| Number chosen from X | Extra approvals | Voters per subset | Total |
|---:|---|---:|---:|
|3|none|45|180|
|1|4|9|36|
|2|5|9|54|
|3|6|13|52|
|0|4,7|10|10|
|0|5,7|10|10|
|0|4,5,7|9|9|
|0|4,6,7|39|39|
|0|5,6,7|39|39|

There are 429 voters. Direct score enumeration permits excluding 7 and deleting 6,5,4 in order, using ties. At X exactly 107 voters approve 7 and are unrepresented. Both ratios are 4·107/429 = **428/429**, short by exactly 1/429. One more such voter would be necessary at this n to reach 108. This establishes the worst case over all legal chains, without asserting equality for every tie convention.

## 4. Rule B — PROVED

The finite set of chains has an optimum. Every feasible alternative has nonpositive total change from it. I regenerated all distinct nonidentity moves from the identity list by removing and reinserting one member, transposing two positions, or removing one member and placing an outsider in any final position. There are 49 distinct internal relocations and 28 transpositions, overlapping in 7 adjacent swaps, plus 64 outsider replacements with insertion. All eight files contain precisely these 134 distinct lists and the stated weights. Optimality against this subset is necessary, which suffices. No converse or claim of efficient optimization is needed.

For each list I built the changed prefix sets and added 840α_j times the harmonic difference of the two prefix approval counts. A list containing one outsider has only two possible changes at a fixed internal ballot, so the h−t and t formula in item 3 holds. The same count formula applies with H=8, stopping the core cases at 7. The checker verified **2,561 core + 120 EJR+ certificates, 1,613,056 case/type evaluations**.

| k | Core cases | EJR+ cases | Core bound | EJR+ bound |
|---|---:|---:|---:|---:|
|1|8|8|0.56412366976|0.56412366976|
|2|43|14|0.8241497384|0.8241497384|
|3|132|18|0.93504985092|0.93504985092|
|4|287|20|0.96490951872|0.96490951872|
|5|490|20|0.9733087098|0.9733086468|
|6|705|18|0.96743864952|0.9668335248|
|7|896|14|0.9759343818|0.9466397808|
|8|—|8|—|0.9805734976|

The largest bound is 153214609/156250000, at k=8, ℓ=2 and an outsider. It is strictly below .9806. This is an EJR+ bound. The largest core bound is .9759343818. No size-8 core conclusion follows.

When m<8 the padded chain includes all originals. Removing dummies from the ranking keeps every original already in each padded prefix and possibly adds more, so each utility weakly increases. A blocking original T would still strictly improve against the padded prefix. An original losing c remains absent in that prefix and any underrepresented supporters remain underrepresented there. This argument needs no assumption about dummy tie order.

## 5. Boundary and comparison profiles — PROVED

* **Eight-seat start.** For the 99,999,999 voters I scored all nine 8-sets, then every possible single deletion at each step. Excluding 8 uniquely maximizes PAV. Every other 8-set is one swap away, so this is also the only swap-stable start. The forced removals are 7,6,5,4. In units of 1/840 the respective best-minus-second gaps for the start and four steps are 16,799,580, 16,799,580, 16,799,510, 16,799,160 and 16,799,860. At {0,1,2,3}, candidate 8 has 26,505,455 unrepresented supporters. Their ratio is 106,021,820/99,999,999 > 1. This refutes the eight-seat extension even under global maximization and favorable tie-breaking.
* **Sequential Phragmén.** I recomputed purchase times with exact rational balances. Voters earn one unit per unit time and supporters of the first affordable candidate spend their balances. The strict order is 8,2,4,3,5,6. Ballot masks 7,139,147 have 22+23+22=67 voters, all approving 0 and 1 and represented only by 2, 3 or 4 respectively. Since 6·67 ≥ 2·200, EJR fails.
* **Sequential PAV.** Comparing full scores after each possible addition gives 0,1,2,3,4,5 with winning gaps 22,21,22,22,64/3,65/3. The 3,347 voters approving only 6 exceed 20,000/6. Both rival examples are tie-free.

## 6. Direct finite search — PROVED for the searched domain

I enumerated every binary profile for 1–3 voters and 1–8 candidates up to voter and candidate relabeling, including empty ballots and repeated columns. I sorted candidate supporter columns and kept the lexicographically first multiset under voter permutations. This gives 44, 294 and 2,774 representatives respectively. I scored all committees, took every allowable initial set, followed every maximizing deletion and merged identical states. Each reachable committee was checked directly against all relevant T and losing candidates. For EJR+ sorting a losing candidate's supporters by increasing utility v_j allows the exact test jk < n(v_j+1) at each one-based rank j. For the core, equal utility vectors share the same blocking test.

No violation among **3,112 profiles and 76,057 reachable profile/committee pairs**. Counts by size 1 to 7 were 8,235, 12,730, 14,847, 14,883, 12,678, 8,323 and 4,361. Another 200 seeded random profiles with 8–9 candidates and 4–12 voters gave 2,133 pairs and no failure. This search is a cross-check. The certificates supply the unrestricted proof.

## 7. Claim and literature — GAP you can fix

**Question.** [Lackner and Skowron, Chapter 7, §7.1, Q2](https://doi.org/10.1007/978-3-031-09016-5_7) do call EJR with committee monotonicity the main open question in that discussion. The quoted fragment matches the [book text](https://duch.mimuw.edu.pl/~ps219737/wp-content/uploads/2023/03/multiwinner-book.pdf#page=111). Restore the condition immediately preceding it, which considers what one might try **if such a rule does not exist**. They do not assert incompatibility. The parenthesis in the claim describes their resolute definition.

**Claim and application.** Both constructions and the shortlist consequence are valid for arbitrary finite approval profiles with n≥1, at feasible positive sizes only. Say explicitly that the publisher computes one ranking from the same ballots and candidate pool and uses its prefixes. Fix the starting horizon independently of the requested length. The result permits any legal chain, not arbitrary separate redraws of the chain across queries. One may append remaining candidates in any fixed order for monotonicity beyond the horizon, with no further fairness guarantee.

**Evidence.** The counts are correct. Replace the assertion about largest blocking-group ratios with “The largest certified upper bounds across the core and EJR+ tests are 0.99766900128 for A and 0.9805734976 for B. A ratio of at least one would violate the corresponding test.” Optional addition — “For A the exact worst ratio is 428/429.” Neither certificate tightness for B nor an actual blocking group follows from a dual bound.

**Limits and prior work.** The JR example, the two comparison statements and the attribution to Dominik Peters are sound. The broad statement about the general question should identify **simultaneous nesting** and qualify search coverage. Relevant distinctions follow.

* [D. Peters, IJCAI 2025, Theorem 4.1, Example 4.3 and Theorem 4.5](https://arxiv.org/pdf/2501.18304) proves every local PAV optimum is in the core for k≤7. For k=8 some global PAV winners fail, but at least one global winner is in the core. His fixed-size results do not supply the chain. Footnote 3 already gives a possible sequential Phragmén failure at six. [Sánchez-Fernández et al., Theorem 1 and Table 2, preprint v1](https://arxiv.org/pdf/1611.09928v1) give the sequential PAV (RAV) JR threshold and a size-6 example. These failure phenomena are prior results.
* [Brill and J. Peters, Proposition 8](https://wrap.warwick.ac.uk/id/eprint/177752/1/WRAP-robust-verifiable-proportionality-axioms-multiwinner-voting-Bril-2023.pdf) prove an EJR+ pair for **each** adjacent k,k+1. The pair may change with k. This already implies a nested EJR+ chain through 3 by taking a 2,3 pair and retaining a supported member of the pair at 1 if possible. If neither member has support, a unanimous loser would violate EJR+ at 2, so either singleton works. Similarly a two-seat core committee yields a core singleton by that argument. These are elementary consequences, not claims of a published seven-seat theorem.
* [Brill et al., Theorem 4.3](https://link.springer.com/article/10.1007/s10107-022-01852-1) combine monotonicity and EJR in party-approval apportionment, where a party may receive multiple seats. [Papasotiropoulos, Theorems 1–2](https://arxiv.org/pdf/2609.35331) establishes EJR for reverse sequential PAV when at most two names are deleted from the full field, and failures for each larger deletion count on some election. This concerns m−k and a start from all names. It does not rule out A.
* [Becker, Greger and D. Peters, Theorems 6.5 and 7.2](https://arxiv.org/pdf/2609.11912) settle core existence at every fixed size via harmonic entropy, even obtaining core+. This addresses the book's Q3 existence question. Their guarantee does not select mutually nested winners for all sizes. [Lin and Wang](https://doi.org/10.48550/arXiv.2609.29646) provide a factor-two guarantee for sequential Phragmén. [Chandak, Goel and Peters, Appendix B.2](https://dominik-peters.de/publications/perpetual-proportional-jair.pdf) discuss Q2 as open and give a reduction from online weak EJR.

**Search scope and proposed wording.** Web and public [DataCite](https://api.datacite.org/dois?query=%22committee%20monotonicity%22) searches through 22 December 2026 covered EJR, EJR+, committee/house monotonicity, proportional rankings, reverse sequential PAV, core and small committees. The successful metadata queries returned 5 records for monotonicity combined with EJR/core terms, 14 for a broader rankings/monotonicity query and 87 for a 2026 approval/multiwinner/representation query, with overlap and irrelevant hits. Records included December arXiv and Zenodo deposits. Some further registry queries timed out. Indexing, abstracts and terminology limit negative evidence. I found no prior unrestricted-profile seven-prefix core or eight-prefix EJR+ result, or resolution of all-size compatibility. Use “As of 22 December 2026, we found no resolution of whether a single nested chain can guarantee EJR, or the core, at every size.” Do not claim exhaustive priority. The date excludes the rest of December.

## Reproduction

From the supplied folder I ran `python -B verify.py` with numerical-library thread counts set to one and `python -B out/referee.py` with assertions enabled. The supplied verifier printed ALL OK. The independent checker exited 0. Its calculations use integer scores and rational arithmetic, with decimal display only. It reads the JSON data and transcribes the eight PH ballot weights. No search code, optimization package or external election service was used. The only new files are this report and the independent checker.
