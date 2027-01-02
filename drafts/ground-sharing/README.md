# Can two teams always share a ground in a double round robin?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## Double round robins without complete ground sharing

Wallis (1983) showed that the teams of any single round robin can be paired, and home and away allocated, so that exactly one team of each pair is at home in every round. He asked whether some double round-robin timetable makes this impossible when the two meetings of any two teams must be at opposite grounds.

**Claim.** Yes. Such timetables exist for every even number of teams n ≥ 8, and for no smaller even n. In each example both halves are themselves single round robins.

**Evidence.** An explicit 8-team timetable fails by a printed case table of 57 contradictions. Used as a block inside larger timetables, it proves every even n ≥ 16. For n = 10, 12 and 14 the proof is an exhaustive computer search over all pairings of explicit timetables. For n = 6 Wallis had already checked every timetable.

For any fixed timetable and pairing, feasibility can be tested in time proportional to the number of matches.

**Limits.** The timetable is fixed first, and all teams must be paired. Some can still share: at most 2 of 4, 3 of 5, 3 of 6 and 4 of 7 pairs in the 8-, 10-, 12- and 14-team examples. At n = 8 failure is rare. Among ordered pairs of single round robins on eight labelled teams, ignoring the order of the rounds within each half, 141,120 of 38,937,600 fail (about 0.36%). Timetables whose halves have the same rounds, in any order, never fail. With odd n and byes we have only a computer-checked 9-team example. There, no choice of four pairs works if exactly one team of a pair must be at home in every round in which both play. If the two teams merely may not both be at home, so that both may be away, 541 of the 945 choices do work, and the example shows nothing.

**Closest work.** Wallis, *A tournament problem*, J. Austral. Math. Soc. B 24 (1983) 289–291, poses the question, settles six teams and leaves the rest open. His textbook *Introduction to Combinatorial Designs* (2nd ed., pp. 171–172, near Theorem 11.5) returns to it under the name "proper orientation" and still leaves eight teams open; we cite this from a second reader's report and could not open the pages ourselves. We found no later answer. We could not read his *One-Factorizations* (1997) nor the 1985 Mendelsohn–Rosa survey, so priority is not certain.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Wallis's *One-Factorizations* and the 1985 survey by Mendelsohn and Rosa were not read. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
