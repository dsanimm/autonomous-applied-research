# Can two teams always share a ground in a double round robin?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## Double round robins without complete ground sharing

Wallis (1983) showed that the teams of any single round robin can be paired, and home and away allocated, so that exactly one team of each pair is at home in every round. He asked whether some double round-robin timetable makes this impossible when the two meetings of any two teams must be at opposite grounds.

**Claim.** Yes. Such timetables exist for every even number of teams n ≥ 8, and for no smaller even n. In each example both halves are themselves single round robins.

**Evidence.** An explicit 8-team timetable fails by a printed case table of 57 contradictions. Used as a block inside larger timetables, it proves every even n ≥ 16. For n = 10, 12 and 14 the proof is an exhaustive computer search over all pairings of explicit timetables. For n = 6 Wallis had already checked every timetable.

For any fixed timetable and pairing, feasibility can be tested in time proportional to the number of matches.

**Limits.** The timetable is fixed first, and all teams must be paired. Some can still share: at most 2 of 4, 3 of 5, 3 of 6 and 4 of 7 pairs in the 8-, 10-, 12- and 14-team examples. At n = 8 failure is rare: 141,120 of the 38,937,600 ordered choices of two single round robins (0.36%). Timetables whose halves have the same rounds, in any order, never fail. With odd n and byes we have only a computer-checked 9-team example (two paired teams never both at home).

**Closest work.** Wallis, *A tournament problem*, J. Austral. Math. Soc. B 24 (1983) 289–291, poses the question and leaves it open. We found no later answer. We could not read his later books (*One-Factorizations*, 1997; *Introduction to Combinatorial Designs*), which may return to it, nor the 1985 Mendelsohn–Rosa survey, so priority is not certain.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Wallis's later books and the 1985 survey by Mendelsohn and Rosa were not read. The proof and checks were read only by sessions of one AI model family.
