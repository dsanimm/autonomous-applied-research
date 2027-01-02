# Setting

n teams, n even. A double round robin is a list of 2(n-1) rounds; each round is a perfect matching of the teams and every two teams meet in exactly two rounds. A *position* (r,v) means team v in round r; it is H or A. An allocation together with a pairing P of all teams satisfies Wallis's property (P) and the opposite-ground rule exactly when the two positions joined by any of these links differ:

- **m**: (r,v) and (r,w), where v plays w in round r;
- **g**: (r,v) and (s,v), where v meets the same opponent in rounds r and s (v is home once; its opponent then automatically is too);
- **p**: (r,v) and (r,w), where {v,w} is in P.

**Lemma 1 (test).** For a given timetable and P an allocation exists if and only if the graph of these links has no closed walk with an odd number of steps.
Proof. Every link forces a change of value, so an odd closed walk is impossible to label. Conversely a graph without odd closed walks is bipartite, and a 2-colouring is an allocation. Each position has three links, so the test takes time proportional to n(n-1), the number of matches. The lemma holds equally if only some teams are paired. QED

# The eight-team block

Teams 0..7. F1..F7 and G1..G7 are each a single round robin (28 different pairs).

| i | Fi | Gi |
|---|---|---|
| 1 | 01 23 45 67 | 01 24 37 56 |
| 2 | 02 13 46 57 | 02 15 34 67 |
| 3 | 03 12 47 56 | 03 14 26 57 |
| 4 | 04 16 27 35 | 04 17 25 36 |
| 5 | 05 17 26 34 | 05 16 23 47 |
| 6 | 06 14 25 37 | 06 13 27 45 |
| 7 | 07 15 24 36 | 07 12 35 46 |

Let Q be any matching (possibly empty, possibly perfect) of the eight teams. For a team v not covered by Q, written v*, add the links

- **u**: (Fi,v) and (Gi,v), for i=1..7.

**Lemma 2.** For every matching Q, the links m, g, p (from Q) and u (from the uncovered teams) contain an odd closed walk.

Proof. The rotation 1->2->3->1, 5->6->7->5 (0 and 4 fixed) sends Fi to Fi' and Gi to Gi' with the same i' (1->2->3->1, 5->6->7->5, 4 fixed). So a walk using certain statuses yields walks for the rotated statuses. Table A lists 57 sets of statuses (ab: a and b are paired; a*: a is uncovered), each with an odd closed walk using only those statuses. In the walks "F2:0 -m- F2:2" is an m link from (F2,0) to (F2,2). Table B is an exhaustive case split: at each line one team is chosen and all its possible statuses, given the previous choices, are listed. A status is closed when it and the earlier choices contain a row of Table A, or a rotation of it; the row number is in brackets. Every branch closes. QED

**Theorem 1.** For n=8 the timetable F1..F7, G1..G7 admits no pairing of all teams with an allocation satisfying (P) and the opposite-ground rule.
Proof. Lemma 2 with Q a perfect matching (no u links), and Lemma 1. QED

# All even n >= 16

**Lemma 3.** For every even n>=16 there is a single round robin on n teams whose rounds 1..7, restricted to teams W={0..7}, are F1..F7.
Proof. (Known: embedding of one-factorisations; a proof is included for completeness.) Let V be the other N=n-8>=8 teams. Take a round robin on V (N-1 rounds; N is even), use seven of its rounds as M1..M7, and let the other N-8 rounds be colour classes of the remaining games on V; each team of V is in N-8 of these games. Add 8 empty classes, giving N classes. If two classes X,Y have |X|>=|Y|+2, their union consists of paths and even cycles alternating between X and Y; some path has one more X-game than Y-games; exchanging X and Y along it reduces the difference by 2. Repeat until class sizes differ by at most one. The total is N(N-8)/2 games, and (N-8)/2 is an integer, so each class has exactly (N-8)/2 games and misses exactly 8 teams of V. Each team of V is missed by N-(N-8)=8 classes. The bipartite graph joining a class to the teams it misses is thus 8-regular on N+N vertices and splits into 8 perfect matchings (Konig); give the w-th one to team w of W: in round 7+c, team w plays the team matched to class c. So rounds Fi with Mi (i=1..7), and the N later rounds, form a round robin: games inside W occur in rounds 1..7, games inside V once, and w meets each v in V once. QED

Call this round robin S. Let S' be S with Fi replaced by Gi in round i, i=1..7. G1..G7 also contains each game inside W once, so S' is a round robin.

**Theorem 2.** For every even n>=16 the double round robin S followed by S' admits no pairing of all teams satisfying (P) with the two meetings at opposite grounds.
Proof. Suppose a pairing P and an allocation exist. Let Q be the pairs of P inside W. Let v in W be uncovered by Q; its partner v' is in V. Fix i<=7. In round i of S the opponent of v' is some w in V (by Mi), and it is the same in round i of S'. These are the two meetings of v' and w, so v' is home in exactly one of them. As v is always opposite to v', v too is home in exactly one of round i of S and round i of S'. So the u link for v holds. The m and g links for games inside W (which all lie in rounds 1..7 of S and S') and the p links of Q also hold. This contradicts Lemma 2. QED

# n = 10, 12, 14 (finite computation)

In each case both halves are single round robins. A computer search through all pairings (945, 10395 and 135135), cutting a branch as soon as the chosen pairs already give an odd closed walk, finds none that works. `verify.py` repeats it.

- n=12: teams Z_11 and z. Round r (r in Z_11) of the first half: z plays r; r+a plays r-a, a=1..5. Of the second half: z plays r; r+a plays r+b for {a,b} in {1,2},{3,6},{4,8},{5,10},{7,9}.
- n=14: teams Z_13 and z. The same with a=1..6, and {1,2},{3,6},{4,9},{5,12},{7,11},{8,10}.
- n=10, rounds separated by /:
  first half 07 16 28 34 59 / 06 12 39 47 58 / 04 19 25 37 68 / 03 14 27 56 89 / 01 26 38 45 79 / 08 13 29 46 57 / 02 18 35 49 67 / 09 15 24 36 78 / 05 17 23 48 69
  second half 02 15 36 48 79 / 03 19 28 45 67 / 06 17 25 38 49 / 08 13 27 46 59 / 05 16 24 37 89 / 09 12 34 56 78 / 07 14 23 58 69 / 04 18 26 39 57 / 01 29 35 47 68

# Smaller n

For n=2 pair the two teams and give each one home match. For n=4 a round is determined by any one of its games, so each of the three possible rounds occurs twice; take one copy of each, apply Wallis's theorem, and reverse grounds in the other. For n=6 Wallis's exhaustive list (his Table 1) has three types, each with a working pairing; `verify.py` re-checks every labelled six-team timetable. So 8 is the smallest even n.

# How many pairs can share

By Lemma 1 for incomplete pairings, exhaustive search gives the largest number of disjoint pairs that can share simultaneously: 2 of 4 (n=8), 3 of 5 (n=10), 3 of 6 (n=12), 4 of 7 (n=14), for these particular timetables.

# Table A

| No. | Statuses | Closed walk (odd number of steps) | Steps |
|---|---|---|---|
| 1 | 01, 23 | F2:0 -m- F2:2 -g- G2:2 -p- G2:3 -g- F5:3 -p- F5:2 -g- G3:2 -p- G3:3 -m- G3:0 -p- G3:1 -g- F6:1 -p- F6:0 -g- G6:0 -p- G6:1 -g- F2:1 -p- F2:0 | 15 |
| 2 | 01, 24 | F2:0 -m- F2:2 -p- F2:4 -g- G7:4 -p- G7:2 -m- G7:1 -p- G7:0 -g- F7:0 -p- F7:1 -g- G2:1 -p- G2:0 -g- F2:0 | 11 |
| 3 | 01, 25 | F3:1 -m- F3:2 -p- F3:5 -g- G1:5 -p- G1:2 -g- F7:2 -p- F7:5 -m- F7:1 -p- F7:0 -g- G7:0 -p- G7:1 -g- F3:1 | 11 |
| 4 | 01, 26 | F2:0 -m- F2:2 -p- F2:6 -g- G7:6 -p- G7:2 -m- G7:1 -p- G7:0 -g- F7:0 -p- F7:1 -g- G2:1 -p- G2:0 -g- F2:0 | 11 |
| 5 | 01, 27 | F1:2 -g- G5:2 -p- G5:7 -g- F3:7 -p- F3:2 -m- F3:1 -g- G7:1 -p- G7:0 -g- F7:0 -p- F7:1 -g- G2:1 -p- G2:0 -m- G2:2 -p- G2:7 -g- F1:7 -p- F1:2 | 15 |
| 6 | 01, 34 | F1:3 -g- G5:3 -p- G5:4 -g- F3:4 -p- F3:3 -m- F3:0 -g- G3:0 -p- G3:1 -g- F6:1 -p- F6:0 -g- G6:0 -p- G6:1 -m- G6:3 -p- G6:4 -g- F1:4 -p- F1:3 | 15 |
| 7 | 01, 35 | F2:1 -m- F2:3 -p- F2:5 -g- G3:5 -p- G3:3 -m- G3:0 -p- G3:1 -g- F6:1 -p- F6:0 -g- G6:0 -p- G6:1 -g- F2:1 | 11 |
| 8 | 01, 36 | F3:0 -m- F3:3 -p- F3:6 -g- G1:6 -p- G1:3 -g- F6:3 -p- F6:6 -m- F6:0 -p- F6:1 -g- G3:1 -p- G3:0 -g- F3:0 | 11 |
| 9 | 01, 37 | F2:1 -m- F2:3 -p- F2:7 -g- G3:7 -p- G3:3 -m- G3:0 -p- G3:1 -g- F6:1 -p- F6:0 -g- G6:0 -p- G6:1 -g- F2:1 | 11 |
| 10 | 04, 12 | F2:0 -m- F2:2 -g- G2:2 -p- G2:1 -g- F7:1 -p- F7:2 -m- F7:4 -p- F7:0 -g- G7:0 -p- G7:4 -g- F2:4 -p- F2:0 | 11 |
| 11 | 04, 15 | F2:1 -g- G6:1 -p- G6:5 -m- G6:4 -p- G6:0 -g- F6:0 -p- F6:4 -m- F6:1 -g- G3:1 -p- G3:5 -g- F2:5 -p- F2:1 | 11 |
| 12 | 04, 16 | F1:0 -m- F1:1 -g- G1:1 -p- G1:6 -g- F3:6 -p- F3:1 -g- G7:1 -p- G7:6 -g- F2:6 -p- F2:1 -g- G6:1 -p- G6:6 -m- G6:0 -p- G6:4 -g- F1:4 -p- F1:0 | 15 |
| 13 | 04, 17 | F1:0 -m- F1:1 -g- G1:1 -p- G1:7 -g- F6:7 -p- F6:1 -m- F6:4 -p- F6:0 -g- G6:0 -p- G6:4 -g- F1:4 -p- F1:0 | 11 |
| 14 | 05, 12 | F2:0 -m- F2:2 -g- G2:2 -p- G2:1 -g- F7:1 -p- F7:2 -g- G1:2 -p- G1:1 -m- G1:0 -p- G1:5 -g- F3:5 -p- F3:0 -g- G3:0 -p- G3:5 -g- F2:5 -p- F2:0 | 15 |
| 15 | 05, 13 | F3:0 -m- F3:3 -g- G3:3 -p- G3:1 -g- F6:1 -p- F6:3 -g- G1:3 -p- G1:1 -m- G1:0 -p- G1:5 -g- F3:5 -p- F3:0 | 11 |
| 16 | 05, 14 | F2:0 -g- G2:0 -p- G2:5 -m- G2:1 -g- F7:1 -p- F7:4 -g- G1:4 -p- G1:1 -m- G1:0 -p- G1:5 -g- F3:5 -p- F3:0 -g- G3:0 -p- G3:5 -g- F2:5 -p- F2:0 | 15 |
| 17 | 05, 16 | F1:0 -m- F1:1 -g- G1:1 -p- G1:6 -g- F3:6 -p- F3:1 -g- G7:1 -p- G7:6 -g- F2:6 -p- F2:1 -g- G6:1 -p- G6:6 -m- G6:0 -p- G6:5 -g- F1:5 -p- F1:0 | 15 |
| 18 | 05, 17 | F1:0 -m- F1:1 -p- F1:7 -g- G2:7 -p- G2:1 -m- G2:5 -p- G2:0 -g- F2:0 -p- F2:5 -g- G3:5 -p- G3:0 -g- F3:0 -p- F3:5 -g- G1:5 -p- G1:0 -g- F1:0 | 15 |
| 19 | 05, 23 | F2:0 -m- F2:2 -g- G2:2 -p- G2:3 -g- F5:3 -p- F5:2 -g- G3:2 -p- G3:3 -m- G3:0 -p- G3:5 -g- F2:5 -p- F2:0 | 11 |
| 20 | 05, 24 | F4:0 -m- F4:4 -p- F4:2 -g- G6:2 -p- G6:4 -m- G6:5 -p- G6:0 -g- F6:0 -p- F6:5 -g- G4:5 -p- G4:0 -g- F4:0 | 11 |
| 21 | 05, 26 | F1:0 -g- G1:0 -p- G1:5 -m- G1:6 -p- G1:2 -g- F7:2 -p- F7:6 -g- G4:6 -p- G4:2 -m- G4:5 -g- F6:5 -p- F6:0 -g- G6:0 -p- G6:5 -g- F1:5 -p- F1:0 | 15 |
| 22 | 05, 27 | F1:2 -g- G5:2 -p- G5:7 -g- F3:7 -p- F3:2 -g- G7:2 -p- G7:7 -m- G7:0 -g- F7:0 -p- F7:5 -g- G2:5 -p- G2:0 -m- G2:2 -p- G2:7 -g- F1:7 -p- F1:2 | 15 |
| 23 | 05, 34 | F2:3 -g- G6:3 -p- G6:4 -m- G6:5 -p- G6:0 -g- F6:0 -p- F6:5 -g- G4:5 -p- G4:0 -m- G4:4 -g- F4:4 -p- F4:3 -g- G7:3 -p- G7:4 -g- F2:4 -p- F2:3 | 15 |
| 24 | 05, 36 | F1:0 -g- G1:0 -p- G1:5 -m- G1:6 -p- G1:3 -g- F6:3 -p- F6:6 -m- F6:0 -g- G6:0 -p- G6:5 -g- F1:5 -p- F1:0 | 11 |
| 25 | 05, 37 | F2:0 -g- G2:0 -p- G2:5 -g- F7:5 -p- F7:0 -m- F7:7 -g- G7:7 -p- G7:3 -g- F4:3 -p- F4:7 -g- G6:7 -p- G6:3 -g- F2:3 -p- F2:7 -m- F2:5 -p- F2:0 | 15 |
| 26 | 05, 47 | F2:0 -g- G2:0 -p- G2:5 -g- F7:5 -p- F7:0 -m- F7:7 -g- G7:7 -p- G7:4 -g- F2:4 -p- F2:7 -m- F2:5 -p- F2:0 | 11 |
| 27 | 05, 67 | F1:0 -g- G1:0 -p- G1:5 -m- G1:6 -p- G1:7 -g- F6:7 -p- F6:6 -m- F6:0 -g- G6:0 -p- G6:5 -g- F1:5 -p- F1:0 | 11 |
| 28 | 1*, 23 | F2:1 -m- F2:3 -g- G6:3 -p- G6:2 -g- F4:2 -p- F4:3 -g- G7:3 -p- G7:2 -m- G7:1 -u- F7:1 -g- G2:1 -u- F2:1 | 11 |
| 29 | 1*, 24 | F2:2 -g- G2:2 -p- G2:4 -g- F5:4 -p- F5:2 -g- G3:2 -p- G3:4 -m- G3:1 -u- F3:1 -m- F3:2 -g- G7:2 -p- G7:4 -g- F2:4 -p- F2:2 | 13 |
| 30 | 1*, 25 | F3:1 -m- F3:2 -p- F3:5 -g- G1:5 -p- G1:2 -g- F7:2 -p- F7:5 -m- F7:1 -u- G7:1 -g- F3:1 | 9 |
| 31 | 1*, 34 | F1:3 -g- G5:3 -p- G5:4 -g- F3:4 -p- F3:3 -g- G3:3 -p- G3:4 -m- G3:1 -g- F6:1 -u- G6:1 -m- G6:3 -p- G6:4 -g- F1:4 -p- F1:3 | 13 |
| 32 | 1*, 35 | F1:3 -g- G5:3 -p- G5:5 -g- F5:5 -p- F5:3 -g- G2:3 -p- G2:5 -m- G2:1 -u- F2:1 -m- F2:3 -g- G6:3 -p- G6:5 -g- F1:5 -p- F1:3 | 13 |
| 33 | 12, 34 | F1:2 -m- F1:3 -p- F1:4 -g- G6:4 -p- G6:3 -m- G6:1 -p- G6:2 -g- F4:2 -p- F4:1 -g- G5:1 -p- G5:2 -g- F1:2 | 11 |
| 34 | 12, 35 | F1:2 -m- F1:3 -p- F1:5 -g- G6:5 -p- G6:3 -m- G6:1 -p- G6:2 -g- F4:2 -p- F4:1 -g- G5:1 -p- G5:2 -g- F1:2 | 11 |
| 35 | 12, 36 | F2:1 -m- F2:3 -p- F2:6 -g- G7:6 -p- G7:3 -g- F4:3 -p- F4:6 -m- F4:1 -p- F4:2 -g- G6:2 -p- G6:1 -g- F2:1 | 11 |
| 36 | 12, 37 | F2:1 -m- F2:3 -p- F2:7 -g- G3:7 -p- G3:3 -g- F3:3 -p- F3:7 -g- G5:7 -p- G5:3 -m- G5:2 -p- G5:1 -g- F4:1 -p- F4:2 -g- G6:2 -p- G6:1 -g- F2:1 | 15 |
| 37 | 14, 25 | F1:1 -g- G1:1 -p- G1:4 -m- G1:2 -p- G1:5 -g- F3:5 -p- F3:2 -m- F3:1 -g- G7:1 -p- G7:4 -g- F2:4 -p- F2:1 -g- G6:1 -p- G6:4 -g- F1:4 -p- F1:1 | 15 |
| 38 | 14, 26 | F1:1 -g- G1:1 -p- G1:4 -m- G1:2 -p- G1:6 -g- F3:6 -p- F3:2 -m- F3:1 -g- G7:1 -p- G7:4 -g- F2:4 -p- F2:1 -g- G6:1 -p- G6:4 -g- F1:4 -p- F1:1 | 15 |
| 39 | 14, 27 | F1:1 -g- G1:1 -p- G1:4 -m- G1:2 -g- F7:2 -p- F7:7 -g- G7:7 -p- G7:2 -m- G7:1 -p- G7:4 -g- F2:4 -p- F2:1 -g- G6:1 -p- G6:4 -g- F1:4 -p- F1:1 | 15 |
| 40 | 14, 35 | F1:1 -g- G1:1 -p- G1:4 -g- F7:4 -p- F7:1 -m- F7:5 -g- G2:5 -p- G2:3 -g- F5:3 -p- F5:5 -g- G5:5 -p- G5:3 -g- F1:3 -p- F1:5 -m- F1:4 -p- F1:1 | 15 |
| 41 | 15, 26 | F1:2 -g- G5:2 -p- G5:6 -m- G5:1 -g- F4:1 -p- F4:5 -g- G7:5 -p- G7:1 -m- G7:2 -p- G7:6 -g- F2:6 -p- F2:2 -g- G2:2 -p- G2:6 -g- F1:6 -p- F1:2 | 15 |
| 42 | 15, 36 | F1:1 -g- G1:1 -p- G1:5 -g- F3:5 -p- F3:1 -g- G7:1 -p- G7:5 -m- G7:3 -p- G7:6 -g- F2:6 -p- F2:3 -m- F2:1 -g- G6:1 -p- G6:5 -g- F1:5 -p- F1:1 | 15 |
| 43 | 15, 46 | F2:1 -g- G6:1 -p- G6:5 -m- G6:4 -p- G6:6 -g- F6:6 -p- F6:4 -m- F6:1 -g- G3:1 -p- G3:5 -g- F2:5 -p- F2:1 | 11 |
| 44 | 15, 6* | F3:1 -g- G7:1 -p- G7:5 -g- F4:5 -p- F4:1 -m- F4:6 -g- G5:6 -u- F5:6 -g- G3:6 -u- F3:6 -m- F3:5 -p- F3:1 | 11 |
| 45 | 15, 67 | F3:1 -g- G7:1 -p- G7:5 -g- F4:5 -p- F4:1 -m- F4:6 -g- G5:6 -p- G5:7 -g- F3:7 -p- F3:6 -m- F3:5 -p- F3:1 | 11 |
| 46 | 16, 25 | F1:1 -g- G1:1 -p- G1:6 -m- G1:5 -p- G1:2 -g- F7:2 -p- F7:5 -m- F7:1 -g- G2:1 -p- G2:6 -g- F1:6 -p- F1:1 | 11 |
| 47 | 16, 27 | F2:2 -g- G2:2 -p- G2:7 -m- G2:6 -p- G2:1 -g- F7:1 -p- F7:6 -g- G4:6 -p- G4:1 -m- G4:7 -g- F5:7 -p- F5:2 -g- G3:2 -p- G3:7 -g- F2:7 -p- F2:2 | 15 |
| 48 | 17, 25 | F3:1 -m- F3:2 -g- G7:2 -p- G7:5 -g- F4:5 -p- F4:2 -m- F4:7 -p- F4:1 -g- G5:1 -p- G5:7 -g- F3:7 -p- F3:1 | 11 |
| 49 | 01, 2*, 3* | F1:2 -m- F1:3 -g- G5:3 -u- F5:3 -g- G2:3 -u- F2:3 -m- F2:1 -p- F2:0 -g- G2:0 -p- G2:1 -g- F7:1 -p- F7:0 -g- G7:0 -p- G7:1 -m- G7:2 -u- F7:2 -g- G1:2 -u- F1:2 | 17 |
| 50 | 04, 1*, 2* | F1:0 -g- G1:0 -p- G1:4 -m- G1:2 -g- F7:2 -u- G7:2 -m- G7:1 -g- F3:1 -u- G3:1 -m- G3:4 -g- F6:4 -p- F6:0 -g- G6:0 -p- G6:4 -g- F1:4 -p- F1:0 | 15 |
| 51 | 05, 1*, 4* | F1:0 -g- G1:0 -p- G1:5 -g- F3:5 -p- F3:0 -g- G3:0 -p- G3:5 -g- F2:5 -p- F2:0 -g- G2:0 -p- G2:5 -m- G2:1 -u- F2:1 -g- G6:1 -u- F6:1 -m- F6:4 -u- G6:4 -m- G6:5 -g- F1:5 -p- F1:0 | 19 |
| 52 | 05, 1*, 46 | F2:1 -g- G6:1 -u- F6:1 -m- F6:4 -p- F6:6 -m- F6:0 -p- F6:5 -g- G4:5 -p- G4:0 -g- F4:0 -p- F4:5 -g- G7:5 -p- G7:0 -g- F7:0 -p- F7:5 -m- F7:1 -g- G2:1 -u- F2:1 | 17 |
| 53 | 05, 2*, 7* | F1:0 -g- G1:0 -p- G1:5 -g- F3:5 -p- F3:0 -g- G3:0 -p- G3:5 -m- G3:7 -g- F2:7 -u- G2:7 -g- F1:7 -u- G1:7 -g- F6:7 -u- G6:7 -m- G6:2 -u- F6:2 -m- F6:5 -p- F6:0 -g- G6:0 -p- G6:5 -g- F1:5 -p- F1:0 | 21 |
| 54 | 05, 3*, 46 | F4:0 -m- F4:4 -g- G4:4 -p- G4:6 -m- G4:3 -u- F4:3 -m- F4:5 -p- F4:0 | 7 |
| 55 | 05, 3*, 6* | F1:0 -g- G1:0 -p- G1:5 -m- G1:6 -g- F3:6 -u- G3:6 -g- F5:6 -u- G5:6 -g- F4:6 -u- G4:6 -m- G4:3 -u- F4:3 -m- F4:5 -p- F4:0 -g- G4:0 -p- G4:5 -g- F6:5 -p- F6:0 -g- G6:0 -p- G6:5 -g- F1:5 -p- F1:0 | 21 |
| 56 | 1*, 2*, 3* | F1:2 -m- F1:3 -g- G5:3 -u- F5:3 -g- G2:3 -u- F2:3 -m- F2:1 -u- G2:1 -g- F7:1 -u- G7:1 -m- G7:2 -u- F7:2 -g- G1:2 -u- F1:2 | 13 |
| 57 | 1*, 2*, 37 | F1:2 -m- F1:3 -g- G5:3 -p- G5:7 -g- F3:7 -p- F3:3 -g- G3:3 -p- G3:7 -g- F2:7 -p- F2:3 -m- F2:1 -u- G2:1 -g- F7:1 -u- G7:1 -m- G7:2 -u- F7:2 -g- G1:2 -u- F1:2 | 17 |


# Table B

(* = uncovered; "split on team v" lists v's possible statuses.)

- start: split on team 0. Closed: none. Still open: 0*, 01, 02, 03, 04, 05, 06, 07.
- 0*: split on team 1. Closed: none. Still open: 1*, 12, 13, 14, 15, 16, 17.
- 0*, 1*: split on team 2. Closed: 23 (28); 24 (29); 25 (30). Still open: 2*, 26, 27.
- 0*, 1*, 2*: split on team 3. Closed: 3* (56); 34 (31); 35 (32); 36 (30); 37 (57). Still open: none.
- 0*, 1*, 26: split on team 3. Closed: 3* (57); 34 (31); 35 (32); 37 (41). Still open: none.
- 0*, 1*, 27: split on team 3. Closed: 3* (32); 34 (31); 35 (32); 36 (46). Still open: none.
- 0*, 12: split on team 3. Closed: 3* (28); 34 (33); 35 (34); 36 (35); 37 (36). Still open: none.
- 0*, 13: split on team 2. Closed: 2* (28); 24 (33); 25 (35); 26 (36); 27 (34). Still open: none.
- 0*, 14: split on team 2. Closed: 2* (31); 23 (33); 25 (37); 26 (38); 27 (39). Still open: none.
- 0*, 15: split on team 6. Closed: 6* (44); 26 (41); 36 (42); 46 (43); 67 (45). Still open: none.
- 0*, 16: split on team 2. Closed: 2* (32); 23 (34); 24 (40); 25 (46); 27 (47). Still open: none.
- 0*, 17: split on team 3. Closed: 3* (30); 23 (35); 34 (37); 35 (46); 36 (48). Still open: none.
- 01: split on team 2. Closed: 23 (1); 24 (2); 25 (3); 26 (4); 27 (5). Still open: 2*.
- 01, 2*: split on team 3. Closed: 3* (49); 34 (6); 35 (7); 36 (8); 37 (9). Still open: none.
- 02: split on team 1. Closed: 13 (1); 14 (6); 15 (9); 16 (7); 17 (8). Still open: 1*.
- 02, 1*: split on team 3. Closed: 3* (49); 34 (2); 35 (5); 36 (3); 37 (4). Still open: none.
- 03: split on team 1. Closed: 12 (1); 14 (2); 15 (4); 16 (5); 17 (3). Still open: 1*.
- 03, 1*: split on team 2. Closed: 2* (49); 24 (6); 25 (8); 26 (9); 27 (7). Still open: none.
- 04: split on team 1. Closed: 12 (10); 13 (10); 15 (11); 16 (12); 17 (13). Still open: 1*.
- 04, 1*: split on team 2. Closed: 2* (50); 23 (10); 25 (13); 26 (11); 27 (12). Still open: none.
- 05: split on team 1. Closed: 12 (14); 13 (15); 14 (16); 16 (17); 17 (18). Still open: 1*.
- 05, 1*: split on team 4. Closed: 4* (51); 24 (20); 34 (23); 46 (52); 47 (26). Still open: none.
- 06: split on team 1. Closed: 12 (15); 13 (19); 14 (23); 15 (25); 17 (24). Still open: 1*.
- 06, 1*: split on team 7. Closed: 7* (55); 27 (17); 37 (21); 47 (54); 57 (27). Still open: none.
- 07: split on team 1. Closed: 12 (19); 13 (14); 14 (20); 15 (21); 16 (22). Still open: 1*.
- 07, 1*: split on team 6. Closed: 6* (53); 26 (25); 36 (18); 46 (26); 56 (27). Still open: none.
