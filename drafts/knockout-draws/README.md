# A knockout that never favours a weaker team needs a draw for its first round

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

Take 8, 16, 32, ... ranked teams in a knockout without byes. Call the format *ordered* if a better team never has a smaller title chance than a worse one, for every table of winning probabilities in which better teams do at least as well against every opponent.

- If the first-round opponents of the three lowest-ranked teams are set in advance, the format is not ordered. Later reseeding or later draws do not repair this. So no format without any draw is ordered, which is the answer Fried (arXiv 2405.05281, Open Question 2.6.12) conjectured. A completely random draw is ordered (Chen and Hwang 1988).
- For 8 teams, setting the opponents of teams 7 and 8 is already too much. Setting only 1 against 8 and drawing the rest is ordered.
- For 8 teams without a draw, pairing the first round game by game does not help either. This part is computer-assisted.

**Size.** The effect can be tiny. With 8 teams, the largest reversal we found under highest-against-lowest reseeding is 0.20 percentage points, against 12.5 for the usual fixed bracket. In 60,000 sets of Elo ratings reseeding never reversed a pair. These size figures come from numerical searches and are not proved. The search scripts are not included here.

**Limits.** Pairings are fixed before each round starts, except in the 8-team game-by-game result. The comparison is between different teams under one ranking; nothing is said about a team that tries to be ranked lower. Hwang (1982), Horen and Riezman (1985), Schwenk (2000), Edwards's thesis (1991) and the full text of Arlegi (2022) were not read by the drafting sessions. The second reader named below opened the last three and named no earlier proof, but one may exist. For brackets fixed in advance the failure was known (Vu and Shoham 2011, Theorem 5.3, and earlier work).

**Who has checked it.** A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.

**Files.** `paper.tex` has the full proofs. `python -B verify.py` (about 10 seconds, standard library only) takes the first-round meetings forced by Step 1 of the proof as given and checks the rest in exact arithmetic, at 8, 16, 32 and 64 teams for Theorem 1 and at 8 for Theorem 2. Step 1 itself is checked for 8 teams. The script also checks the stored certificate `game_by_game.json` for Proposition 4 and recomputes the worked example. Theorem 3 is only tested there, on 500 floating-point matrices; its proof is in the paper. `python -B verify.py --plant` weakens the hypothesis to "only team 8's opponent is set" and must fail.
