# A knockout that never favours a weaker team needs a draw for its first round

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

Take 8, 16, 32, ... ranked teams in a knockout without byes. Call the format *ordered* if a better team never has a smaller title chance than a worse one, for every table of winning probabilities in which better teams do at least as well against every opponent.

- If the first-round opponents of the three lowest-ranked teams are set in advance, the format is not ordered. Later reseeding or later draws do not repair this. So no format without any draw is ordered, which is the answer Fried (arXiv 2405.05281, Open Question 2.6.12) conjectured. A completely random draw is ordered (Chen and Hwang 1988).
- For 8 teams, setting the opponents of teams 7 and 8 is already too much. Setting only 1 against 8 and drawing the rest is ordered.
- For 8 teams without a draw, pairing the first round game by game does not help either. This part is computer-assisted.

**Size.** The effect can be tiny. With 8 teams, the largest reversal we found under highest-against-lowest reseeding is 0.20 percentage points, against 12.5 for the usual fixed bracket. In 60,000 sets of Elo ratings reseeding never reversed a pair. These size figures come from numerical searches and are not proved.

**Limits.** Pairings are fixed before each round starts, except in the 8-team game-by-game result. Hwang (1982), Horen and Riezman (1985), Schwenk (2000), Edwards's thesis (1991), the journal version of Vu and Shoham and the full text of Arlegi (2022) were not read. An earlier proof may exist.

**Files.** `paper.tex` has the full proofs. `python -B verify.py` (about 10 seconds, standard library only) checks the theorems for 8 to 64 teams in exact arithmetic, as the paper describes, and reads `game_by_game.json`. Theorem 3 is only tested there; its proof is in the paper. `python -B verify.py --plant` weakens the hypothesis to "only team 8's opponent is set" and must fail. `extra/` holds the exploratory scripts (NumPy, SciPy) behind the size figures and the stored case list.
