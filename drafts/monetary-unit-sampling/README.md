# Zero-error limits for systematic monetary-unit sampling from a shuffled list

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

Auditors often shuffle a ledger, pick a random starting euro, take every 10,000th euro after it, and check the items hit. If nothing is wrong, they report "at most 3.0 sampling intervals are misstated, with 95% confidence". In 1983 Gill noted that the belief that shuffling makes this valid had not been proven in general. The paper shows that it is not valid for every ledger.

- **Main result.** A limit that holds for every ledger (items no larger than one interval, n sampled units) must be at least 0.64 √n intervals, and 28.3 √n is always enough. So no fixed factor such as 3.0 works. The upper figure says something only for n of about 800 or more, and the two constants are far apart.
- **Assumptions.** The interval is the ledger total divided by n. The order and the starting euro are drawn at random, independently of each other. Every selected item that is fully wrong is recognised as wrong. The 95% refers to both random draws together.
- **Example (constructed).** 60 equal grants of €9,480 and 312 wrong claims of €100, sample of 60: the sample misses all the wrong claims with probability 0.47, not 0.04.
- **Ordinary case.** In two simulated skewed ledgers there was no excess. With 120 grants varying by 20% it was gone too. We do not know in general which ledgers are safe. No real ledger was examined.
- **What to do.** Draw a new random point inside each interval instead of one start for all. This is a known method, and the 3.0 limit is then valid after a sample without errors. An item hit twice stays in the sample and counts for both points.

**Not new.** That two items can be missed together more often than independence suggests follows from a formula in J. N. K. Rao's 1961 thesis. An earlier draft presented this as its smallest example.

**Main doubt.** Whether an earlier source has the square-root law. None was found. The 2026 paper by van Berkel and Vondenhoff on the same sampling design has now been read: its exact pair formula implies the two-item effect, but it has no bound on the variance and nothing on missing a set of items or on audit limits. Hoogduin et al. (2015) was read only as an abstract. Hartley and Rao (1962) was not read.

**Files.** `paper.tex`: proofs, related work, open questions. `verify.py`: run `python -B verify.py` (about half a minute). With `--plant lower`, `--plant upper` or `--plant ident` one main statement is altered and the run fails, as it should. `table.py`: the simulations behind the table. `referee_check.py`: a separately written check by another session of the same AI model family, not an outside review.

**Who has read it.** A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
