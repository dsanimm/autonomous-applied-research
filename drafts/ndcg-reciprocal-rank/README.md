# NDCG with discount 1/r: when does it order two rankers reliably?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

NDCG scores a ranked list, giving rank r a weight. With weight 1/r, Wang et al. (COLT 2013) could not say whether the score eventually picks the better of two different rankers every time as the list grows. In their model (independent items, yes/no labels, smooth relevance curves) the answer is no.

- **Tie at the top.** Suppose both rankers have the same chance of a relevant item at the very top, not 0 or 1, and that at every depth near the top a fixed share of their items differs. Then each wins with a probability that never drops to zero, however long the list. In one explicit pair the ranker that is ahead on average loses about 39% of the time (numerical value).
- **Near-tie.** With a small gap in top relevance the right order does emerge, but for such pairs, if they stay equally smooth, equally different and equally noisy at the top, the list length needed grows exponentially in 1/gap. For one pair at 0.70 against 0.65 the wrong ranker won 31% of simulated lists of 10,000 items; with the logarithmic weight, about 1%.
- **Correction.** One sufficient condition in the same paper (Theorem 4 in the arXiv version, Theorem 8 in the COLT version; condition 2, for weights r^-b with 2/3 < b < 1) does not guarantee a reliable order. An explicit counterexample is given for every b in that range.
- **Cut-offs.** For rankers tied at the top in this way, where labels near the top stay uncertain even when the item is known, NDCG@k with the logarithmic weight also fails when k grows more slowly than a stated power of n (n^(2/3) for Lipschitz curves).

What to do with it: if you use a 1/r weight and the comparison is close, longer lists help little. If one ranker has the higher expected DCG (the score before dividing by the ideal), averaging DCG differences over more independent lists of the same length does find it. If the expected difference is zero, more lists need not help either. The paper does not say how many queries are needed to compare average NDCG, and it gives no general conclusion about evaluations such as TREC, whose topics differ from each other.

Not checked: real ranking data, graded labels, tied scores. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it. Most papers citing Wang et al. were searched through citation snippets or titles, not read in full.

Files: `paper.tex` (source), `paper.pdf` (compiled, 8 pages), `verify.py`. Run `python -B verify.py` (about a minute, NumPy/SciPy, exit 0). `--plant log` and `--plant top` each alter the main statement and must exit 1. The simulations illustrate the theorems; the proofs are in the paper.
