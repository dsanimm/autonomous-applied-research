# Tight upper guarantees for several objects and cash

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

Several people share objects and cash, or the cost of several facilities. An "upper guarantee" tells each person the most they can receive (or be billed), knowing only their own values. It is tight if it cannot be lowered for anybody. With one object all tight ones are known. Anna Bogomolnaia and Hervé Moulin (arXiv 2406.14198, Section 8, Q3) asked whether, with several objects and additive values, every tight one is a sum of one-object guarantees. They reported a proof for two people and two objects.

**Result.** For any number of people (at least two), the answer is yes if at most two objects have more than one possible value, and no from three on. The possible values may be any sets of numbers, chosen object by object. With three objects and values from 0 to 1, a counterexample is `1/n + max(x1, x2, x3, x1+x2+x3-1)`. The paper also describes all tight upper guarantees on a box of values, as bundle prices, and measures how far they can be from sums.

**Does it matter?** Sometimes. In a made-up example with two laboratories and three machines of 90,000 euros, the best bill caps built by adding one-machine caps add up to 270,000 on average, the best general ones to 225,000, and the mean cost is 202,500. When values are independent across objects, the larger family gives no gain on average.

**Weak points.** The proofs are short. For two people the answer follows quickly from known facts about tight spans of metric spaces (for values 0 or 1, from a published example of U. Lang, arXiv 1107.5971), and the general form is a standard step in optimal transport; the paper says so. Papers citing the source could not be listed, and four older references were not opened.

**Files.** `paper.tex` has complete proofs. `python -B verify.py` (NumPy, SciPy, a few seconds) tests the statements on finite sets of types. `python -B verify.py --plant threshold` changes "two" to "three" in the main theorem and must fail; `threshold1` and `surcharge` are two more planted errors.
