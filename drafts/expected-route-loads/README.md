# Capping expected route loads costs less than a factor of three

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

Delivery routes are often planned before customer demands are known. A common planning rule says that the expected demand on each route must fit the vehicle. This note asks how much that rule can cost.

**Result.** The rule multiplies the lowest possible expected distance by less than 3, in every finite case where that distance is not zero, and 3 cannot be lowered. This holds when the vehicle returns to the depot only after running out, and also when it may return early. Demands may depend on each other. Needed: as many routes as you like, each with a fixed order of visits; distances that are the same in both directions and satisfy the triangle inequality; every customer visited, even if the demand turns out to be zero; and customers whose mean demand fits the vehicle.

**What was known.** Legault and co-authors (arXiv:2508.05877) proved the value 3 for very many random customers in the plane and left all other cases open. The draft this work started from had 3 only for early returns and 3.5 otherwise; a changed construction gives 3 for both.

**How large it is in practice.** The examples that come near 3 have many customers and single orders larger than the truck. In 48 small synthetic cases with ordinary demands the extra distance was between about 0 and 29 percent, largest when most customers need just over half a truck on average. In 12 cases with occasional orders slightly above a full truck it reached 79 percent.

**Not covered.** If at most K routes are allowed, no single constant works for every K. For one fixed K, if the rule can be met at all, the factor is at most 2K and can be as large as K/2. Without the triangle inequality no constant works. If no order can exceed the truck, the exact constant is unknown (between 2 and 3). If returns also carry fixed fees, the result is proved for early returns only when they cost the same fee as running out.

**Not checked.** The paper that raised the question (Hoogendoorn and Spliet, 2025) could not be opened in full. What its theorems cover is taken from the second AI family's report.

**Review.** A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.

**Files.** `paper.tex`: statement and full proof. `verify.py`: exact checks, under a minute; `--plant constant`, `--plant growth` and `--plant direction` each insert an error and make it fail. `ordinary.py`, `ordinary.log`: the practical cases, in floating point.
