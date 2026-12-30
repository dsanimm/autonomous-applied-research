**A small test for local identifiability; twinning only "graded" items can fail**

Setting: the basic local independence model, known structure, all states with positive probability, careless-error plus lucky-guess rate not 1.

**Claim 1.** The Jacobian's column nullity equals that of a small matrix built only from state probabilities. The matrix has two columns per item and one row per non-state one item away from a state. A 16-item model has 65,535 free response coordinates.

**Claim 2.** An item is graded if adding it to every state always yields a state, or if removing it from every state does. Twinning just those items works locally for linear orders of at least two items but can fail in other learning spaces. On the learning space ∅, a, ab, ac, abc, abx, acx, abcx (x needs b or c), twinning the graded items a and x leaves the careless-error rates of b and c unidentifiable at every interior parameter point. Up to relabeling this is the only four-item space with generic local failure (12 of 485), and none with two or three items fails generically. With just one item and its twin the two response channels do not identify the model at interior parameters. Double the graded items and also every item which is not strictly required by any other item. With at least two items this augmented twinning rule gives local identifiability for almost all state probabilities.

**Evidence.** Proof (`proof.md`); 346 modular rank comparisons, exhaustive enumeration and an explicit equal-distribution pair (`verify.py`).

**Closest work.** Stefanutti et al. (2012) are reported to compute the full Jacobian rank numerically. Heller (2017) studied that Jacobian and error-rate trade-offs. Both unread, so Claim 1 may overlap. Gu and Xu settled prerequisite hierarchies, which exclude "b or c" requirements.
