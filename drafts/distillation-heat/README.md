# Least heat input of any distillation network

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

Separating a mixture by distillation takes heat. Columns can be joined in thousands of ways, and it was not proved which way needs the least. In 2003 Halvorsen and Skogestad found the minimum for one arrangement, the fully coupled (Petlyuk) one, and conjectured that no other arrangement needs less. A 2021 paper still called a version of the question, which also allows some internal heat exchange, open for four or more components.

`paper.tex` gives a proof. For any network of equilibrium stages, mixers, splitters, heaters and coolers, the total heat input is at least a value computed from the feed alone. The value is set by the hardest split between two neighbouring components. Finite networks with nearly pure products can come as close to it as desired.

**Assumptions.** Relative volatilities are constant and the same everywhere. Saturated enthalpies are linear in composition. All heat put in is counted. Heat passed from one stream to another inside the plant can bring the outside demand below the value, except when no component of the condensing stream is lighter than any component of the boiling stream.

**Example.** For 100 kmol/h of benzene, toluene, p-xylene and o-xylene (55/15/15/15) the minimum is about 251 kmol/h of vapour, or 2.4 MW. The best sequence of simple columns needs 346 kmol/h. A published thermally coupled sequence needs 284, so further rearrangement can save at most about 13 % of that. A published scheme with internal heat exchange reaches 208. This does not contradict the bound: its exchange is not of the excepted kind, because the condensing stream (p-xylene) is lighter than one component of the boiling stream (o-xylene).

**Main risks.** Four close earlier papers could not be opened (Fidkowski and Krolikowski 1987, Fidkowski and Agrawal 2001, Drake and Manousiouthakis 2002, Takase and Hasebe 2018). One of them may contain the same bound. The last step of the sharpness proof (finite sections) has been checked by reading only.

**Run.** `python -B verify.py` (NumPy, about 20 seconds) should exit with 0. `python -B verify.py --plant peak` states the bound wrongly on purpose and must exit with 1; `high` and `low` shift it by 1 % and must also fail.
