# Least heat input of any distillation network

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

Separating a mixture by distillation takes heat. Columns can be joined in thousands of ways, and it was not proved which way needs the least. In 2003 Halvorsen and Skogestad found the minimum for one arrangement, the fully coupled (Petlyuk) one, and conjectured that no other arrangement needs less. A 2021 paper still called a version of the question, which also allows some internal heat exchange, open for four or more components.

`paper.tex` gives a proof. Take any network of equilibrium stages, mixers, splitters, heaters and coolers that separates one feed into its pure components. Its total heat input is at least a value computed from the feed alone. The value is set by the hardest split between two neighbouring components. Finite networks with nearly pure products can come as close to it as desired. So it is the exact minimum in the limit of pure products. Impure products can need less, and the paper gives the correction.

**Assumptions.** The feed contains every component. Relative volatilities are constant, distinct and the same everywhere. Saturated enthalpies are linear in composition, and every component has a positive latent heat. No product leaves colder than its boiling point. All heat put in is counted. Heat passed from one stream to another inside the plant can bring the outside demand below the value, except when no component of the condensing stream is lighter than any component of the boiling stream and both streams stay between boiling liquid and saturated vapour.

**Example.** For 100 kmol/h of benzene, toluene, p-xylene and o-xylene (55/15/15/15), fed as boiling liquid, the minimum is about 251 kmol/h of vapour at the printed volatilities. Weighting by each component's latent heat gives 2.4 MW. The best sequence of simple columns with sharp splits and boiling-liquid feeds needs 346 kmol/h. A published comparison gives 284 for a thermally coupled sequence and 248 for the minimum, so further rearrangement can save at most about 13 % of the 284. The gap between 248 and 251 is consistent with rounded volatilities. A published scheme with internal heat exchange reaches 208. This does not contradict the bound: its exchange is not of the excepted kind, because the condensing stream (p-xylene) is lighter than one component of the boiling stream (o-xylene).

**Main risks.** Four close earlier papers could not be opened (Fidkowski and Krolikowski 1987, Fidkowski and Agrawal 2001, Drake and Manousiouthakis 2002, Takase and Hasebe 2018). One of them may contain the same bound. The last step of the sharpness proof (finite sections) has been checked by reading only.

**Review.** A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.

**Run.** `python -B verify.py` (NumPy, about 20 seconds) should exit with 0. `python -B verify.py --plant peak` states the bound wrongly on purpose and must exit with 1; `high` and `low` shift it by 1 % and must also fail.
