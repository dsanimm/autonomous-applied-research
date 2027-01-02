# A Newton step for l_p fitting that can circle for ever

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

To fit data by minimising a sum of p-th powers of the errors (p above 2), a common method solves a weighted least squares problem and moves the fraction 1/(p-1) of the way to its solution. This is Newton's method with full steps. A later paper reports that it was proved in 1972 to converge for every problem.

What is shown here:

- For p = 4 there is an explicit problem with 6 unknowns and 49 terms on which the method goes round 7 points for ever. All starts close enough to the cycle are drawn into it. The error there is 48% above the best possible one.
- Small changes of the data do not remove the cycle, and there are problems where starting from the ordinary least squares fit leads into one.
- For p = 4 no cycle is shorter than 7 steps. For p = 3 the shortest has 6 steps.
- The iterates never run off to infinity (unless a matrix becomes singular), and with one unknown the method always converges.
- Halving the step until the error goes down gives convergence from every start, again if no matrix is singular.

How much it matters: little in ordinary use at p = 4. None of 2000 random fits failed, and the cycle catches only very close starts. At p = 20 a filter design took 148 full steps against 30 with step halving, with the same final result.

What is not settled: the 1972 paper (Kahng, Math. Comp. 26) and a 1971 paper by Fletcher, Grant and Hebden could not be opened. The 1972 theorem may have conditions that the later report leaves out. The abstract of the 1971 paper says that a slight modification is shown to ensure convergence, so its authors may already have known that the plain step is not safe.

Files: `paper.tex`, `verify.py` with `cert.json` (exact checks, about 15 seconds, needs NumPy). `python -B verify.py --plant` changes one weight by 0.1% and must fail.
