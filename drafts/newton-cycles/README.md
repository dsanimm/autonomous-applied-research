# A Newton step for l_p fitting that can circle for ever

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

To fit data by minimising a sum of p-th powers of the errors (p above 2), a common method solves a weighted least squares problem and moves the fraction 1/(p-1) of the way to its solution. This is Newton's method with full steps. A later paper reports that it was proved in 1972 to converge for every problem.

What is shown here:

- For p = 4 there is an explicit problem with 6 unknowns and 49 terms on which the method goes round 7 points for ever. All starts close enough to the cycle are drawn into it. The error there is 48% above the best possible one.
- Small changes of the data do not remove the cycle, and there are problems where starting from the ordinary least squares fit leads into one.
- For p = 4 no cycle is shorter than 7 steps. For p = 3 the shortest has 6 steps.
- The iterates never run off to infinity (unless a matrix becomes singular), and with one unknown the method always converges.
- Step halving repairs the method: try the full step, and halve it until the error falls by at least a small fixed fraction (0.0001) of what the slope predicts. This gives convergence from every start, again if no matrix is singular. A bare "the error went down" test is not what was proved.

How much it matters: no failure was seen in 2000 random fits at p = 4. On the example itself, 94, 37, 3 and 0 of 100 random starts ended on the cycle at distance scales 0.001, 0.003, 0.01 and 0.03. These samples do not say how often failures occur in general. At p = 20 one filter design took 148 full steps against 30 with step halving, with the same final result; on the way the error of the full steps rose to 632 times its starting value.

What is not settled: the 1972 paper (Kahng, Math. Comp. 26) and a 1971 paper by Fletcher, Grant and Hebden could not be opened. The 1972 theorem may have conditions that the later report leaves out. The abstract of the 1971 paper says that a slight modification is shown to ensure convergence, so its authors may already have known that the plain step is not safe.

A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.

Files: `paper.tex`, `verify.py` with `cert.json` (exact checks, about 15 seconds, needs NumPy). `python -B verify.py --plant` changes one weight by 0.1% and must fail.
