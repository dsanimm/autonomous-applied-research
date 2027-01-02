# Head after a valve closure in lossless pipes in series

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

When a valve shuts, the head jumps by the Joukowsky amount J. If the pipe changes diameter or material further along, echoes can add up to more than J. `paper.tex` asks how much more, in the standard linear theory without friction or cavitation.

What is proved there:

- **Any pipe network, gradual closure.** If all outlet flows fall linearly to zero over a time Tc, no longer than one echo time of the pipe considered, the head change in that pipe has a simple upper bound that holds for all time. It comes from conservation of wave energy and may already be known.
- **Pipes in series.** The valve head after the closure is at most J times an explicit series that grows like (2/pi) ln(1/Tc) as the closure gets faster.
- **Two different pipes in series.** That value is the exact supremum for all but countably many ratios of the two travel times. After an instant closure the head is then unbounded over time. If the travel times have a rational ratio it stays bounded.

The unbounded growth is very slow and would be stopped by friction, so it is not a practical danger by itself. The practical point is that the largest head can come several wave periods after the closure. In the worked example (DN200 fed by DN400, 1 m/s, closure in 0.2 s, friction factor 0.02) Joukowsky gives 122 m and the computed peak is 201 m, in the fourth period. Closing over 1.18 s limits the lossless head to 133 m.

That a lossless linear system with infinitely many incommensurable frequencies can have an unbounded solution has been known since Gromova and Zverkin (1968), for a different equation. The two-pipe statement was not found in a limited search.

Not settled: which travel-time ratios are exceptional, three or more pipes (only an upper bound), and any proof with friction. Karney's 1990 energy paper (abstract only) and the classic water-hammer books were not read.

Files: `python -B verify.py` checks the statements numerically in about a minute and exits 0. `python -B verify.py --plant energy` (or `sup`, `slope`, `coef`) alters one statement and exits 1. `python -B example.py` reproduces the worked example. `downloads/` and `downloads_ref/` hold the papers that were read. `referee_check.py` is a later check by another session of the same AI model family.
