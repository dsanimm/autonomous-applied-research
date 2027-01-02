# Written before any held-out month was queried

Pilot (opened): November 2025. Held out: December 2025 to November 2026 (12 months), dataset revision f0155301c835a800034d42d1c61c655f61ef059d. The files are being downloaded while this is written; only file sizes are seen.

Population: ICE, IC, EC, ECE at stations in Germany. Planned arrivals only; additional stops and replacement trains excluded. Late = 6 minutes or more in the whole-minute feed. Code: build.py, analyse.py (frozen as used for pilot.json).

Definitions
- P0 = punctual arrivals / arrivals that took place. P1 = punctual arrivals / planned arrivals. Gap = P0 - P1.
- Tail cut: every planned stop after the last served one is cancelled and no extra stop was served later.
- Delay before the cut = delay at the last served stop.
- Gain from tail cuts of trains >= D minutes late = P0 minus the punctuality had the cut stops been run, with their punctual share taken from trains with the same delay and the same planned time ahead that did continue. "gain_max" sets that share to zero.
- Risk ratio = Mantel-Haenszel ratio of "this is the last served stop", >= 60 minutes late against < 6 minutes late, strata station x hour x month; second version station x date. Day bootstrap.

Pilot: P0 51.9 (published 54.5; 55.6 if 6 minutes counts as punctual), gap 2.34 points, risk ratio 16.4, tail cuts of >= 60 min late trains 7.1% of cancelled arrivals, gain 0.17 points; >= 6 min late: 18.2%, gain 0.38.

Predictions for the 12 held-out months
1. Apparatus: in each month P0 is within 3.5 points of the published figure, and the correlation over the 12 months is at least 0.90.
2. Risk ratio >= 5 pooled with the lower 95% limit above 4, in both versions, and >= 3 in every month.
3. Pooled gap between 1.5 and 4.0 points.
4. Against the hoped-for result: tail cuts of trains >= 60 min late are under 15% of cancelled arrivals, and tail cuts of trains >= 6 min late under 35%, pooled and in at least 11 of 12 months.
5. Pooled gain from cutting trains >= 60 min late between 0.05 and 0.40 points, and no month above 0.60. Pooled gain for >= 6 min late under 0.80 points.
6. Generous knock-on ceiling (also counting return runs that start mid-route where a >= 60 min late train was just cut, all their stops taken as late): pooled under 1.0 point.

Addendum, still before any held-out month was queried (notice.py; the change file of November 2026 is the held-out month for this part only; November 2025 was the pilot)
7. Of tail cuts of trains >= 60 min late at the last served stop, at least 80% were entered (cancellation time in the feed) after the run's planned first departure in Germany (pilot 92%), and of those at least 55% were already >= 30 min late at the last stop reached when the cut was entered (pilot 70%).
