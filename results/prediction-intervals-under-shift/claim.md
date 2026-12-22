Prediction intervals calibrated on n labelled source rows are often used on target rows with a different input mix. The standard weighted method then sometimes returns infinite intervals.

**Setting.** Independent rows; real-valued labels, same law given inputs. w is the known target/source density ratio; α the allowed target miss rate.

**Known.** V = E[largest w among n+1 source rows]/(n+1), plus target mass outside the source, is the chance that a target row outranks all n source rows in w (Hoeffding 1951, rank formula). With weighted exchangeability (Tibshirani et al. 2019), some finite rule never misses more than V.

**Claimed.**
1. With no known limit on label scale, no always-finite rule guarantees less than V. So finite sets are possible iff V ≤ α. The proof extends an unseen-group argument (Bhattacharyya and Barber, Prop. A.1).
2. If error sizes at all inputs lie stochastically between one unknown law and k times it, k finite and known, V becomes 1/(n+1) under any shift.

**Numbers.** Five public datasets, 30 imposed shifts, α = 0.1 or 0.05. Minimum n for finite sets:
- no scale limit: 43–5122;
- known k: 9 or 19. With estimated k, coverage reached 1−α in 25 of 30 settings, at 1.3–11.6 times the shortest constant width. Five wine settings failed; the worst covered 78%, not 90%.

**Limits.** Part 1 is worst-case, and irrelevant when label bounds are known (two of these datasets). k cannot be checked where labels are missing. A possibly overlapping theorem (SSRN 6868419) was not accessible.
