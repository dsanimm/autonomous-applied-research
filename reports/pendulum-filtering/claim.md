# Distinguishing jumps from measurement spikes

The filter asks whether the next reading repeats the signed surprise in the current reading. On six recorded pendulum windows with injected faults it reduced mean position RMSE by 34.35% versus a lag-matched Huber filter. The paired row interval was 26.47% to 41.36%. Only the point estimate cleared 30%.

Dropping any winning position-step scenario takes the gain below 30%. Spikes alone favored Huber. The rule accepted all 360 equal-pair starts and scored none of 120 velocity onsets. Clean error rose 4.86% versus the lagged Kalman smoother. This tests a scalar ratio only.

The [manuscript](paper.tex) defines the methods, inputs, metrics, comparators and exclusions. See the [review summary](outside_check.md) for qualifications. The score file contains position RMSE per recording, seed and scenario. Compare EP_Lag1_RTS with Huber_Lag1 over all fault rows. Compare clean rows separately with KF_Lag1.
