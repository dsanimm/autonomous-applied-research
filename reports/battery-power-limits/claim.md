# How far the simplest battery model overstates arbitrage profit

**Model.** Price-taking battery, known prices, charging and discharging losses proportional to power, no self-discharge, no wear or switching costs, net energy paid per step. With self-discharge this bound can fail. The outside check gives a two-step example. Assume 0<η<1, positive capacity and positive grid-side limits C and D. Zero capacity breaks switchability. The "separate-limit" linear model allows both at once, each up to its own limit. "Shared-limit" requires c/C + d/D ≤ 1.

**Claim (proved).**
1. For every price sequence, step length, energy capacity and starting charge (free end, or end = start), separate-limit profit is at most 1 + min(θ, 1/θ) times shared-limit profit, θ = ηC/D. With equal limits this is 1+η; the maximum, 2, occurs at θ = 1. A constant negative price with end = start attains it at every horizon. For fixed efficiency and equal limits P the ratio tends to 1+η as PT/S grows without bound, even within one long step.
2. Shared-limit profit is exactly achievable if the battery may switch mode within a step.
3. If it must hold one mode per step, the factor in 1 can be exceeded, without limit for small batteries. Starting empty with a free end and equal steps, one-mode profit is at least (1−3q) times shared-limit profit, where q<1/3 is one full charge step plus one full discharge step, as a fraction of capacity. The coefficient gives no positive guarantee for a four-hour battery with hourly steps.

**Closest work.** Exactness conditions (arXiv 2508.12999), stronger cuts with measured gaps (2506.21470), state-of-charge error bounds (2103.07846). A formulation paper (2411.17484) notes that within-step switching "might" make the shared model executable, though not when the battery is full. I found no worst-case profit ratio, but read 2506.21470 and 2411.17484 in part and only keyword-searched the other two.
