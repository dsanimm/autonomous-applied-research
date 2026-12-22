> **What this is.** The report of GPT-6.2 Sol, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee report on Wikipedia editing after datacentre switchovers

**Overall verdict — GAP (can fix).** The first ten minutes show a reproducible net deficit in saved revisions and account-minute activity relative to matched weeks. The data cannot establish whether a blocked edit was later saved, whether the write stop itself caused the deficit, or whether every event lacked a short burst. The shortened version of the headline that holds is:

> Across 15 announced Wikimedia datacentre switchovers in 2018–2026, account-minute activity without a dump bot marker was about 14% below the matched baseline over the first ten minutes after edits resumed on English Wikipedia and about 20% below on five other Wikipedias pooled. Each of the 15 date totals was below baseline in each group under the main specification. Raw counts also fell on average.

## 1. Independent recomputation — HOLDS for the ten-minute pattern

I wrote and ran `independent.py` before reading the authors’ code. That first pass used a common ±1/2-week control set, earlier activity from −60 to −10 minutes relative to the scheduled hour, and event-cluster errors. Its pooled account-minute changes were −14.34% (SE 1.61) and −19.12% (SE 2.37), with 15/15 and 14/15 negative. First-pass output

The independent reconciliation in `audit_analysis.py` uses the disclosed implementation details. For each date, the stop runs between the last and first saved revisions around the longest English Wikipedia gap. I count the reopening second in the post window and exclude both observed endpoint seconds from the missing window. I align 60-second bins to reopening, retain one revision per editor key per bin, and pool by summing observations and baselines. Controls are the same UTC windows in up to three adjacent weeks on either side for English and up to two for the five other wikis on the 15 short dates. Each wiki/date control mean is scaled by its event-day activity divided by control-day mean activity from 70 to 30 minutes before the **scheduled** hour. Editor keys are local to each file. Counts include all namespaces and both registered and unregistered editor keys. [Detailed results](results.txt)

| Group and measure | Observed | Matched baseline | Change | Placebo SE, pp | Date-cluster SE, pp | Dates below | Net excess / expected missing |
|---|---:|---:|---:|---:|---:|---:|---:|
| English, account-minutes | 11,879 | 13,851.6 | −14.24% | 1.81 | 1.58 | 15/15 | −0.573 |
| Five, account-minutes | 9,103 | 11,321.8 | −19.60% | 2.58 | 2.42 | 15/15 | −0.771 |
| English, raw revisions | 14,786 | 17,128.6 | −13.68% | 3.24 | 3.51 | 13/15 | −0.528 |
| Five, raw revisions | 10,507 | 13,281.2 | −20.89% | 3.32 | 2.62 | 15/15 | −0.820 |

The account-minute missing denominators are 3,445.2 and 2,879.3. For the two account-minute fractions the published placebo SEs reproduce at 0.083 and 0.114, which round to **0.08 and 0.11** at two decimal places. The claim’s pooled-five percentage is 19.5% versus 19.6% on the short dates. The independently recomputed date-cluster SEs for the two fractions are 0.093 and 0.131. Section 4 explains the placebo calculation issue.

## 2. Public source and dates — GAP (can fix the duration wording)

I queried anonymous **Allrevisions** for four short windows and reread three corresponding windows from the versioned November 2026 history dump. The reread reused the supplied decoder for the compressed blocks with bounded range requests. All three dump checks matched the timestamp distribution and the anonymized grouping of timestamps with bot markers. The API matched every French revision and missed only archived revisions in the two event windows that also had a dump reread. On the English control date it returned 362 against 380, with no API-only timestamps. The API spot-check does not validate historical bot status. API check and counts · History-dump check and URLs · [MediaWiki dump schema](https://wikitech.wikimedia.org/wiki/Analytics/Data_Lake/Edits/MediaWiki_history_dumps)

| Wiki / date | UTC interval, end exclusive | Live API | Stored | Public dump | Stored / dump bot marked |
|---|---|---:|---:|---:|---:|
| English 2024-03-20 | 14:17–14:20 | 166 | 174 | 174 | 6 / 6 |
| English 2024-03-27, control | 14:17–14:20 | 362 | 380 | — | — |
| German 2025-09-24 | 15:02–15:07 | 46 | 49 | 49 | 1 / 1 |
| French 2026-03-25 | 15:00–15:05 | 70 | 70 | 70 | 8 / 8 |

The table gives the timestamps of the two English revisions bracketing the observed gap and the event-specific ten-minute deviations from baseline. AM denotes account-minutes. The operations clock measures stages of configuration rollout and checks. Some English revisions are already saved by the logged end. All dates matched Wikimedia’s schedule or operations records, including October 2026 after cancellation of the September plan. [Wikitech switchover record](https://wikitech.wikimedia.org/wiki/Switch_Datacenter) · [September 2026 cancellation](https://phabricator.wikimedia.org/T433364) · [October 2026 switchover](https://phabricator.wikimedia.org/T439674) · [October 2026 server admin log](https://sal.toolforge.org/production?d=2026-10-28&q=read-only)

| Date | English gap endpoints (UTC) | Gap (s) | Wikimedia operational duration | English AM | Five AM | English raw | Five raw |
|---|---|---:|---|---:|---:|---:|---:|
| 2018-09-12 | 14:44:33–14:51:51 | 438 | 7:34 | -11.9% | -17.0% | -24.1% | -16.0% |
| 2018-10-10 | 14:13:53–14:18:21 | 268 | 4:41 | -24.4% | -31.5% | -38.0% | -35.4% |
| 2020-09-01 | 14:02:11–14:04:29 | 138 | 2:49 in incident report | -17.6% | -25.8% | -20.0% | -27.0% |
| 2020-10-27 | 14:02:00–14:03:36 | 96 | Under 2:00 in recording | -15.4% | -14.6% | -21.1% | -15.7% |
| 2021-06-29 | 14:21:34–14:23:13 | 99 | 1:57 | -6.0% | -27.4% | -0.1% | -33.8% |
| 2021-09-14 | 14:43:59–14:45:42 | 103 | 2:42 | -16.1% | -1.1% | -18.1% | -3.0% |
| 2023-03-01 | 14:00:27–14:02:02 | 95 | 1:59 | -9.1% | -6.9% | -13.3% | -7.7% |
| 2023-04-26 | 14:00:18–14:02:47 | 149 | 3:01 | -10.4% | -25.4% | -10.1% | -25.5% |
| 2023-09-20 | 14:00:44–14:02:38 | 114 | 2:22 | -13.9% | -18.4% | -6.2% | -15.7% |
| 2024-03-20 | 14:15:37–14:18:20 | 163 | 3:08 | -8.6% | -32.0% | -16.4% | -31.3% |
| 2024-09-25 | 14:59:00–15:01:27 | 147 | 2:46 | -24.6% | -22.8% | -26.4% | -22.7% |
| 2025-03-19 | 14:15:41–14:17:47 | 126 | 2:24 | -12.8% | -23.9% | -7.6% | -26.0% |
| 2025-09-24 | 15:02:52–15:04:59 | 127 | 2:41 | -5.9% | -5.4% | +3.6% | -5.3% |
| 2026-03-25 | 15:00:37–15:02:43 | 126 | 2:29 | -23.3% | -16.5% | +16.7% | -15.4% |
| 2026-10-28 | 15:02:47–15:05:24 | 157 | 2:50 | -12.8% | -18.5% | -18.0% | -24.4% |

The observed range is **95–438 seconds (1:35–7:18)**. Wikimedia's longest reported operational duration here was **7:34**. The 2020-09-01 admin-log end marker is from a later successful verification after editing had already resumed. The 2020-10-27 recording shows the editing stream back within seconds of reopening, while the admin log’s end marker is many minutes later than the visible resume. Use the gap range explicitly, and identify Wikimedia’s clock separately. The two longer 2017 set-B events had gaps of 941 and 753 seconds versus reported durations of about 17 and 13 minutes. The English development files also contain gaps of 2,750 and 1,160 seconds on April 19 and 21, 2016. [September 2020 incident timeline](https://wikitech.wikimedia.org/wiki/Incident_documentation/2020-09-01_data-center-switchover#MediaWiki:_2020-09-01) · [October 2020 recording](https://commons.wikimedia.org/wiki/File:2020-10-27_Datacenter_switchback.webm) · [September 2023 report](https://phabricator.wikimedia.org/T345263) · [March 2026 report](https://phabricator.wikimedia.org/T413974)

## 3. Immediate surge — GAP (can fix the headline; individual blocked edits are unobservable)

The table gives percentage deviation from baseline and pointwise date-cluster SE in percentage points, aligned to the first returning English revision. The 10/20/30/60-second windows are cumulative. Other rows are disjoint 60-second bins. All pooled estimates are negative at this alignment. Raw English minutes 8–10 have two-sided 95% intervals including zero using a t critical value with 14 degrees of freedom. These windows and their errors are exploratory and overlap.

| Window | English account-minutes | Five account-minutes | English raw | Five raw |
|---|---:|---:|---:|---:|
| First 10 s | −29.3 ± 8.0 | −45.9 ± 6.3 | −31.6 ± 8.3 | −47.1 ± 6.1 |
| First 20 s | −24.3 ± 4.4 | −36.8 ± 4.3 | −27.8 ± 5.4 | −40.3 ± 4.1 |
| First 30 s | −18.4 ± 3.2 | −29.7 ± 4.3 | −23.3 ± 3.7 | −34.2 ± 4.0 |
| First 60 s / minute 1 | −15.4 ± 2.3 | −25.0 ± 4.5 | −21.1 ± 3.4 | −29.9 ± 4.3 |
| Minute 2 | −12.2 ± 2.8 | −21.4 ± 3.4 | −13.8 ± 4.1 | −22.1 ± 3.9 |
| Minute 3 | −21.2 ± 3.0 | −20.6 ± 3.1 | −21.6 ± 4.4 | −21.4 ± 3.5 |
| Minute 4 | −12.3 ± 3.4 | −20.7 ± 2.6 | −14.2 ± 4.3 | −21.2 ± 3.0 |
| Minute 5 | −13.2 ± 3.4 | −21.4 ± 2.6 | −12.7 ± 3.7 | −21.3 ± 3.0 |
| Minute 6 | −19.1 ± 2.0 | −19.1 ± 2.8 | −18.9 ± 5.5 | −20.6 ± 3.1 |
| Minute 7 | −13.6 ± 2.7 | −18.6 ± 4.1 | −10.7 ± 5.2 | −21.0 ± 4.2 |
| Minute 8 | −14.5 ± 2.7 | −16.3 ± 3.6 | −10.1 ± 5.5 | −18.4 ± 4.1 |
| Minute 9 | −10.8 ± 4.1 | −16.7 ± 3.6 | −7.5 ± 6.3 | −16.9 ± 3.4 |
| Minute 10 | −10.2 ± 1.7 | −16.1 ± 2.6 | −6.3 ± 4.0 | −15.9 ± 3.1 |

The first ten seconds contained 184 English and 116 pooled-five account-minutes versus 260.2 and 214.6 expected. Individual dates exceed baseline even at this scale (3/15 English, 1/15 pooled-five for account-minutes), and some English raw ten-minute totals exceed baseline. An account-minute deficit can coexist with delayed resaves if other editing falls. The common English anchor also includes seconds before edits resume on several other wikis. With each wiki’s own first returning revision, the pooled-five first ten seconds are −10.1% (SE 6.2), and the ten-minute estimate is −18.7% (SE 2.4). A first-revision anchor conditions on a success and can inflate that bin for sparse streams. Operational markers give another sensitivity below. The evidence supports a negative pooled ten-minute estimate, including when starting the scoring window 30 seconds later, and no positive pooled point estimate in the displayed English-anchor windows. A universal no-surge claim is unsupported.

## 4. Comparison and standard errors — GAP (can fix the inference and wording)

The comparison measures the combined switchover experience against nearby ordinary weeks. A causal effect of being blocked, separated from anticipation and operational changes, cannot be estimated from these files.

| Account-minute sensitivity | English change ± date SE | Five change ± date SE |
|---|---:|---:|
| Main schedule-based pre-banner scaling | −14.2 ± 1.6 pp | −19.6 ± 2.4 pp |
| Scale on 30 minutes before the last pre-gap edit | −12.2 ± 2.3 pp | −18.1 ± 2.0 pp |
| No scaling | −13.5 ± 1.8 pp | −20.9 ± 2.2 pp |
| Only ±1 week | −12.7 ± 1.9 pp | −19.2 ± 2.2 pp |
| Only ±2 weeks | −15.8 ± 1.4 pp | −20.3 ± 3.0 pp |
| Exclude keys with ≥10 revisions during the 40-minute pre-banner interval on each date | −13.4 ± 1.5 pp | −18.9 ± 2.4 pp |
| Omit 2026-10-21 as a control | −14.2 ± 1.6 pp | −19.7 ± 2.4 pp |
| Begin the ten-minute window 30 seconds later | −13.9 ± 1.8 pp | −18.4 ± 2.5 pp |
| Use each wiki’s own longest gap and reopening | −14.2 ± 1.6 pp | −18.7 ± 2.4 pp |
| Anchor to the first whole second after the server-log end, excluding both discrepant 2020 dates | −13.7 ± 1.8 pp | −18.6 ± 2.8 pp |

Omitting minute one while keeping the original end gives −14.1% and −19.0% for account-minutes, and −12.9% and −19.9% for raw revisions. On the 13 dates in the last row, first-ten-second account-minute changes were −13.1 ± 6.0 pp and −25.5 ± 8.7 pp. Raw changes in those seconds were −20.3 ± 6.3 pp and −31.2 ± 7.3 pp. The original first-ten-second magnitudes depend substantially on alignment. The September 2023 log has two end messages. I used the earlier one, which agrees with the operations recap. The ten-minute deficit persists even when the 2020 dates are included with their much later log markers. [Server admin log search](https://sal.toolforge.org/production?d=2023-09-20&q=read-only) · [September 2023 recap](https://phabricator.wikimedia.org/T345263)

- **Choice of baseline.** Scaling assumes that the early event/control activity ratio would persist. Different weeks can have news shocks, holidays, seasonal change, and interruptions. The nearest- and farther-week checks retain the deficit, but the 15/15 sign count is specification-dependent. October 21, 2026 had emergency maintenance, with Wikimedia publicly acknowledging wiki outages at 15:52 UTC, later than this control’s assigned ten-minute window. Excluding the whole day changes little. [Wikimedia October 21 announcement](https://diff.wikimedia.org/2026/10/21/impact-of-php-vulnerabilities-on-wikimedia-tools-and-services/)
- **Banner and switchover effects.** On the event day, account-minutes from the scheduled banner time to the stop are already −2.7 ± 1.3 pp and −2.2 ± 1.3 pp. In the ten minutes immediately before the gap they are −3.6 ± 1.9 pp and −4.9 ± 2.4 pp. Exposure timing varied with caches and the schedule. The October 2026 campaign’s nominal end was two minutes after the scheduled hour, before this event’s observed gap even began. Advance warnings, changes in user plans, post-switch latency and interrupted sessions all remain plausible. The September 2020 incident documents inconsistent banner loading and elevated appserver latency. [October 2026 banner plan](https://phabricator.wikimedia.org/T439703) · [September 2020 incident](https://wikitech.wikimedia.org/wiki/Incident_documentation/2020-09-01_data-center-switchover#MediaWiki:_2020-09-01)
- **Time of day.** Exact UTC matching controls the usual clock pattern within date. It does not ensure the same local clock time around daylight-saving transitions. At scheduled 14:00 UTC (11 dates), the deficits are −13.3 ± 1.5 and −20.7 ± 2.9 pp. At 15:00 (four dates), they are −16.8 ± 4.5 and −16.0 ± 3.9 pp. The data give little leverage about other time bands or unannounced outages.
- **Gap definition.** A realized longest gap is selected using the outcome. Conditioning on its first edit and using fixed-clock controls without the same selection alters inference at second-scale horizons. The public records distinguish administrative switches, individual server readiness and observed activity. The five-wiki first-return offsets range from −3 to +22 seconds relative to English. A documented switch can yield saved test edits before the operational end. The official-log and within-wiki alternatives address timing sensitivity, with the remaining ambiguity described in section 2.
- **Bot status and account identity.** The dump marks historical or current bot name/group classifications. High-frequency tools and automation can appear among unmarked accounts. The ≥10 pre-period filter is a sensitivity check and can also exclude humans. Activity capping changes the estimand and reduces the influence of one high-frequency editor. It does not identify people. Anonymous IPs, temporary accounts and user keys with redacted identifiers affect the distinct-key proxy. The flagged-bot account-minute estimates are −10.7 ± 5.9 pp and −3.6 ± 5.6 pp.
- **One set of dates.** The authors’ program correctly sums wiki contributions for the same date and control offset before squaring placebo errors. Treating wikis as independent would give 2.23 pp for the pooled-five account-minute SE versus the reported 2.58 pp. The date-cluster ratio influence SE is 2.42 pp, and the English equivalent is 1.58 pp. These use 15 date clusters and allow all within-date dependence. Time patterns can still correlate dates that have overlapping controls. Treat the SEs as approximate. The five-wiki result is a holdout in editions on a substantially shared set of interventions.

**Ratio SE correction.** Let R be excess observed activity after the stop, M the estimated missing activity during it, and r = R/M. A placebo's linearized residual is R − rM when its M is defined as baseline minus observed, as in the implementation. The authors use R + rM. The reported values reproduce under that formula. Using the corrected sign and the leave-one-out variance factor 1 − 1/n² under equal-variance independent control dates gives 0.065 and 0.089 for the short account-minute ratios. Across-date ratio influence SEs are 0.093 and 0.131. The percentage placebo SE also holds the event baseline denominator fixed. For main inference use the date-cluster ratio SEs and a small-sample t interval, and state the assumptions. The main ten-minute deficit survives these choices. [All specifications and SEs](results.txt)

## 5. Original test, amendment and chronology — GAP (can fix the reporting; blindness cannot be proved from these files)

| Evaluation | Dates | Measure | Ten-minute change ± placebo SE | Share ± reported-style SE | Below | Decision |
|---|---:|---|---:|---:|---:|---|
| Set A | 4 | Raw | −1.0 ± 9.8 pp | −0.044 ± 0.438 | 2/4 | P1, P2 and P3 fail |
| Set A, developed on the same outcomes | 4 | Account-minutes | −13.7 ± 2.7 pp | −0.614 ± 0.133 | 4/4 | Descriptive |
| Set B, implemented controls | 17 | Raw | −20.4 ± 3.1 pp | −0.509 ± 0.088 | 17/17 | P1, P2 and P3 pass on B |
| Set B, implemented controls | 17 | Account-minutes | −19.5 ± 2.4 pp | −0.480 ± 0.065 | 17/17 | Q1, Q2 and Q3 pass |
| Set B, strict ±1/2 weeks | 17 | Raw | −20.6 ± 3.2 pp | −0.514 ± 0.092 | 17/17 | Same conclusion |
| Set B, strict ±1/2 weeks | 17 | Account-minutes | −19.7 ± 2.4 pp | −0.485 ± 0.065 | 17/17 | Same conclusion |

For raw set A the upper limit r + 1.96 SE is +0.815. Previously active keys rose 3.1% and other keys fell 6.6%, so P3 also fails on the point estimates. In implemented B the prior-active and other cohorts changed by −24.8% and −15.2% on raw revisions, and −24.0% and −14.7% on account-minutes. The prior-active deficit passes the specified upper-limit test. The original joint held-out success criterion required P1 on **both** sets, so it failed. The text discloses a failure and the post-result change, but it should also give the failed raw A estimate and state explicitly that rescoring A was exploratory. The dominant unmarked English key in March 2026 made 3,567 revisions in the hour after the gap, including 548 of 1,366 in the first ten minutes. This is an observed contributor to raw-count sensitivity. Its human or automated status is unknown.

The amended held-out test includes two 2017 dates. The 15-short-stop headline is a subset. The scoring code uses any available ±3-week files, and overlapping April/May 2017 downloads make some third-week controls available despite the original B ±1/2-week wording. Strict enforcement changes the B estimates slightly without changing the conclusions. The original two-sided normal-style cutoff and the date-cluster alternatives agree on the pass/fail decisions above.

All manifest hashes match. The supplied modification times put the original preregistration at 09:03:55 UTC, the first set-A file at 09:04:06 and its latest file at 09:06:08. The new scoring script dates to 09:07:06 and the amendment to 09:07:08. Twenty-two German files already had modification times before the amendment, the earliest at 09:06:13. The B score text is timestamped 09:23:31. These facts are consistent with the authors’ account of ongoing B downloads and later scoring. The checkout is untracked in the parent repository, and the supplied hashes, local times and download logs do not establish an external timestamp or the first data access. The language should say “the amendment records that B had not been scored,” and release a timestamped registration and an actual access record if available. This packet supports the stated order as plausible, with held-out status conditional on the authors’ disclosure. [Preregistration](prereg.md) · [Amendment](prereg_amendment.md) · Download log

## 6. The one-resave benchmark — GAP (can fix the unit and interpretation)

Take each control window spanning an event’s gap. Let D be its number of distinct unmarked editor keys and E its raw revision count. If those keys represent the editors who would have attempted revisions during the switch, then one recovered raw revision per key would recover D/E of the expected raw volume. Using unscaled controls gives **0.640 English** and **0.688 pooled-five**. With the raw estimator’s pre-scaling the corresponding ratios are **0.638** and **0.692**, or **0.661 for all six by summing the scaled distinct-key and revision expectations**. Thus “about 0.65” is a reasonable raw-count benchmark, especially as a rough pooled value. Comparable denominators matter. With the account-minute estimator’s scaling and its missing account-minute denominator, the corresponding bookkeeping ratio is about **0.826 English** and **0.825 pooled-five**, assuming each resave adds a new counted bin. A resave may land in a bin already occupied by that editor, so even this is conditional. No records identify would-be editors, unsuccessful attempts, re-saved content or cross-wiki duplicates. “Would have returned” should be replaced with an explicitly hypothetical benchmark.

## 7. Prior work through 22 December 2026 — GAP (can fix the priority statement)

I searched web and scholarly indexes for Wikimedia switchovers and editing activity after read-only, and for posting, traffic and transaction recovery after short platform outages. I found public direct observations of Wikimedia recovery and quantitative adjacent work, but no close publication estimating a matched-baseline Wikipedia revision or account-minute deficit across repeated minutes-long write stops.

- **Direct Wikimedia evidence.** The September 2020 postmortem reports a small post-switch MySQL-traffic bump and explicitly suggests retries as one possible cause. It does not establish that the bump was saved edits. The October 2020 engineer’s recording follows the live edit stream and records a first arriving edit about nine seconds after the read-write config change, with the stream described as back to its usual rate about ten seconds later. It supplies a direct, timestamped qualitative recovery observation without a matched control or editor-level classification. A 2025 Wikimedia article republishes the recording and describes the audible edit stream. This is closer prior work than the Chile paper. [September 2020 postmortem](https://wikitech.wikimedia.org/wiki/Incident_documentation/2020-09-01_data-center-switchover#MediaWiki:_2020-09-01) · [October 2020 recording and timed annotations](https://commons.wikimedia.org/wiki/File:2020-10-27_Datacenter_switchback.webm) · [2025 Wikimedia article](https://diff.wikimedia.org/2025/03/12/hear-that-the-wikis-go-silent-twice-a-year/)
- **Other Wikimedia activity measurements.** The February 2023 read-only incident report estimates 10–20 editing errors per minute, about 1–2% of total edits, and discusses ongoing mobile problems. Geiger and Halfaker’s *When the Levee Breaks* studies compensating Wikipedia quality-control activity during days-to-weeks of ClueBot NG downtime. The interruption and measured outcome differ from the present setting. [Wikimedia incident report](https://wikitech.wikimedia.org/wiki/Incidents/2023-02-22_read_only) · [Geiger and Halfaker](https://csuned.github.io/cluebot.pdf)
- **Analogous short outages.** Chartbeat uses minute-scale traffic observations during a roughly 30-minute Facebook outage and describes publisher traffic returning to normal after Facebook came back. GoSquared examines worldwide referral and traffic activity around a separate roughly hour-long Facebook/Instagram outage. These are measurements of user activity around short online outages. The outcomes are downstream traffic and consumption. [Chartbeat study](https://chartbeat.com/resources/research/facebook-traffic/) · [GoSquared analysis](https://www.gosquared.com/blog/impact-facebook-downtime-global-traffic)
- **Transactions.** Gonzales, Ito and Reguant’s *Zero Energy Day* estimates that almost half the transaction decline on Chile’s February 25, 2025 blackout day was recovered in the following four days. The working paper was published in 2026. “Day-long blackout” should be “blackout day” given heterogeneous outage durations across locations and an outcome measured over the day. [Central Bank of Chile working paper](https://www.bcentral.cl/documents/33528/133326/Documento%2Bde%2BTrabajo%2B1078.pdf/2a2624e3-0686-1217-58c3-7cfbccfac82c?t=1775146434799) · [NBER version](https://www.nber.org/papers/w35066)

## 8. Claim text sentence by sentence — GAP (can fix)

The table follows the order of the 16 sentences or sentence fragments in the claim. [Original claim](claim.md)

| # | Sentence or identifying fragment | Judgment |
|---|---|---|
| 1 | When Wikimedia stops all editing for 1.5–7 minutes … blocked edits do not return as a surge. | **Unsupported.** Blocked edits are unobserved, the longest English gap is 7:18 and the recorded operation 7:34. Replace with the bounded net-activity comparison. |
| 2 | Editing by accounts not flagged as bots … resumes below normal and stays low for at least 10 minutes. | **True for the pooled point estimates at the specified bins and alignment.** Qualify by metric, sampling uncertainty, anchor and date aggregation. A universal reading is unsupported. |
| 3 | Six large Wikipedias … 15 switchovers … 14:00–15:00 UTC, with warning banners. | **True.** The UTC times are the scheduled hours. Actual gaps can occur later or slightly before the hour. Announcements and banner plans are documented, with delivery timing variable. |
| 4 | Small wikis were not tested and bot results are inconclusive. | **True.** Flagged-bot ten-minute account-minute estimates are uncertain, and small wikis are outside the sample. |
| 5 | The data cannot say whether editors leave, the banner lingers, or the site is slow. | **True.** The revision files omit attempts, exposure and latency. An operational postmortem independently documents latency in one event. |
| 6 | Baseline … same clock time in neighbouring weeks, scaled to activity before the banner. | **True as implemented relative to the scheduled banner time.** State the explicit interval and controls. |
| 7 | Each account counts at most once per minute. | **True.** Minutes are anchored to reopening, and editor keys are scoped to wiki and file. |
| 8 | In the first ten minutes … 14% (1.8), 19.5% (2.6), 15/15 in both. | **False at the quoted precision for the five-wiki short-set percentage.** The matched short-set estimate is 19.60%, while the 17-event B account-minute change is 19.48%. The reported SEs and 15/15 counts reproduce. |
| 9 | Shortfall equals 0.57 (0.08) and 0.77 (0.12) of the edits blocked. | **False as stated.** These ratios concern expected missing account-minutes. The code placebo SEs round to 0.08 and 0.11 in this recomputation and use an incorrect linearization sign. |
| 10 | Had each blocked editor re-saved one edit, about 0.65 would have returned. | **Unsupported as a behavioral counterfactual.** True as a rounded control-window raw-revision benchmark under the assumptions in section 6. |
| 11 | The five non-English wikis were a registered test and passed, also with raw edit counts. | **True for the documented protocol and computed B pass.** Independent verification of the registration chronology and blindness is unavailable. State B had 17 dates and that the original joint A+B criterion failed. |
| 12 | An earlier registered English raw test failed as too noisy … 3,567 edits. | **True on failure and count.** Say what failed and give the noisy estimate. The dominant account’s causal role and automation status remain unproved. |
| 13 | The once-per-minute rule came after that. | **Unsupported as an independently established chronology.** The amendment says this and local timestamps are consistent with it. |
| 14 | Wikimedia publishes read-only durations, not edit recovery. | **False as a blanket statement.** Wikimedia published an annotated direct edit-stream recovery observation and a database-traffic observation. |
| 15 | Gonzales, Ito and Reguant found about half … returned within four days. | **True with the blackout-day and heterogeneous-duration qualification.** |
| 16 | We found no measurement for minutes-long write stops. | **Unsupported as a broad literature statement.** Cite the direct qualitative observation and distinguish a repeated-event, matched-baseline quantitative estimate. |

**Reproduction.** Run `python -B out/independent.py` and `python -B out/audit_analysis.py` from the packet directory. The first pass retains its own specification. The reconciliation records the implementation, corrected errors, per-event results and timing alternatives. Public API and dump spot checks are reproducible with `out/source_check.py` and `out/dump_check.py`. Use historical dump version 2026-11 while Wikimedia still serves it.
