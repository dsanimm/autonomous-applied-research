# Predictions, written before any held-out file was downloaded

Development data (opened): enwiki, 15 switchovers 2016-04 to 2024-09. Scoring code: `final.py`, `est.py`, `events.py`
(sha256 in `prereg.sha`). Held out, unopened: (A) enwiki 2025-03-19, 2025-09-24, 2026-03-25, 2026-10-28; (B) dewiki, frwiki,
eswiki, ruwiki, itwiki for all switchovers 2017-04 to 2026-10. Controls for B: weeks +-1, +-2 (A: +-1..3). The stop is the longest gap
between consecutive enwiki edits within 60 min of the scheduled hour; an event whose gap is < 60 s is dropped (switch did not happen).
"Human" = account not flagged as bot. M = edits missing in the stop, R = edits above baseline afterwards, share = R/M.

Seen in development, 11 short stops (95-440 s): 10-min share -0.67 (se 0.12), i.e. activity is below baseline, not above;
accounts active in the 30 min before the stop -25%, others about -10%. If each blocked editor re-saved one pending edit the share would be +0.63.

Primary predictions, scored separately on A and on B pooled over wikis, human edits:
- P1 no catch-up: upper 95% limit (share + 1.96 se) of the 10-minute share is below +0.25.
- P2 after-loss: 10-minute share is negative with upper 95% limit below 0.
- P3 the fall in the first 10 min among accounts active before the stop is negative with upper 95% limit below 0, and larger in % than among other accounts.
Held-out pass = P1 on both A and B. P2 and P3 are reported as passed/failed whatever happens; if P2 fails on either set the after-loss is not claimed as general.
Secondary, no prediction: 30- and 60-min shares, bots, single wikis. The 60-min share for short stops is expected to be too noisy to bound (se about 0.6 on enwiki).
