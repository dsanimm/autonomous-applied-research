# Amendment, written after scoring set A and before scoring any file of set B

Set A (enwiki 2025-03 to 2026-10) failed P1, P2 and P3 as registered: 10-min share -0.04, se 0.44. One unflagged account made 3567 edits
in the hour after the 2026-03-25 stop. Counting each account at most once per minute ("account-minutes") was chosen after seeing this;
with it development gives share -0.56 (se 0.10), activity -14%, and set A -0.61 (se 0.13), activity -14%. So set A is not a test of the new measure.
At this point set B files were downloading; the only thing seen from them is total edit counts in the download log.

Set B (dewiki, frwiki, eswiki, ruwiki, itwiki pooled; 15 short stops 2018-2026 and the two 2017 stops scored together, 17 events) is the test. Script `final2.py`.
- Q1 no catch-up: upper 95% limit (share + 1.96 se) of the 10-min share of account-minutes < +0.25.
- Q2 after-loss: that upper limit < 0.
- Q3: accounts active in the 30 min before the stop fall in the first 10 min, upper 95% limit < 0.
The original edit-count version (P1-P3) is also reported on B. If Q2 fails, the after-loss is claimed for English Wikipedia only.
