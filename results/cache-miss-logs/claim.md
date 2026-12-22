# What a cache's miss log can say about a larger cache

**Setting.** A full LRU cache with C equal-size entries logs only its misses, in order. Among items logged before, how many misses would C+D entries have avoided?

**Known.** Also logging evicted items answers this exactly (the 1970s "extension problem"; Greenberg 1974). The fewest avoided is a short corollary of LRU's stack property: the number avoided by replaying the log with D+1 entries.

**Claim.** The most avoided is that number plus the largest set of the replay's eviction-to-reuse gaps with at most C-1 overlapping anywhere. Some request stream with exactly this log attains it. We found that nowhere in print.

**How much it matters.** Seven public traces (an eighth had no repeat misses), three cache sizes each, D = C. Widths are percentage points of repeat misses.

- Ideal, any hidden hits allowed: median width **77.3** (43.4 to 97.0).
- Realistic, hidden hits keep their real timing and are no more numerous or deeper than the real ones: median spread found **12.6** (0.9 to 20.3).

The wide interval is mainly a worst-case effect. Replaying the log at size C+D missed the truth by a median 3.3 points, at most 33.6.

**Limits.** 12.6 comes from a search, so the realistic range could be wider; our proved limit is too loose to settle it. It also uses hit depths that a miss log lacks. Exact LRU only. The starting contents of the cache are not fixed. Coffman and Randell (1970) was not opened.
