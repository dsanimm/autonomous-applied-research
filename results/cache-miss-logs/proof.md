# Statement and proof

**Setting.** Unit-size items. A request stream w goes through an LRU cache with C >= 1 entries. The log m_1..m_n is the ordered list of items that missed; hits are not logged. The cache is warm: when logging starts, LRU caches of sizes C and C+D (D >= 1) are full and may hold items that never appear in the log. A *re-miss* is a log position whose item occurred earlier in the log; R is their number. For the same stream w, let X be the number of re-misses that are also misses in an LRU cache with C+D entries, so S = R - X is what the larger cache saves. First appearances are excluded (whether they hit depends on the unlogged initial contents).

**Notation.** L_K(t) = the K most recent distinct items of the log after position t. For a re-miss at t of an item last logged at s, with at least D+1 distinct other items in m(s,t), let a be the first position at which m(s,a] holds D+1 distinct items (the item leaves L_{D+1} at a). Its *gap* is [a,t). There are H of these; H is the number of re-misses of LRU_{D+1} replayed on the log. P = size of the largest set of gaps of which at most C-1 cover any position.

**Theorem.** Over all streams consistent with the log, max X = H and min X = H - P. (A log is consistent with some stream iff no item is logged twice in a row.) Greedy interval selection computes P in O(n log n).

**Step 0, state.** Let S_t be the size-C cache after miss t and V_t the list of evicted, not re-fetched items, newest eviction first. In the LRU stack hits only permute the top C positions, a miss takes its item to the top and moves position C to C+1. So the size-(C+D) cache holds S_t together with the first D items of V_t. Any member of S_{t-1} can be made the victim at t by first hitting the other C-1. Hence consistent histories correspond exactly to victim sequences v_t in S_{t-1} with m_t not in S_{t-1}. (Knowing the victims therefore fixes X for every D: Coffman and Randell 1970.)

**Step 1, X <= H.** Let x, logged at s and t, be evicted at e in (s,t), with k items above it in V just before t. Those k items and the C items of S_{t-1} are C+k distinct items. Each of them was resident at some time after e, so it was in S_e or missed in (e,t). S_e has C items, so at least k distinct items outside S_e were missed in (e,t). (*) m_e is also in m(s,t), is in S_e, and is not x. So m(s,t) has at least k+1 distinct items. x misses in the larger cache iff k >= D, which forces D+1 distinct items in m(s,t), i.e. a miss in LRU_{D+1} on the log. The same argument at any time gives L_{D+1}(t) inside the size-(C+D) contents.

**Step 2, X = H is attained.** Always evict the item logged just before (keep C-1 never-logged items resident by hitting them). Then k+1 equals the number of distinct items in m(s,t).

**Step 3, X >= H - P.** If the re-miss with gap [a,t) is saved, its item is in the larger cache but not in L_{D+1} at every time in [a,t). L_{D+1} has D+1 items there and is contained in the larger cache (Step 1), leaving C-1 places. So saved gaps overlap at most C-1 deep. Re-misses without a gap are always saved.

**Step 4, X = H - P is attained.** Let J be a maximum set of gaps with depth <= C-1. For t in J let b(t) be the last position before t of the (D+1)-th most recent distinct item, and f(t) = b(t)+1. m[f(t)..t-1] has exactly D distinct items and m[e..t-1] has at least D+1 for e < f(t).
- f is injective on J: f is nondecreasing in t, and since m_t is not in L_{D+1}(t-1), the (D+1)-th most recent item changes at t to one last logged strictly later.
- s < b(t), since the item is not in L_{D+1}(t-1). So f(t) lies in (s,t).

Victim rule at miss e: (i) if e = f(t) for t in J, evict m_t; (ii) otherwise, if m_{e-1} will be re-logged with no gap, evict it; (iii) otherwise evict any resident that is not *held* (held: next log position t in J, not yet at f(t)).

*Few are held.* After miss e, let x be held with s < e < f(t). Let r be the first position where m[e..r] has D+1 distinct items. Then r <= t-1 because e < f(t), and a <= r because m(s,r] contains m[e..r] . So every such gap covers r and there are at most C-1 of them. Hence S_e = {m_e} + at most C-1 held + others, and in (iii), where e is no f-value, at most C-1 of the C residents before e are held, so a victim exists.

*Rule (ii) is never pre-empted.* Suppose y = m_{e-1} has no gap at its next position u, and e = f(t). Then y's last log position before t is e-1, so u > t (u = t would put y in J). m(e-1,u) contains the D distinct items of m[f(t)..t-1], none equal to y, plus m_t, which is not among them. That is D+1 distinct items, so y has a gap: contradiction.

*Everyone is evicted in time.* Items in J: at f(t). Items without a gap: at the next miss. Let y have a gap [a_y,u) not in J. By maximality some r in [a_y,u) is covered by C-1 members of J. Let b be the last position (<= r) of the (D+1)-th most recent distinct item at time r. Each covering item, and y, left L_{D+1} by r, so was last logged before b. Each covering t has t-1 >= r, so f(t) >= b+1. After miss b the C-1 held items and m_b fill the cache, so y is no longer resident, and b < u. The history is consistent.

*Members of J are saved.* m_t is evicted at e = f(t). By (*), k is at most the number of distinct items missed in (e,t) outside S_e. m[e..t-1] has D distinct items and one of them, m_e, is in S_e, so k <= D-1 and m_t is still in the larger cache. Hence X <= H - P, with equality by Step 3. QED

**Remarks.** One stream (Step 2) attains the maximum X for every D at once; the minimum can need different streams for different D (counterexample in referee_report.md). Replaying the log in LRU_{C+D} (stack deletion, Smith 1977) always gives a value inside the interval, since its contents include L_{D+1}. If the caches start cold the bounds still hold, but the ends need not be attained. If the hit count is also known the range can only shrink; no tight formula is given for that case.

## Which parts are routine
- *Eviction log suffices (Step 0).* In print. Greenberg, MIT TR-127 (1974), sec. 2.2: "the only reordering information one need record is the identity of the page thrown out of position p ... in addition to the identity of the page faulted on." He credits Coffman with Jones and with Randell for this "extension problem".
- *Fewest avoided (Steps 1-2).* Short corollary of the LRU stack property. Keep C-1 never-logged items resident and always evict the item logged just before: the larger cache is then those C-1 items plus an ordinary LRU cache of D+1 entries fed the log. No stream does worse, because the D+1 most recent log items are always in the larger cache (Step 1, a counting argument).
- *Computing P.* Largest k-colourable set of intervals; Carlisle and Lloyd give an O(k+n) method after sorting.
- *At most P gaps can be saved (Step 3).* Two lines from Step 1.
- *Attaining the most-avoided end (Step 4).* No source or short derivation found. This is the part with content.
- *Case C = 1.* P = 0, so the log is exact. This matches Puzak's trace stripping through a direct-mapped filter (known here only through search extracts).

## An upper limit when the depths of the hidden hits are known
Let a re-miss have g distinct other items between its two log positions, and let its item get hidden hits at depths d_1..d_k in between. Successive references to the item are separated by d_j - 1 distinct others, so g <= sum(d_j - 1) + (distinct others since the last hit). It is saved only if that last term is at most C+D-1, so sum(d_j - 1) >= g-(C+D)+1. Each hidden hit serves one item, so paying the smallest deficits first from the total of (d-1) over all hidden hits bounds the number saved beyond the log-only replay at size C+D. (`ceiling` in realism.py.)

## Repairs from the independent proof check (details in referee_report.md)
- **Initial contents.** The warm starting contents are part of the history and may be chosen; for a fixed start the ends need not be attained. V_t must include the starting tail of the stack below position C. If the two caches start independently, X is unchanged, because whether a re-miss hits the larger cache depends only on the distinct items requested since that item's last request.
- **Step 4 as an induction.** Apply the "few are held" argument to the residents before the current miss e: every held resident has s < e < f(t), so all their gaps cover the first r at which m[e..r] has D+1 distinct items; at most C-1 are held and a victim exists, also for C = 1, 2. Assuming the prefix up to e is realised, the incoming item is absent (first occurrence, appointment already reached, evicted at the next miss, or displaced at b by C-1 held items and m_b), so the log is reproduced exactly.
- **Stack deletion.** Containing L_{D+1} gives one side. For the other, a gap saved in the replay stays resident throughout, so the C-1 place count of Step 3 gives at most P of them.
- **Cold start.** The bounds hold; the maximum may fail to be attained, the minimum is still attained for every log a cold cache can produce.
