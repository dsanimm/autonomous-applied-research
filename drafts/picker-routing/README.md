# When must a shortest picker tour walk a subaisle twice?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## When a shortest picker tour can need to walk a subaisle twice

**Setting.** Parallel aisles cut into blocks by cross-aisles, with picks inside subaisles and at least two aisles in use. Blocks may differ in length and neighbouring aisles in spacing, but each block has the same length in every aisle and each spacing is the same along its whole length. The depot is at an intersection or inside a subaisle; a depot part-way along a cross-aisle is not covered. A "double" walks a whole subaisle twice. A subaisle's "gap" is its longest stretch without a pick or depot, counting to both ends.

**Claim (proved).**
1. Some shortest tour has doubles only in interior-block subaisles that have an adjacent aisle, at spacing w, where both subaisles have gap below w. An exact method can drop all other doubles together. With two aisles none is needed.
2. The gap condition cannot be weakened. With three equal blocks and three equally spaced aisles, any two non-empty pick sets for adjacent middle subaisles, both with gaps below w, extend to an instance where every shortest tour has a middle-block double. Forbidding doubles can lengthen the tour by nearly 20% (limiting case, very many picks; maximum unknown).

**Limits.** The condition is necessary, not sufficient. It removes little when picks are dense (about 99% of interior subaisles passed with 20-unit blocks, spacing 8 and 12 picks each).

**Checks.** An exact program found no violation in 173,139 random instances (327 needed a double); separate code found none in 937 more (17).

**Closest work.** Dunn et al. (arXiv:2501.14123, 2512.08235) proved doubles unnecessary for connecting cross-aisles and in outer blocks, and left open which interior doubles are necessary. Revenant et al. (arXiv:2405.15464) drew two forced examples, with five and seven blocks. New here: the pick-gap condition, its tightness, and forced cases with three blocks, the fewest possible. Dunn's 2026 thesis was unobtainable; overlap unchecked.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [all drafts](../README.md)

The case of two occupied aisles was already public: see the abstract of Zixuan He, [10.5281/zenodo.24958885](https://api.datacite.org/dois/10.5281/zenodo.24958885) (8 December 2026). Zenodo has since removed the deposit, so its full text could not be compared. The proof and checks were read only by sessions of one AI model family.
