# When must a shortest picker tour walk a subaisle twice?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## When a shortest picker tour can need to walk a subaisle twice

**Setting.** Parallel aisles cut into blocks by cross-aisles, with picks inside subaisles and at least two aisles in use. Blocks may differ in length and neighbouring aisles in spacing, but each block has the same length in every aisle and each spacing is the same along its whole length. The depot is at an intersection or inside a subaisle; a depot part-way along a cross-aisle is not covered. A "double" walks a whole subaisle twice. A subaisle's "gap" is its longest stretch without a pick or depot, counting to both ends.

**Claim (proved).**
1. Some shortest tour has doubles only in interior-block subaisles that have an adjacent aisle, at spacing w, where both subaisles have gap below w. An exact method can drop all other doubles together. With two aisles none is needed.
2. The gap condition cannot be weakened. With three equal blocks and three equally spaced aisles, any two non-empty pick sets for adjacent middle subaisles, both with gaps below w, extend to an instance where every shortest tour has a middle-block double. Forbidding doubles can lengthen the tour by nearly 20% (limiting case, very many picks; maximum unknown).

**Limits.** The condition is necessary, not sufficient. It removes little when picks are dense: once every gap is shorter than the aisle spacing, every interior subaisle passes the test.

**Checks.** `verify.py` runs an exact program on 30,100 random instances, 297 of which need a double, and finds no violation. It also tests 480 members of the three-block family and compares the program with two separately written solvers on 60 instances. Such checks support the proof but do not replace it.

**Closest work.** Dunn et al. (arXiv:2501.14123, 2512.08235) proved doubles unnecessary for connecting cross-aisles and in outer blocks, and left open which interior doubles are necessary. Revenant et al. (arXiv:2405.15464) drew two forced examples, with five and seven blocks. Dunn et al. (arXiv:2508.00365; only the abstract was read) show that the horizontal part of a shortest tour determines what happens in every subaisle.

Zixuan He, [10.5281/zenodo.24958885](https://api.datacite.org/dois/10.5281/zenodo.24958885) (8 December 2026), is the nearest. Its abstract already proves that two occupied aisles need no double when they are the only two, weighs the length saved by leaving a gap against the cost of walking across, and gives warehouses of fixed width where the number of forced doubles grows without limit: with three aisles and r cross-aisles, at least r − 9. So neither forced doubles nor the idea of comparing gaps with aisle spacing is new here. What we add is the test on the gaps of two adjacent subaisles, its sharpness with three blocks, the fewest possible, and the formula for the length lost. Whether others had these first is unresolved. Dunn's 2026 thesis was unobtainable; overlap unchecked.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [all drafts](../README.md)

Zenodo has since removed He's deposit, so only its abstract could be compared. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
