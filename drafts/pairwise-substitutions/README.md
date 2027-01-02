# Which pairwise well-formed substitutions are automorphisms of F3?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## Which authentic pairwise well-formed substitutions are automorphisms of F3

**Claim (proved).** Conjecture 4.6 of Clampitt and Noll (arXiv:1707.02370) is true. A substitution on {a,b,c} is "authentic" if its three two-letter merges (their Definition 3.1) are all special Sturmian morphisms. An authentic substitution σ is an automorphism of the free group on a,b,c exactly when (σ(a)|σ(b)|σ(c)) is one of the rows marked "morphic" in their Proposition 4.5 (parameters k ≥ 0, n ≥ 1), possibly with b and c exchanged. No other letter permutation can occur. The same rows are exactly the authentic substitutions that are products of letter permutations and the maps x→xy, x→yx, so both readings of "morphic" in the paper agree.

**Further facts proved.** Every authentic substitution has incidence determinant ±1, so the determinant cannot detect the exceptions. If σ(a) contains three or more non-a letters, even σ(abc) belongs to no basis.

**Evidence.** A written proof (`proof.md`), using standard facts about Christoffel words and Whitehead's cut-vertex theorem. All 6,072 authentic substitutions of total length up to 47 were tested; 1,904 are automorphisms, exactly the listed ones. Up to length 33 they were enumerated directly from the definition; above that from a formula derived in the proof. The second reader's own program, not included here, gives the same counts up to length 47, and agrees up to length 25 with a different automorphism test (images in small permutation groups).

**Closest earlier work.** The paper itself proves that one listed row per (k,n) is an automorphism, calls the others analogous, and argues that the "good" rows of the same table are not products of the elementary maps. All other authentic substitutions are left open. Tan, Wen and Zhang ([arXiv:math/0210262](https://arxiv.org/abs/math/0210262), Theorem 3.1) show that every substitution on three letters that is an automorphism becomes a product of elementary maps after conjugation by some word. Because of that extra conjugation their theorem does not give the result here.

**Limits.** Only authentic substitutions are covered. The authors' later papers (2018, 2019, 2022, 2024) were inaccessible beyond abstracts or records; one may already contain a proof.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [all drafts](../README.md)

Only the abstract was read of Noll and Clampitt (2018), [10.1080/17459737.2018.1545056](https://doi.org/10.1080/17459737.2018.1545056). A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for no corrections. No person has reviewed it.
