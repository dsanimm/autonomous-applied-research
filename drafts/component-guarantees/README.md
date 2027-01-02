# When do tight guarantees of a sum split into components?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## When tight guarantees of a sum split into components: two agents, submodular components

**Setting.** Two agents; each type has finitely many components x^1,…,x^K in nonempty compact intervals. W(x,y) = sum_k W_k(x^k,y^k), with every W_k symmetric, continuous and submodular. An upper guarantee g satisfies g(x)+g(y) ≥ W(x,y) for all x,y; it is tight if no other lies below it.

Call W_k *trivial* if W_k(x,y) = u(x)+u(y), and *max-type* if W_k(x,y) = u(x)+u(y)+max(v(x),v(y)) with v nondecreasing.

**Claim.** Every tight upper guarantee of W is a sum of tight upper guarantees of the W_k if and only if
- at most one component is nontrivial, or
- exactly two are nontrivial and both are max-type.

So splitting fails already for two components W_k = C(x+y) with C continuous and strictly concave, on intervals with more than one point, and for one such component plus one indivisible object with at least two possible values. The same classification holds for lower guarantees when all components are supermodular (with min in place of max).

**Evidence.** Full proof (`proof.md`, part B), with explicit non-splitting functions on finitely many types that extend to all types; exact grid checks. Six types are enough if some component is neither trivial nor max-type. Eight types, the corners of a cube, serve when three components are nontrivial and max-type.

**Limits.** Two agents only. Unbounded or open intervals, and mixtures of submodular and supermodular components, are not covered. The non-splitting guarantee on the full type space comes from an existence argument, not a formula. In the six-type construction the departure from splitting shrinks to zero as the component that is not max-type approaches max-type. With three nontrivial max-type components there is a departure although all of them are max-type. The opposite guarantee is unique and always splits.

**Closest work.** Bogomolnaia and Moulin, arXiv 2406.14198v4 (Section 8, Q3), ask for which W splitting holds and report only the case of two agents and two indivisible objects. Version 1 (Section 7.2) conjectured that splitting covers more families, for instance rank-separable functions. For two agents and submodular components, that holds for two such components and fails for three or more nontrivial ones. The three-object case is in the companion draft on [several objects and cash](../shared-object-guarantees/README.md).

For finitely many types the classification follows from known theorems. H. Hirai, [A geometric study of the split decomposition](https://www.math.nagoya-u.ac.jp/~hirai.hiroshi/papers/split_rev.pdf) (2006, Section 4), extends the split decomposition of Bandelt and Dress to distances without the triangle inequality, and his Theorems 4.7 and 4.13 decide when such a distance breaks up into parts in the sense needed here. S. Herrmann and V. Moulton (arXiv 1104.1538, Section 8.2) note that the theory also covers general symmetric functions. U. Lang (arXiv 1107.5971, Example 6.1) already implies the failure for three objects with values 0 and 1. In the parts we read, none of them mentions guarantees or states this classification. What is added here is the translation, which `proof.md` gives at the end of part B, the step to intervals, and a self-contained proof.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Belongs with the manuscript on [several objects and cash](../shared-object-guarantees/README.md). A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
