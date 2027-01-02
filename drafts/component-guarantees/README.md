# When do tight guarantees of a sum split into components?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## When tight guarantees of a sum split into components: two agents, submodular components

**Setting.** Two agents; each type has components x^1,…,x^K in compact intervals. W(x,y) = sum_k W_k(x^k,y^k), with every W_k symmetric, continuous and submodular. An upper guarantee g satisfies g(x)+g(y) ≥ W(x,y) for all x,y; it is tight if no other lies below it.

Call W_k *trivial* if W_k(x,y) = u(x)+u(y), and *max-type* if W_k(x,y) = u(x)+u(y)+max(v(x),v(y)) with v nondecreasing.

**Claim.** Every tight upper guarantee of W is a sum of tight upper guarantees of the W_k if and only if
- at most one component is nontrivial, or
- exactly two are nontrivial and both are max-type.

So splitting fails already for two components W_k = C(x+y) with C strictly concave, and for one such component plus one indivisible object. The same classification holds for lower guarantees when all components are supermodular (with min in place of max).

**Evidence.** Full proof (`proof.md`, part B), with an explicit non-splitting function on six types that extends to all types; exact grid checks.

**Limits.** Two agents only. Unbounded or open intervals, and mixtures of submodular and supermodular components, are not covered. The non-splitting guarantee on the full type space comes from an existence argument, not a formula. The departure from splitting that the proof exhibits shrinks to zero as a component approaches max-type. The opposite guarantee is unique and always splits.

**Closest work.** Bogomolnaia and Moulin, arXiv 2406.14198v4 (Section 8, Q3), ask for which W splitting holds and report only the case of two agents and two indivisible objects. Version 1 (Section 7.2) conjectured that splitting covers more families, for instance rank-separable functions. For two agents and submodular components, that holds for two such components and fails for three or more nontrivial ones. A limited search found no earlier classification. The three-object case is the companion result in `README.md`.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Belongs with the manuscript on [several objects and cash](../shared-object-guarantees/README.md). The proof and checks were read only by sessions of one AI model family.
