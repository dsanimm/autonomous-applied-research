[← Analytical reports](../README.md#analytical-results-and-their-limits) · Markets and allocation

# The cost of having two products

**With two products, fixed prices can guarantee less welfare than with one, at every supply of two copies or more per product.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Certified lower bounds for the separation of the guarantees at six supplies. The bound at 10 copies is 0.2930 percentage points. At 4,999 copies it is about 0.0093 points."></picture>

## What changes when a second product is available?

A seller sets prices before buyers' values are known. Each buyer wants at most one product. The benchmark is the welfare an allocator could obtain by seeing all values in advance. Can the seller still guarantee the same fraction of that benchmark when buyers can switch products?

[Chawla and coauthors](https://arxiv.org/pdf/2505.16054#page=14) found a hard two-product example. They asked whether its upper bound falls strictly below the best single-product guarantee for every supply $k\ge2$.

## What the proof adds

The answer is yes. The argument first locates the maximum relevant to the two-product bound. It then compares two probabilities at carefully chosen rates. For 2 to 4,999 copies, a script checks the bounds with interval arithmetic. At 5,000 copies and beyond, a single set of inequalities handles all supplies.

The figure shows lower bounds on the difference between the two formulas, in percentage points. It cannot tell you the exact best two-product guarantee or predict the loss in an actual store.

## Evidence and limits

Two AI judges rated the initial claim new and gave it impact scores of 3 and 2 out of 10. A separate AI referee found an incorrect factor in a derivative and overly precise numerical bounds. The proof and checker here include corrections. These ratings describe the earlier claim. There has been no human peer review. Priority remains open.

- [Exact statement and prior work](claim.md)
- [Proof](proof.md) and [independent referee report](outside_check.md)
- [Checking script](verify.py) and [trial rates](cert_hints.json)

In this directory, run `python -m pip install python-flint==0.9.0` and `python verify.py` with Python 3.12. The verifier treats the proposed rates as untrusted and computes the inequalities directly. All 4,998 finite cases and the constants used in the analytic tail passed.
