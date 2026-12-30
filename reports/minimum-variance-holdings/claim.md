**Number of assets a long-only minimum-variance portfolio holds when all have positive factor exposure**

Setting: K factors with fixed covariance; N assets with loading vectors drawn independently from one distribution, whose density is bounded above and below on a closed bounded convex region at positive distance from the origin; positive definite factor covariance; specific variances bounded above and below. Some factor combination is then strictly positive for every asset.

Under Σ=BVB′+diag(d), with loading distribution supported on the stated convex body and density and specific variances bounded away from zero and infinity, the following hold almost surely for all sufficiently large N up to constant factors:
- The number held lies between N^(1/(K+1)) and N^(1/2). Both extremes occur.
- At p* the exponent is 1/(K+1) for a locally polyhedral vertex uniquely exposed by Vp*, 2/(K+3) for a C² boundary with positive principal curvatures, and 1/2 in the relative interior of a facet.
- Portfolio variance exceeds the lowest attainable factor variance by an amount of order 1/(number held).

The point p* minimizes factor variance over the loading region. The numerical check estimates slopes from two sizes on artificial samples. The theorem requires the specified density and bounded support. No extrapolation to observed stocks is intended.

Closest work: arXiv 2604.09986 proves, for one factor, that the held fraction vanishes, without a rate. Bernstein’s public 2025 dissertation, Chapter 3, Example 3.2.14, already gives the one-factor square-root rate for uniform loadings with positive lower endpoint. I found no exponents for several factors.
