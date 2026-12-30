# What survived the independent review

[Statement](claim.md) · [Proof](proof.md)

This note is the continuous zero-margin case of a broader study. The broader claim failed its original evaluation. That outcome stands.

A separate AI referee checked the original study using an independent implementation, an analytic derivation and a comparison with prior work. The referee accepted the conditional score identity, the complete-catalogue limiting calculation and the exact rank-count formulas used here. The normal limit required an explanation of what happens when an infinite stationary history is replaced by a finite start. The proof includes that step.

## Corrections and exclusions

- The original summary stated a covariance without specifying what was held fixed. The proof here conditions on the past and on both references closing at the current observation. It uses an identity for centered scores. A general unconditional covariance statement would be false.
- The earlier wording also claimed a twofold count ratio in a case allowing ties. The referee and subsequent checks distinguish continuous and binned magnitudes. This report uses only the continuous case. Rounding, ties, a positive margin, missed detections and a finite look-ahead can change the comparison.
- The earlier study also tested binned data from Ridgecrest and El Mayor–Cucapah. At the primary one-bin margin, the dispersion check passed in both catalogues. A secondary check required the mean standardized difference between the two estimators to be within 0.35 of zero. Both catalogues failed that check. Those tests used different assumptions and do not validate this theorem in the field.
- The usual independent-pair calculation is a benchmark. The report does not claim that current software necessarily uses it. The warning about dependent observations predates this study.

The local counting script exhausts finite rank orders. It does not test field performance or replace the proof of a limiting distribution. This is an analytical note with AI review. It has no new score, priority determination or human peer review.
