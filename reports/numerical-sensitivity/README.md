[← Numerical examples](../README.md#numerical-examples) · [Repository overview](../../README.md)

# When a change of units changes the answer

A regression fits its target perfectly. Multiply an unrelated input by 1,048,576 and the same fit explains none of the variation. A second example takes 101 ordered values, changes their units, and gets one output instead of 101.

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Normal quantile transform. With input range 0 to 1 it returns 101 separate scores. With range 0 to 10 to the minus 8 the same ranks collapse to a single score."></picture>

These are **reproducible examples on named software builds**. They include documented numerical choices and a deliberate table limit. We make no claim of priority or of eight newly discovered bugs. The examples are separate from the repository's count of novel results.

## Six checks on units and offsets

| Operation | Change to the input | Observed result | Comparison |
|---|---|---|---|
| Dense least squares | Multiply an orthogonal nuisance column by $2^{20}$ | Rank falls from 2 to 1 and $R^2$ from 1 to 0 | With `tol=1e-9`, rank 2 and $R^2=1$ return |
| PCA on 32-bit floats | Add 32,768 to every entry | Two sample variances near 4.0315 and 1.0079 both become zero, with a runtime warning | Full SVD gives the original variances |
| Theil–Sen regression | Divide the response by $2^{20}$, then convert the slope back | The slope moves from 1.0001 to 1.2263 | Scaling the absolute tolerance by the same factor recovers 1.0001 |
| Normal quantile transform | Reduce the input span from 1 to $10^{-8}$ | All 101 observations have one transformed value | The uniform transform preserves all 101 distinct values |
| Resampling by 3/2 | Feed a constant level of 1,000 | Peak-to-peak interior ripple is 0.9093 | Mean padding gives zero ripple on this constant |
| Normalized image matching | Add 8,192 to both patch and image | The exact match scores 0 instead of 1, and 3,031 other locations score higher | Removing the shift restores the perfect match |

A practical diagnostic is to run the same input in two equivalent units, convert the answer back and compare. A discrepancy can reveal a tolerance or precision issue. Whether it matters depends on the application. Changing a tolerance, a solver or a padding rule can change other cases too.

## Two boundary checks

- **A histogram with one missing pixel.** The four pixels are 0.25, 0.75, 1.25 and NaN. The four counts are `[2, 1, 1, 0]` without a mask and `[1, 1, 1, 0]` with a finite-value mask. This example depends on the OpenCV build and dispatch path.
- **A statistical lookup table.** The normal Anderson–Darling test, using table interpolation, returns 0.01 for test statistics 17.80 and 71.69. Both are at the same end of the table. The returned value gives no finer ordering in that tail. SciPy explicitly tests this behavior.

## Reproduce

Tested on 64-bit Windows with CPython 3.12.9. In an isolated environment run

```bash
python -m pip install numpy==2.5.5 scipy==1.18.1 scikit-learn==1.10.0 opencv-python==4.10.0.84
python verify.py
```

[The script](verify.py) generates every input locally, pins the image path to one CPU thread with OpenCL and optimized dispatch disabled, and prints [the recorded output format](results.json). The `reproduced` fields flag the qualitative effects and controls described in [the methods](claim.md). Exit code 1 means at least one check differed. Floating-point results can change with the backend, platform and version. The JSON contains the specific observed numbers, including warnings and intermediate comparisons.
