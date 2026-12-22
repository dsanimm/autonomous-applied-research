# The standard five-coefficient lens-distortion map is the gradient of a scalar function

**Claim.** OpenCV's distortion map with k1, k2, k3, p1, p2, in normalized coordinates, has a symmetric Jacobian. Write Q = sqrt(p1²+p2²), L = 1+k1r²+k2r⁴+k3r⁶, R' = d(rL)/dr. Then:

1. The largest centred disc on which the map is one-to-one follows from polynomial roots in r. If R' ≤ L up to that radius (barrel distortion), it is the first sign change of R' − 6Qr.
2. With k2=k3=0, the map is a bijection of the plane exactly when k1 ≥ 3(p1²+p2²).
3. Inside that disc, undistortion is a strictly convex minimization. It returns the unique answer or proves none exists there.
4. Inside that disc, OpenCV's fixed-point iteration is linearly unstable (its derivative has an eigenvalue larger than 1 in size) exactly where the Jacobian's largest eigenvalue exceeds 2L. The case of equality is not decided.

**Evidence.** Proof supplied. On 28 published calibrations (10,000 pixels each), two DNA-Rendering cameras have one-to-one maps, yet OpenCV after 200 iterations misses by over 0.5 px on 9.6% and 0.9% of pixels. The convex solve recovers all. In kornia issue #3273, no image corner has a preimage in the disc.

**Limits.** Thin-prism and tilted-sensor terms are excluded. Tangential terms changed the radius by under 0.5% on these cameras. Plain Newton iteration also succeeded on every tested pixel with a valid preimage; the gain over it is a guarantee, not accuracy.

**Closest work.** Leotta et al. (WACV 2022) solve R' = 0 and ignore p1, p2. The deltacamera library locates det = 0 numerically along sampled rays. Neither notes the gradient structure.
