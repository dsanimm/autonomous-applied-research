# Linear diffusion with a larger slope bound

## Statement

Use proof.md §3, including the flat bed, zero extension, lengths and velocities divided by L, stress divided by 2η, h=hₘ≤1, G=g₀L/(2η), strain ceiling M on both solutions, m=(1+M²/μ₀)^(−1/3)/3, and the extended normalized stress A. Its derivative is symmetric as a map on symmetric matrices, with spectrum in [m,1] a.e. (At the joining sphere one may use either radial derivative on tangential increments.) Write H=max(H₁,H₂), w=H₁−H₂, N=‖∇w‖₂, F₀=M+hG. Assume h>0. Use the mixed equations with unrestricted pressure as in analysis.md. The proof also works if these equations and the bed-zero Sobolev extension convention of proof.md §0 are assumed directly, without a Lipschitz contact edge.

Take any 0<k≤h and suppose

    Lip Hᵢ ≤ S = 0.20 globally,
    |∇H| ≤ s ≤ min(0.05, 0.32√m) a.e. where H ≤ 2k.

The second test can be made on each endpoint separately at those small heights. Then it suffices to add linear diffusion with

    δ ≥ (1−ε) 4·10¹⁰ L² h √(h/k) F₀ / m.                    (1)

The remaining lower bound is εΓη₀⁵‖∇w‖₄⁴/4 in physical variables, by the vector identity in proof.md §3.2. With k=h this is a uniform-slope result for arbitrary, possibly different, disconnected footprints, including an empty endpoint. With k<h only the margins need the smaller slope. There is no requirement on solutions at interpolated surfaces. This does not cover all bounded slopes at the contact line, or give a strain estimate from the geometry.

**Where the old bounds enter.** The old L⁸ Korn argument absorbs a flattening error with multiplier 190512. Its L² reconstruction needs the √3 correction in analysis.md. Even perfect endpoint estimates would leave the old test H²d with a loss 10s₀X² against mX²/4096. The old 10²³ combines the 10¹⁵ residual per endpoint, a factor two, the 10⁵/m inversion and rounding. Below, local averaging replaces the L⁸ estimate. The test uses min(H,k)d and controls the horizontal displacement by strain. The stress term costs the square root of the incremental energy. These changes replace the linear dependence of the slope ceiling on m by a square root.

## Two bed-zero inequalities

Norms without a domain are on the union subgraph above the bed. First, ‖∇v‖₂≤9‖Dv‖₂. Indeed flatten by the vertical shear of proof.md §0. On a flat lower half-space the constant 3 suffices. Fourier transform horizontally, rotate to frequency (λ,0), and write the longitudinal and vertical coefficients as iA₁,B₁. Set

    X²=λ²‖A₁‖²+‖B₁′‖²,   Y²=‖A₁′‖²+λ²‖B₁‖².

The strain square for these components is X²+Y²/2 plus the real cross term λ∫A₁′ overline(B₁). Its absolute cross term is ≤Y²/2 and also ≤XY+X²/2 by integration by parts and |f(0)|²≤2‖f‖‖f′‖. For Y≤√8 X use the first bound, otherwise use (Y−X)²/2≥(X²+Y²)/9. Transverse terms cost at most a factor two in squares. Undoing the shear costs at most 3(1+S)/(1−3S)=9. Use bed-zero extension into the lower subgraph, so the argument needs no Korn theorem on the union footprint. Endpoint H¹ membership follows separately below.

Second, put ω=√min(H,k), Z=‖ω Dd‖₂, f=‖ω div d‖₂. Then

    ‖ω dₕ/H‖₂ ≤ 1.5(Z+f),     ‖1_{H≤k} ω dₕ/H‖₂ ≤ 1.11(Z+f),
    ‖ω d₃/H‖₂ ≤ Z.

For each horizontal i integrate the directional strain Dᵢᵢ+D₃₃±2Dᵢ₃ along the two rays of direction (±eᵢ,1) from the bed to (x,z). Half the difference is dᵢ. Rays stay in ice since S<1. Cauchy–Schwarz gives z/2 times the sum of the two integrated squares. At height q change x to the ray point y=x∓(z−q)eᵢ. Then H(y)≤(1+S)H(x), z≤H(y)/(1−S), and ω(x)/H(x)≤(1+S)ω(y)/H(y). Integrating z from q up to that upper bound gives the norm factor (1+S)/(√2(1−S)) on the array (Dᵢᵢ+D₃₃,2Dᵢ₃) indexed by i and evaluated at (y,q). Its weighted norm is ≤√2(Z+f) since Dᵢᵢ+D₃₃ is div d minus the other horizontal diagonal, if present. In the restricted integral H(x)≤k the whole segment has H≤1.2k, so replace S by s. Vertical integration gives the last bound. These ray identities hold by Sobolev slicing. For endpoint strain bounded by M the same rays and the vertical line give |u|≤3Mz pointwise a.e.

## Endpoint estimate without an L⁸ Korn constant

On endpoint i write E=Du and π for normalized pressure. The following local calculation is included to specify the constants even at a moving margin. For F=∇u below the top extend by zero below the bed. For F=π above the bed extend by zero above the top. In their respective open sets,

    ∂ⱼ F = ∑ₗ ∂ₗ Qⱼₗ,
    ∂ⱼ ∂ᵦ uₐ = ∂ᵦ Eₐⱼ + ∂ⱼ Eₐᵦ − ∂ₐ Eⱼᵦ,
    ∇π = div [A(E)+G(Hᵢ−z)₊ e₃⊗e₃].

The last equation uses stress zero-extended at the free surface and follows by testing the mixed equation, including across the top. Extend Q by zero elsewhere. Its combined Frobenius norm is ≤7F₀, since the three copies of E cost ≤3√3 M in total. These representations go in opposite directions to avoid differentiating across the wrong face.

Average F at X+τb with b distributed as ±e₃ plus two independent uniform balls of radius 1/4 in the full dimension n=2 or 3. Use minus for velocity, plus for pressure. All rays stay in the appropriate open set. Starting in ice, the downward displacement is at least τ/2 and the upward gain over the graph at least τ(1−√(1+S²)/2). Thus the averages vanish for τ≥3Hᵢ(x). Recover F by integrating the negative τ derivative from zero to this cutoff, in distributions or by approximate identities.

Here are two bounds for this integral. Write ρ for the shifted probability density. Differentiating introduces bⱼ∂ⱼF, hence integration by parts against Q costs ‖∇(bρ)‖₁/τ≤18/τ as detailed below. The integral over 0<τ<U has whole-space L² operator norm ≤48 on Q. Indeed the multiplier norm of one integrand is at most

    1.5 |ξ| min(1,16/(τ|ξ|))².

Indeed bρ is the sum of the mean shift times the convolution of two ball densities and two terms with one ball density replaced by its vector first moment, all translated. For its kernel derivative differentiate the unmodified ball in each term, costing ≤12(1+1/4+1/4)=18. For the Fourier bound integrate by parts along ξ. The ball transform costs min(1,12/(τ|ξ|)), its vector first moment costs (1/4) min(1,16/(τ|ξ|)) since its directional derivative has total variation ≤1+12/4. Integrating the multiplier bound gives 48. Plancherel and dominated convergence justify the L² integral, with each sign acting on its own block. Localizing Q to the 1.5U neighborhood of the evaluation set does not change that short integral there. This proves local L² control and also global H¹ of the endpoints by using U=3h on the bounded ice. No smoothness at the top is used.

## Changing columns

Fix i, let a=H−Hᵢ, r=a/H on wet columns, t=H−z. Let χ equal one up to r=1/4, zero from 1/2 on, linear between. Where r<1/2 put

    Cₜ b(x) = average of b on the horizontal ball B(x,t/2),
    V=(1−t/H) Cₜ a,    T(x,z)=(x,z−V),    J=1−∂zV.

Since Lip a≤0.4, |Cₜ a−a|≤0.2t and |∂ₜ Cₜ a|≤0.2. Thus |∂zV|≤r+0.2, 0.3≤J≤1.7, and T takes each interval onto its true interval. Direct differentiation at fixed z gives |∇V|≤2(Cₜ a/H+Cₜ|∇a|) and |∇V|≤1.5 (horizontal component ≤0.2·0.7+0.4+0.04, vertical ≤0.7). Also H|∇χ|≤8r and 1−χ≤4r. Use

    F* = |∇u∘T| + |π∘T| + 5F₀

on mapped columns, zero elsewhere. For 0<b≤1 the key estimate is

    ‖F* C_{bt}|g| /√H‖₂ ≤ 3·10⁵ (1+|log b|) F₀ ‖g‖₂(map).        (2)

To check (2), square, apply Jensen and integrate first over observation points for each fixed source y. On l/2<t≤l, l=h·2^(−j), j≥0, put U=bl. The averaging density is ≤6/U^d (d=1,2). Here |x−y|≤U/2, H(y)≥0.9t, H(y)≤1.1H(x), and l≤3H(y). The images lie within this horizontal radius and within 2l vertically of Hᵢ(y), since depth after mapping is ≤1.7t. This cylinder has volume ≤4U^d l, its 1.5U enlargement ≤100U^d l. The short integral just proved costs ≤48·7·10 F₀√(U^d l) there. The long part costs ≤18·7·2 log(4H(y)/U) times the same F₀√(U^d l), using 3Hᵢ(x)≤4H(y). Thus the L² norm of F* on the image, before the inverse Jacobian, is ≤6000(1+log(4H(y)/U)) F₀√(U^d l) by combining the two blocks with √2. The density, 1/H and inverse Jacobian cost √(6·1.1/0.3)<5 times √(l/H(y)) after cancelling U. Finally the square sum of

    √(l/H(y)) (1+log(4H(y)/(bl)))

has norm ≤10(1+|log b|). Indeed the largest eligible dyadic l≤3H(y) is between 1.5H(y) and 3H(y) if the grid is continued upward. Bound the sum by 3∑_{j≥0}2^(−j)(2+j+|log b|)². This proves (2).

Let c=3·10⁵ F₀ N. Line integration gives ‖a‖₂≤N, ‖∇a‖₂≤N. Use |a−Cₜ a|≤(t/2)∫₀¹ C_{bt}|∇a| db and h≤1. In units of c, the norms ‖√H F* times multiplier‖₂ are ≤3 for r, 4 for |∇V|, 12 for 1−χ and 24 for H|∇χ|.

## Residuals and energy

Set v=χ(u∘T), Pᵢ=χ(π∘T), zero elsewhere. For Rᵢ=10⁸ F₀ N,

    ‖ω div v‖₂ ≤ Rᵢ,
    |∫ A(Dv):Dψ − Pᵢ div ψ + Gψ₃| ≤ Rᵢ ‖∇ψ/ω‖₂,
    ‖qᵢ−∫₀ᴴ vₕ dz‖₂ ≤ h Rᵢ.

Use bed-zero H¹ tests with finite displayed norm. Transfer χψ by T⁻¹ as in proof.md §3.1. The cutoff products are Sobolev by the same local chain rule and cutoff at H→0, using vertical integration and the bounded map derivatives. In the following accounting use √H≥ω and units c. On mapped columns ∇v differs from (∇u)∘T by at most 12+4+24=40 in weighted norm, so divergence costs ≤√3·40. The stress plus pressure tensor has magnitude ≤2F*. The cofactor J DT⁻¹ differs from I by ≤2|∇V|, so its norm is ≤4. By the stress Lipschitz bound, the error against ∇ψ costs ≤40+2(12+2·4), separating the χ pressure exactly. Against ψ/H the cutoff error costs ≤2·4·24, and gravity ≤12+4, since |1−χJ|≤1−χ+|∇V|. Off the mapped set only gravity remains, with ‖√H HG‖₂ there ≤2hG‖a‖₂. Vertical integration gives ‖ψ/(Hω)‖₂≤‖∇ψ/ω‖₂. In total the cost is <Rᵢ. For flux integrate (J−χ)U∘T, using |u∘T|≤HF* and Cauchy–Schwarz in z to get ≤16hc. Off the mapped set the flux is bounded pointwise by 3M H²≤6Mh a.

Now let d=v₁−v₂, P=P₁−P₂, R=2·10⁸ F₀ N, Y=‖ωP‖₂. Write ΔA=A(Dv₁)−A(Dv₂), E²=∫ω² ΔA:Dd. The spectral bounds yield √m Z≤E and ‖ω ΔA‖₂≤E, by averaging the derivative along the segment. Also f≤R. Use the full-vector bound 1.32(Z+R) derived below by vertical integration and the restricted ray inequality on the support of ∇ω. With 1.32 rounded up to 1.5 this gives

    ‖d⊗∇ω‖₂ ≤ (s/2)·1.5(Z+R),   ‖ω∇d‖₂ ≤ 10(Z+R)

by applying Korn to ωd and expanding both sides (9Z+10‖d⊗∇ω‖₂). Products with ω are justified by approximating √min(H,k) from the interior, e.g. √(min(H,k)+τ)−√τ and dominated convergence.

Take the divergence lift B from proof.md §0 on ωP. Its gradient costs √2 Y and symmetric gradient √(3/2) Y by the full-space identity 2‖Dz‖²=‖∇z‖²+‖div z‖² before restriction (or the same Fourier identity on gradients). For z=B(ωP), test with ωz. The extra product costs ≤s√2 Y/2 in the divided gradient norm by vertical integration, with the same bound for the extra divergence. Hence

    (1−s/√2)Y ≤ (√(3/2)+s/√2)E + (√2+s/√2)R,
    Y ≤ 1.31 E + 1.51 R.

Test with ω²d. The derivative of ω² is horizontal and supported where H≤k. In the stress term its product also sees the vertical component of d. Use the stronger combined estimate below, instead of dropping that component:

    ‖1_{H≤k} ω d/H‖₂ ≤ 1.32(Z+R).

Indeed the vertical part costs ≤Z/√2 by integrating z, and √(1.11²+1/2)<1.32. Divergence sees only horizontal displacement. Thus

    E² ≤ 11R(Z+R) + 1.32s E(Z+R) + Y[R+1.11s(Z+R)].

Inserting Z≤E/√m gives a leading coefficient (1.32+1.31·1.11)s/√m≤0.888. The rest is ≤14 RE/√m + 14 R². Consequently E≤130 R/√m (divide through for E>130 R/√m). In the flux use ‖∫dₕ‖₂≤h√(h/k)·1.5(Z+R). Adding hR costs at most 200h√(h/k)R/m. Pair with ∇w and restore L² to obtain (1).

## Scale and limitations

Use physical.md units, ε=0.01, seconds per year Y=31556926, g₀=8927.1 Pa/m, μ₀=10⁻¹⁹ s⁻² and softness A₀=3.1689·10⁻²⁴ Pa⁻³ s⁻¹. With full Frobenius strain and the convention E=A₀|τ|²τ/2 for unregularized deviatoric stress τ, inversion followed by regularization gives 2η=(2/(A₀μ₀))^(1/3)=1.84802·10¹⁴ Pa s. Therefore hG=0.00152440 (Lh in metres) per year. Formula (1) has units m²/yr when M and hG use years.

Assume M=0.5/yr at both endpoints only for scale arithmetic. This exceeds the reported section study sampled base peak but is **not** a certified ceiling. Then m=0.02452285, 0.32√m≈0.05011. With zero extension in a cube the center-to-nearest-face bound is Ls₀/2. At 10 km the old best possible geometric ceiling, using m≤1/3, was 1.67 mm. At this M it is 0.123 mm. With k=h the new slope 0.05 permits **250 m** geometrically. The ceilings do not assert existence of a solution attaining them at that M.

| L (m) | Lh (m) | Lk (m) | sufficient δ (m²/yr, approximate) |
|---:|---:|---:|---:|
| 10000 | 0.00012261423 | same | 9.90·10¹¹ versus old 2.475·10²⁴ |
| 10000 | 250 | same | 3.56·10¹⁸ |
| 6200 | 248 | 3 | 1.98·10¹⁹ (raised cosine geometry only, conditional on M and mixed equations) |

Only the first row compares coefficients on the old class. The last row is a hypothetical **raised cosine**, H=124(1+cos πr) with r running from 0 to 1 over 2490 m. Its maximum slope is 0.15645, but below 6 m the maximum is (248π/4980)√(1−(1−12/248)²)=0.04808. This tests the taper alone. Contact is tangential. The mixed solution, bed extension and strain hypotheses still need proof.

**Review correction.** The section study profile in pairs.py instead uses H=248 cos(πr/2). Its slope magnitude is (248π/4980)√(1−(H/248)²), reaching 0.15645 at transverse contact. Thus it fails the small-height test for every k>0. The last row cannot be applied to section study, even under an assumed strain ceiling.

For comparison, adding δ to the section operator shifts its reported D by δJ/I. For the 4.5 m packet, J/I=(2π/4.5)²+(16/7)(π/36)²=1.96696 m⁻². Orthogonality on 36 m removes the doubled carrier against the squared envelope and its derivative products, and ∫cos⁶ sin²/∫cos⁸=1/7 on the envelope interval. Thus the flat 210 m, 10 µm fine-grid value −0.00534151/yr cancels at about **0.002716 m²/yr**. This is arithmetic on the stored, conditional numerical pairing, neither a continuum lower bound nor a uniform sufficient value. analysis gives no uniform finite frequency or perturbed strain bound. Even the improved theorem is far too conservative to select a practical diffusivity.
