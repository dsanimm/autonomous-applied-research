"""Check identities and example instances for the two-level storage proof.
Run python verify.py with mpmath 1.3.0 and sympy 1.14.0.
The numerical tests sample stationary points. See proof.md for the
argument covering every revenue maximizer and all stated exponents.
"""
if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")

from fractions import Fraction

import sympy as sp
import mpmath as mp


def check_symbolic_identities():
    print("[1/4] Exact symbolic (SymPy) verification of proof identities...")
    d = sp.Symbol("d", positive=True)
    A, B, M, t, u, r, cd = sp.symbols("A B M t u r c_d", real=True)
    x, eps, k = sp.symbols("x eps k", positive=True)

    # 1a. Derivative of WEL(k) in the original market parameterization
    t1 = x * eps / (1 - x * (1 - eps))
    a = 1 - x
    b = eps * x
    N1 = 1 - k * a
    N2 = (1 - eps) * x + k * b
    psi = (t1 * N1 ** (d + 1) + (1 - t1) * N2 ** (d + 1)) / (d + 1)
    dwel_dk = sp.simplify(-sp.diff(psi, k))
    expected_dwel_dk = sp.simplify(a * t1 * (N1 ** d - N2 ** d))
    assert sp.simplify(dwel_dk - expected_dwel_dk) == 0, "WEL'(k) identity failed"

    # 1b. Identity for d*(M - 1) - 1 > 0 when d > 1
    # Note: (1+A)^d = (1+A)*(1+A)^(d-1) and (1-B)^d = (1-B)*(1-B)^(d-1)
    p1 = sp.Symbol("p1", positive=True)  # represents (1+A)^(d-1)
    p2 = sp.Symbol("p2", positive=True)  # represents (1-B)^(d-1)
    num_M = (1 + A) * p1 - (1 - B) * p2
    den_M = A * p1 + B * p2
    assert sp.expand(num_M - den_M - (p1 - p2)) == 0, "d(M-1)-1 numerator identity failed"

    # 1c. Exact Lagrange separation identity: S = Q(A)/A + Q(-B)/B when F_M(A) = F_M(-B)
    # Use exact algebraic substitution (1+z)^d = (1+z)*(1+z)^(d-1) so SymPy simplifies symbolic d.
    kappa = d * (M - 1) - 1
    F_M = lambda z: (1 + z) ** (d - 1) * (1 + z - d * (M - 1) * z) - 1
    Q = lambda z: (
        cd * ((1 + M * z) ** (d + 1) - 1)
        - ((1 + z) ** (d + 1) - 1)
        + (d + 1) * (1 - cd * M) * z * (1 + z) ** (d - 1) * (1 - kappa * z)
    )
    S = (
        (cd * ((1 + M * A) ** (d + 1) - 1) - ((1 + A) ** (d + 1) - 1)) / A
        + (cd * ((1 - M * B) ** (d + 1) - 1) - ((1 - B) ** (d + 1) - 1)) / B
    )
    sep_diff = sp.simplify(
        sp.expand((Q(A) / A + Q(-B) / B) - (S + (d + 1) * (1 - cd * M) * (F_M(A) - F_M(-B))))
    )
    assert sep_diff == 0, f"Lagrange separation identity failed: {sep_diff}"

    # 1d. Projective change of variables: u = t/(1+t), r = (1 + M*t)/(1+t)
    # Express t = u/(1-u), M = 1 + (r - 1)/u, with positive base (1 - u) > 0
    u_pos = sp.Symbol("u", real=True)
    om_u = sp.Symbol("om_u", positive=True)  # represents 1 - u > 0
    t_sub = u_pos / om_u
    M_sub = 1 + (r - 1) / u_pos
    w = d + 1 - d * r
    # Compute Q(t) * (1 - u)^(d+1) using 1 + t = 1/om_u and 1 + M*t = r/om_u
    Q_div = (
        cd * (r ** (d + 1) - om_u ** (d + 1))
        - (1 - om_u ** (d + 1))
        + (d + 1) * (1 - cd * M_sub) * u_pos * (om_u - kappa.subs(M, M_sub) * u_pos)
    )
    Q_div = sp.simplify(sp.expand(Q_div.subs(om_u, 1 - u_pos)))
    expected_Q_div = sp.expand(
        cd * r ** (d + 1)
        - 1
        - cd * (d + 1) * (r - 1) * w
        + (1 - cd) * ((1 - u_pos) ** (d + 1) + (d + 1) * w * u_pos)
    )
    assert sp.simplify(Q_div - expected_Q_div) == 0, f"Projective identity failed: {sp.simplify(Q_div - expected_Q_div)}"

    # 1e. Endpoint identity at t = 1/kappa: r = (d+1)/d
    r_at_Amax = sp.simplify(((1 + M * (1 / kappa)) / (1 + 1 / kappa)))
    assert sp.simplify(r_at_Amax - (d + 1) / d) == 0, "Endpoint r(A_max) identity failed"

    # 1f. Minimization of h(u) = (1-u)^(d+1) + (d+1)*w*u and simplification to L_d(r)
    w_pos = sp.Symbol("w", positive=True)
    u_star = 1 - w_pos ** (1 / d)
    h = (1 - u) ** (d + 1) + (d + 1) * w_pos * u
    assert sp.simplify(sp.powdenest(sp.diff(h, u).subs(u, u_star), force=True)) == 0, "h'(u_star) != 0"
    h_min = sp.simplify(sp.powdenest(h.subs(u, u_star), force=True))
    L_from_Q = sp.simplify(
        (cd * r ** (d + 1) - 1 - cd * (d + 1) * (r - 1) * w_pos + (1 - cd) * h_min).subs(w_pos, w)
    )
    L_clean = cd * r ** (d + 1) - 1 + (d + 1) * w * (1 - cd * r) - d * (1 - cd) * w ** ((d + 1) / d)
    assert sp.simplify(L_from_Q - L_clean) == 0, "L_d(r) simplification failed"

    # 1g. L_1(r) == 0 identically
    L1 = sp.simplify(L_clean.subs({d: 1, cd: sp.Rational(1, 4)}))
    assert L1 == 0, f"L_1(r) != 0: got {L1}"

    # 1h. Boundary values and derivatives of L_d(r)
    cd_expr = (d / (d + 1)) ** (d + 1)
    L_full = L_clean.subs(cd, cd_expr)
    assert sp.simplify(L_full.subs(r, 1)) == 0, "L_d(1) != 0"
    assert sp.simplify(L_full.subs(r, (d + 1) / d)) == 0, "L_d((d+1)/d) != 0"

    Lp = sp.diff(L_clean, r)
    assert sp.simplify(Lp.subs(r, 1)) == 0, "L_d'(1) != 0"

    # Rewrite in positive base symbols r_pos, w_pos so SymPy combines symbolic exponents exactly
    r_pos = sp.Symbol("r_pos", positive=True)
    Lpp_w = sp.diff(L_clean, r, 2).subs(r, r_pos)
    g_w = (cd * r_pos ** (d - 1) + 2 * cd - (1 - cd) * (d + 1 - d * r_pos) ** ((1 - d) / d))
    # Replace (d + 1 - d*r_pos) by positive symbol w_pos
    Lpp_sub = Lpp_w.subs(d + 1 - d * r_pos, w_pos)
    g_sub = g_w.subs(d + 1 - d * r_pos, w_pos)
    assert sp.simplify(sp.powsimp(Lpp_sub - d * (d + 1) * g_sub, combine="exp")) == 0, "L_d''(r) != d(d+1)g(r)"

    gp_w = sp.diff(g_w, r_pos).subs(d + 1 - d * r_pos, w_pos)
    gp_expected = (d - 1) * (cd * r_pos ** (d - 2) - (1 - cd) * w_pos ** ((1 - 2 * d) / d))
    assert sp.simplify(sp.powsimp(gp_w - gp_expected, combine="exp")) == 0, "g'(r) identity failed"

    print("      All 8 symbolic identities verified exactly.")


def check_base_cases_and_threshold():
    print("[2/4] Exact rational & interval-arithmetic check of d in {2,3,4} and d >= 5...")
    # Exact rational check for d = 5: 3 * (5/6)^6 - 1 = 219 / 46656 > 0
    c5 = Fraction(5, 6) ** 6
    margin5 = 3 * c5 - 1
    assert margin5 == Fraction(219, 46656) and margin5 > 0, "3*c_5 - 1 check failed"
    print(f"      Exact rational d=5 threshold: 3*(5/6)^6 - 1 = {margin5} > 0.")

    # Interval-arithmetic certification of secant lower bound lb_d(r) > 0 on [0, 1] for d in {2, 3, 4}
    # lb_d(r) = c_d * r^(d-1) + 2*c_d - (1 - c_d)*((1 - r)*(d+1)^(1/d - 1) + r)
    # Note: lb_d(r) is convex on [0, 1] for d >= 2.
    mp.iv.dps = 50
    for d_int in [2, 3, 4]:
        d = mp.iv.mpf(d_int)
        cd = (d / (d + 1)) ** (d + 1)
        alpha = (d + 1) ** (mp.iv.mpf(1) / d - 1)
        if d_int == 2:
            # Linear in r: check both endpoints r=0 and r=1
            v0 = 2 * cd - (1 - cd) * alpha
            v1 = 3 * cd - (1 - cd)
            assert v0.a > 0 and v1.a > 0, f"d=2 secant lower bound failed: {v0}, {v1}"
            min_lb = min(v0.a, v1.a)
        else:
            # Strictly convex on [0, 1]; unique stationary point r* = ((1-cd)*(1-alpha) / ((d-1)*cd))^(1/(d-2))
            r_star = ((1 - cd) * (1 - alpha) / ((d - 1) * cd)) ** (mp.iv.mpf(1) / (d - 2))
            assert r_star.a > 0 and r_star.b < 1, f"d={d_int}: r* not in (0,1): {r_star}"
            val_star = cd * (r_star ** (d - 1)) + 2 * cd - (1 - cd) * ((1 - r_star) * alpha + r_star)
            assert val_star.a > 0, f"d={d_int}: lb(r*) not strictly positive: {val_star}"
            min_lb = val_star.a
        print(f"      d={d_int}: positive lower bound, approximately {float(min_lb):.6f}")


def check_Ld_interval_arithmetic():
    print("[3/4] Interval checks of curvature signs on selected degrees and subintervals...")
    mp.iv.dps = 50
    # Verify g(r) > 0 on [0, 1] and g'(r) < 0 on [1, (d+1)/d - 1e-6] via interval subdivision
    for d_int in [2, "2.25", "2.75", 3, "3.5", 4, "4.75", 5, 10, 20]:
        d = mp.iv.mpf(d_int)
        cd = (d / (d + 1)) ** (d + 1)
        # Subdivide [0, 1] into 20 intervals and verify g(I) > 0 on every subinterval
        for j in range(20):
            r_iv = mp.iv.mpf([j / 20.0, (j + 1) / 20.0])
            w_iv = d + 1 - d * r_iv
            g_iv = cd * (r_iv ** (d - 1)) + 2 * cd - (1 - cd) * (w_iv ** (mp.iv.mpf(1) / d - 1))
            assert g_iv.a > 0, f"g(r) <= 0 for d={d_int} on {r_iv}: {g_iv}"
        # Subdivide [1, (d+1)/d - 1e-6] into 20 intervals and verify g'(I) < 0 on every subinterval
        r_hi = 1.0 + 1.0 / float(d_int) - 1e-6
        for j in range(20):
            a_j = 1.0 + (r_hi - 1.0) * j / 20.0
            b_j = 1.0 + (r_hi - 1.0) * (j + 1) / 20.0
            r_iv = mp.iv.mpf([a_j, b_j])
            w_iv = d + 1 - d * r_iv
            gp_iv = (d - 1) * (cd * (r_iv ** (d - 2)) - (1 - cd) * (w_iv ** (mp.iv.mpf(1) / d - 2)))
            assert gp_iv.b < 0, f"g'(r) >= 0 for d={d_int} on {r_iv}: {gp_iv}"
    print("      Curvature checks passed for six integer and four noninteger degrees.")


def check_heldout_market_instances():
    print("[4/4] Stationary points in the original market model at 100-digit working precision...")
    mp.mp.dps = 100
    # Fixed (d, x, eps) grid covering small/medium/large d and interior + boundary (x, eps)
    ds = [1, 2, "2.25", "2.75", 3, "3.5", 4, "4.75", 5, 7, 10, 25, 50, 100]
    xs = [mp.mpf("1e-5"), mp.mpf("0.01"), mp.mpf("0.1"), mp.mpf("0.35"), mp.mpf("0.7"), mp.mpf("0.99")]
    epss = [mp.mpf("1e-5"), mp.mpf("0.2"), mp.mpf("0.6"), mp.mpf("1.0")]

    total = 0
    max_excess = mp.mpf("-1e100")
    for d_int in ds:
        d = mp.mpf(d_int)
        cd = (d / (d + 1)) ** (d + 1)
        poa_bound = 1 / (1 - cd)
        for x in xs:
            for eps in epss:
                t1 = x * eps / (1 - x * (1 - eps))
                a = 1 - x
                b = eps * x
                # Solve REV'(k) = 0 in (0, 1) via 300 steps of bisection (100-digit working precision)
                def rev_prime(k):
                    n1 = 1 - k * a
                    n2 = (1 - eps) * x + k * b
                    return (n1 ** d - n2 ** d) - d * k * (a * n1 ** (d - 1) + b * n2 ** (d - 1))

                lo, hi = mp.mpf("0"), mp.mpf("1")
                for _ in range(300):
                    mid = (lo + hi) / 2
                    if rev_prime(mid) > 0:
                        lo = mid
                    else:
                        hi = mid
                k_star = (lo + hi) / 2

                def wel(k):
                    n1 = 1 - k * a
                    n2 = (1 - eps) * x + k * b
                    psi0 = t1 + (1 - t1) * ((1 - eps) * x) ** (d + 1)
                    psik = t1 * (n1 ** (d + 1)) + (1 - t1) * (n2 ** (d + 1))
                    return psi0 - psik

                poa = wel(mp.mpf("1")) / wel(k_star)
                excess = poa - poa_bound
                if excess > max_excess:
                    max_excess = excess
                assert excess <= mp.mpf("1e-70"), (
                    f"Violation at d={d_int}, x={x}, eps={eps}: poa={poa}, bound={poa_bound}"
                )
                total += 1
    print(f"      All {total} stationary point checks passed with additive tolerance 1e-70")
    print(f"      (max(PoA - bound) = {float(max_excess):+.3e}).")


if __name__ == "__main__":
    check_symbolic_identities()
    assert 16**2 * 3 > 19**2 * 2 and 20 > 19
    check_base_cases_and_threshold()
    check_Ld_interval_arithmetic()
    check_heldout_market_instances()
    print("ALL VERIFICATION CHECKS PASSED.")
