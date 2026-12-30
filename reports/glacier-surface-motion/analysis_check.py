"""Exact local checks for analysis.md. No solver, baseline imports or stored results."""

import sympy as s


def zero(expr):
    assert s.cancel(expr) == 0, expr


def transport():
    x, y, z, t = s.symbols("x y z t")
    for hor in ([x], [x, y]):
        coords = [*hor, z]
        bump = x**2 + (x * y if y in hor else 0)
        v = s.Matrix([0] * len(hor) + [bump * z**2])
        u = s.Matrix(
            [x * z]
            + ([y * x] if y in hor else [])
            + [-(z**2) / 2 - (x * z if y in hor else 0)]
        )
        jac = s.eye(len(coords)) + t * v.jacobian(coords)
        pulled = jac * u / jac.det()
        zero((pulled.jacobian(coords) * jac.inv()).trace())
        normal = s.Matrix([-t * bump.diff(i) for i in hor] + [1])
        zero((normal.dot(pulled) - u[-1]).subs(z, 1))
        b = (
            u.jacobian(coords) * v
            - v.jacobian(coords) * u
            + v.jacobian(coords).trace() * u
        )
        for e in pulled.diff(t).subs(t, 0) - u.jacobian(coords) * v + b:
            zero(e)
        zero(b.jacobian(coords).trace())
        zero((b[-1] + sum((u[j] * bump).diff(i) for j, i in enumerate(hor))).subs(z, 1))
    # A compressive trace on [-1,1]. The normal rotation halves the transport term.
    w = (1 - x**2) ** 2
    zero(s.integrate((-x * w).diff(x) * w + w**2 / 2, (x, -1, 1)))
    assert s.integrate(-(w**2), (x, -1, 1)) < s.integrate(-(w**2) / 2, (x, -1, 1))
    E = s.diag(1, -1, -1)
    assert (2 * E[:, 0] - E.trace() * s.eye(3)[:, 0]).dot(s.eye(3)[:, 0]) == 3
    assert 12 * s.sqrt(3) * (1 + 1e-6) / (1 - 12 * s.sqrt(3) * 1e-6) < 32
    print("Piola (two dimensions and three), half factor and Korn correction OK")


def ripple():
    # Solve for the normal mode via its decaying root recurrence, viscosity one.
    c, l, a, b, m = s.symbols("c l a b m")
    zero(
        (l**2 - 2 * c * l + 1) * (l**2 + 2 * c * l + 1)
        - (l**4 + (2 - 4 * c**2) * l**2 + 1)
    )
    g = [a, b]
    for _ in range(4):
        g.append(2 * c * g[-1] - g[-2])
    sol = s.solve([g[2] + g[0], g[3] + (1 - 4 * c**2) * g[1] - 1], [a, b])
    zero(sol[a] + 1 / (2 * c))
    zero(sol[b])
    zero(g[4] + (2 - 4 * c**2) * g[2] + g[0])
    # Keep the two phase derivatives separate from envelope derivatives.
    x, y, z, k = s.symbols("x y z k")
    amp, cut = s.Function("A")(x, y), s.Function("cut")(z)

    def dx(f):
        return f.diff(x) + s.I * k * f

    def dz(f):
        return f.diff(z) + k * f.diff(fast)

    fast = s.Symbol("fast")
    profile = s.Function("G")(fast)
    psi = amp * cut * profile / (s.I * k**2)
    v = s.Matrix([dz(psi), 0, -dx(psi)])
    jac = s.Matrix.hstack(dx(v), v.diff(y), dz(v))
    zero(jac.trace())
    leading = (jac + jac.T).applyfunc(lambda f: f.expand().coeff(k, 0) / 2)
    zero(leading[0, 0] - amp * cut * profile.diff(fast))
    zero(2 * s.I * leading[0, 2] - amp * cut * (profile.diff(fast, 2) + profile))
    assert all(e == 0 for e in leading[:, 1])
    # Complex phase exp(i k x). Include transverse stress in three dimensions.
    for diag in ([a, -a], [a, b, -a - b]):
        strain = s.diag(*diag)
        vel = s.zeros(len(diag))
        vel[0, 0], vel[-1, -1] = g[1], -g[1]
        vel[0, -1] = vel[-1, 0] = (g[2] + g[0]) / (2 * s.I)
        stress = 2 * (vel - s.Rational(2, 3) * (strain * vel).trace() * strain / m)
        r = 1 - (diag[0] - diag[-1]) ** 2 / (3 * m)
        zero(stress[0, 0] - stress[-1, -1] - 4 * r * g[1])
        zero(stress[0, -1] * s.I - g[2] - g[0])
        if len(diag) == 3:
            assert stress[1, 0] == stress[1, 2] == 0
    # Nonflat slope d gives a quadratic contribution even for n=3.
    d, t = s.symbols("d t")
    zero(s.expand(t * ((d + t) ** 3 - d**3)).coeff(t, 2) - 3 * d**2)
    print("Glen stress, ripple traction including c=1 and slope control OK")


def slab():
    # Solve directly for vertical velocity and pressure from horizontal balance.
    z, k, X = s.symbols("z k X", nonzero=True)
    a, b, c, d = s.symbols("a b c d")
    w = (a + b * z) * s.exp(k * z) + (c + d * z) * s.exp(-k * z)
    p = w.diff(z, 3) / k**2 - w.diff(z)
    zero((p.diff(z) - w.diff(z, 2) + k**2 * w).expand())

    def top(f):
        return f.subs(z, 1).subs(s.exp(k), X)

    eq = [
        w.subs(z, 0),
        w.diff(z).subs(z, 0),
        top(w.diff(z, 2) + k**2 * w),
        top(2 * w.diff(z) - p) + 1,
    ]
    sol = s.solve(eq, [a, b, c, d], dict=True)[0]
    zero(-top(w.diff(z)).subs(sol) - k**2 / (2 * ((X + 1 / X) ** 2 / 4 + k**2)))
    # Hydrostatic control with a flat base: the normal response has stabilizing sign.
    zero(
        -top(w).subs(sol)
        - ((X**2 - X**-2) / 4 - k) / (2 * k * ((X + 1 / X) ** 2 / 4 + k**2))
    )
    print("Slab no slip, full traction, divergence and vertical multipliers OK")


def edge():
    # Stream function r^(l+1) F. Use independent sine/cosine angles A=l*theta, B=theta.
    l, A, B = s.symbols("l A B")

    def deriv(f):
        return l * f.diff(A) + f.diff(B)

    def at_bed(f):
        return f.subs({A: 0, B: 0})

    cols = []
    for f in (s.sin(A) * s.sin(B), s.sin(A) * s.cos(B) - l * s.cos(A) * s.sin(B)):
        assert at_bed(f) == at_bed(deriv(f)) == 0
        lap = deriv(deriv(f)) + (l + 1) ** 2 * f
        assert s.expand(deriv(deriv(lap)) + (l - 1) ** 2 * lap) == 0
        cols.append(
            s.Matrix(
                [
                    deriv(deriv(f)) + (1 - l**2) * f,
                    -2 * l * (l - 1) * deriv(f) - deriv(lap),
                ]
            )
        )
    M = s.Matrix.hstack(*cols)
    zero(at_bed(M.det()) + 4 * l**2 * (l**2 - 1))
    det = s.expand(M.det()).subs(
        {s.cos(B) ** 2: 1 - s.sin(B) ** 2, s.sin(A) ** 2: 1 - s.cos(A) ** 2}
    )
    zero(det - at_bed(M.det()) * (s.cos(A) ** 2 - l**2 * s.sin(B) ** 2))
    # Direct first-order equations with no singular normalization at exceptional l.
    for n, stresses in [
        (0, [[s.cos(B), s.sin(B)], [-s.sin(B), s.cos(B)]]),
        (1, [[s.cos(2 * B), 0], [-s.sin(2 * B), 1]]),
    ]:
        N = s.Matrix(stresses)
        assert N.subs(B, 0) == s.eye(2)
        assert s.trigsimp(N.det() - (s.cos(n * B) ** 2 - n**2 * s.sin(B) ** 2)) == 0
        for j in range(2):
            shear, normal = N[:, j]
            assert normal.diff(B) == -(n + 1) * shear
            assert (
                s.simplify(
                    shear.diff(B)
                    + (n - 1) * normal
                    + 4 * n**2 * s.integrate(shear, (B, 0, B))
                )
                == 0
            )
    assert 1 - (3 * s.Rational(22, 7) / 16) ** 2 / 2 > 3 * s.Rational(22, 7) / 16
    assert (s.cos(B) ** 2 - s.sin(B) ** 2).subs(B, s.pi / 4) == 0
    print("Edge determinant, exceptional exponents, strip bound and pi/4 failure OK")


def revolution():
    R, z = s.symbols("R z", positive=True)
    a, w, P, h = [s.Function(n)(R, z) for n in ("a", "w", "P", "h")]
    u = s.Matrix([a, w])
    J = u.jacobian([R, z])
    tau = J + J.T - P * s.eye(2)

    def minus_div(T):
        return -T[:, 0].diff(R) - T[:, 1].diff(z)

    extra = -(tau[:, 0] - s.Matrix([2 * a / R - P, 0])) / R
    for e in (
        extra
        + u.diff(R) / R
        - s.Matrix([a / R**2, 0])
        + s.Matrix([a / R]).jacobian([R, z]).T
    ):
        zero(e)
    for e in (
        minus_div(h * tau) - h * minus_div(tau) + tau * s.Matrix([h.diff(R), h.diff(z)])
    ):
        zero(e)
    print("Cylindrical correction and scaled stress product rule OK")


if __name__ == "__main__":
    transport()
    ripple()
    slab()
    edge()
    revolution()
