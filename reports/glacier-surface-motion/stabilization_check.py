"""Exact patch identities and scale arithmetic only. No PDE solves or scoring."""

import json
from pathlib import Path

import sympy as s


def patch():
    x = s.Symbol("x", real=True)
    W = x**3 - x
    d = W.diff(x)
    a = 1 / s.sqrt(3)

    def integral(f, r=1):
        return s.integrate(s.expand(f), (x, -r, r))

    def center(f):
        return f - integral(f) / 2

    def adv(f, g):
        return integral(-W * f * s.diff(g, x))

    def extra(f, g):
        return integral(-d * center(f) * center(g) / 2, a)

    y = (1 - x**2) * (1 - 5 * x**2)
    assert center(y) == y
    assert adv(y, y) == integral(d * y**2 / 2) == -s.Rational(256, 3465)
    leak = integral(-d * y / 2)
    assert leak == s.Rational(16, 35)
    assert integral(-d * y / 2, a) != 0
    w = 1 + y / 10
    bad = adv(w, w) + extra(w, w)
    good = adv(center(w), w) + extra(w, w)
    assert bad < 0 < good
    assert s.simplify(good - integral(d * center(w)**2 / 2)
                      + integral(d * center(w)**2 / 2, a)) == 0
    assert adv(center(w), 1) + extra(w, 1) == 0
    assert adv(center(1), w) + extra(1, w) == 0
    print("leak", leak, "uncentered", float(bad), "centered", float(good))
    # Constant Laurent coefficient with x=exp(i*pi*position/36).
    for mode, mass in [(8, 0), (2, s.Rational(9, 4))]:
        carrier = (x**(2*mode) + x**(-2*mode)) / 2
        packet = ((x + 1/x) / 2)**4 * carrier
        assert 36 * s.expand(packet).coeff(x, 0) == mass


def scales():
    path = Path(__file__).parent / "section.json"
    raw = path.read_bytes().replace(b"\r\n", b"\n")
    print("H tilt packet | original, +diffusion, SIA component, direct floor*")
    for row in json.loads(raw)["rows"]:
        if row["ref"] != 8:
            continue
        h, _, tilt = row["case"]
        for label, t in zip(("tiny", "cm", "long"), row["tests"], strict=True):
            rate, corr, ratio = t["rate"], t["epsR"], t["gradient_ratio"]
            assert abs(rate - 0.99 * t["P"] - corr) < 1e-9
            direct = "-" if label == "long" else f"{rate - .495*t['C']:.9f}"
            print(h, tilt, label, f"{rate:.9f}", f"{rate + .002716*ratio:.9f}",
                  f"{corr:.9f}", direct)
            if (h, tilt, label) == (210, 0, "tiny"):
                print("cancel delta", -rate / ratio, "years", -1 / rate,
                      "transport scale", -.495 * t["C"])
    print("* conditional arithmetic for compression correction alone, not a solve")


if __name__ == "__main__":
    patch()
    scales()
