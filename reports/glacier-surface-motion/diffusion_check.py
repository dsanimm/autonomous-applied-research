"""Arithmetic only for diffusion.md. No PDE solve or empirical scoring."""
from fractions import Fraction as Q
from math import pi, sqrt


def bounds():
    s, S = Q(1, 20), Q(1, 5)
    # Flat Korn at Y/X >= sqrt(8), using the increasing ratio (Y-X)^2/(X^2+Y^2).
    assert (Q(28, 10) - 1)**2 / (2 * (1 + Q(28, 10)**2)) > Q(1, 9)
    assert 3 * (1 + S) / (1 - 3*S) == 9
    assert (1 + S) / (1 - S) == Q(3, 2)
    a, b = Q(111, 100), Q(132, 100)
    assert (1 + s) / (1 - s) < a and a*a + Q(1, 2) < b*b
    # Moment kernels, cylinder and dyadic sums, with 1.415 > sqrt(2).
    root2 = Q(1415, 1000)
    assert root2**2 > 2
    assert 12 * Q(3, 2) == 18 and 2 * 16 * Q(3, 2) == 48
    assert root2 * 48 * 7 * 10 + 10 < 6000 and root2 * 18 * 7 * 2 < 6000
    assert 6 * Q(11, 10) / Q(3, 10) < 5**2
    assert 3 * (4*2 + 4*2 + 6) < 10**2
    c = 6000 * 5 * 10
    assert (40 + 2*(12 + 2*4) + 2*4*24 + 12+4)*c + 2 < 10**8
    assert 2*40*c < 10**8 and 16*c + 6 < 10**8
    # Pressure, energy and final flux. Use sqrt(m) <= 1.
    p, q, t = Q(131, 100), Q(151, 100), s*root2/2
    assert Q(1225, 1000)**2 > Q(3, 2)
    assert (Q(1225, 1000) + t)/(1-t) < p and (root2 + t)/(1-t) < q
    assert 9 + 10*s*Q(3, 4) < 10 and 10 + s*b < 11
    loss = (b + p*a)*Q(32, 100)
    assert loss < Q(888, 1000)
    assert 11 + s*b + p*(1+s*a) + q*s*a < 14 and 11 + q*(1+s*a) < 14
    assert Q(888, 1000) + Q(14, 130) + Q(14, 130**2) < 1
    assert 1 + Q(3, 2)*131 < 200 and 200 * 2 * 10**8 == 4*10**10
    print("rational bounds passed, leading loss", float(loss))


def scales():
    year, mu, softness = 31556926, 1e-19, 3.1689e-24
    strain = 0.5
    m = (1 + (strain/year)**2/mu)**(-1/3)/3
    twice_eta = (2 / (softness * mu))**(1/3)
    rate = 8927.1 * year / twice_eta
    print("m, 2 eta, annual rate per metre", m, twice_eta, rate)
    assert 0.05 < 0.32*sqrt(m) < 0.051
    old_h = 5000*m/1e6
    print("old ceiling (m) at zero and assumed strain", 5000/3e6, old_h)
    for length, height, k in [(10000, old_h, old_h), (10000, 250, 250), (6200, 248, 3)]:
        common = 0.99 * length * height * (strain + height*rate)/m
        print(length, height, k, "new (m^2/yr)", 4e10*sqrt(height/k)*common)
        if height == old_h:
            print("old at same height", 1e23*common)
    peak = 248*pi/(2*2490)
    margin = peak*sqrt(1-(1-2*6/248)**2)
    assert margin < 0.05 < peak < 0.2
    contact_min = peak*sqrt(1-(6/248)**2)
    assert contact_min > 0.15
    print("raised cosine peak and margin maximum", peak, margin, "section margin minimum", contact_min)
    ratio = (2*pi/4.5)**2 + (16/7)*(pi/36)**2
    print("J/I, cancellation (m^2/yr)", ratio, 0.00534151/ratio)


if __name__ == "__main__":
    bounds()
    scales()
