"""Sharp noise/transmittance bound for lossless multilayers (see proof.md)."""
import numpy as np
from math import pi, atan, log, sqrt, cosh, acosh, tan, cos, sin
from scipy.optimize import brentq, minimize_scalar
TP = 2*pi
# state: E=r cos th, E'/k0=-r sin th ; t=tan th; material (n,c); cost phi=sum c_j d_j/lambda0
def Phi(n, c, lam, th):
    """primitive in theta of g=[(n^2-1) s c - lam c/2pi]/(s^2+n^2 c^2), continuous on R"""
    m = round(th/pi); u = th-m*pi
    s, co = sin(u), cos(u)
    return -0.5*log(s*s+n*n*co*co) - lam*c/(TP*n)*(np.arctan2(s, n*co)+m*pi)
def g(n, c, lam, th):
    s, co = sin(th), cos(th)
    return ((n*n-1)*s*co-lam*c/TP)/(s*s+n*n*co*co)
def End(q, th): return 0.5*log(q*cos(th)**2+sin(th)**2/q)
def quad_th(a, b, c):
    """theta in (-pi/2,pi/2] with a t^2+b t+c=0"""
    if abs(a) < 1e-14: return sorted([atan(-c/b), pi/2])
    d = b*b-4*a*c
    if d < 0: return []
    r = sqrt(d); q = -0.5*(b+(r if b >= 0 else -r))
    return sorted([atan(q/a), atan(c/q)]) if q != 0 else [0.]
def crossings(m1, m2, lam):
    mu = lam/TP; (n1, c1), (n2, c2) = m1, m2
    return quad_th(mu*(c1-c2), n2**2-n1**2, mu*(c1*n2**2-c2*n1**2))
class Env:
    """upper envelope over materials for given lam; W = primitive of max_j g_j from -pi/2"""
    def __init__(s, mats, lam):
        s.m, s.lam = mats, lam
        cuts = {-pi/2, pi/2}
        for i in range(len(mats)):
            for j in range(i): cuts |= {x for x in crossings(mats[i], mats[j], lam) if -pi/2 < x < pi/2}
        cuts = sorted(cuts); s.seg = []; w = 0.
        for a, b in zip(cuts, cuts[1:]):
            mid = (a+b)/2; j = max(range(len(mats)), key=lambda j: g(*mats[j], lam, mid))
            s.seg.append((a, b, j, w)); w += Phi(*mats[j], lam, b)-Phi(*mats[j], lam, a)
        s.G = w
    def W(s, th):
        N = int(np.floor((th+pi/2)/pi)); u = th-N*pi
        for a, b, j, w in s.seg:
            if u <= b+1e-15: return N*s.G+w+Phi(*s.m[j], s.lam, u)-Phi(*s.m[j], s.lam, a)
    def crit(s, q):
        """candidates for extrema of W+End(q) in one period"""
        c = [a for a, *_ in s.seg]
        for (n, cc) in s.m: # (t+mu c)/(t^2+n^2)=t/(t^2+q^2)
            c += quad_th(s.lam/TP*cc, q*q-n*n, s.lam/TP*cc*q*q)
        return c
    def ends(s, n0, ns):
        A = lambda th: s.W(th)+End(ns, th); B = lambda th: s.W(th)+End(n0, th)
        return A, B
def best_period(env, n0, ns, ab, af=None):
    """max of A over [ab,ab+pi) and min of B over [af,af+pi)"""
    if af is None: af = ab
    A, B = env.ends(n0, ns); w = pi*(1-1e-13)
    f = lambda L, x0: [x-pi*np.floor((x-x0)/pi) for x in L]+[x0, x0+w]
    b = max(f(env.crit(ns), ab), key=A); a = min(f(env.crit(n0), af), key=B)
    return A(b), b, B(a), a
def lam_star(mats):
    return brentq(lambda l: Env(mats, l).G, 1e-9, 50, xtol=1e-15, rtol=1e-14)
def design(env, thf, thb):
    """layers (material index, d/lambda0) front to back"""
    out = []; M = range(int(np.floor((thf+pi/2)/pi)), int(np.floor((thb+pi/2)/pi))+1)
    for k in M:
        for a, b, j, _ in env.seg:
            x, y = max(a+k*pi, thf), min(b+k*pi, thb)
            if y > x:
                n = env.m[j][0]; ph = lambda th: np.arctan2(sin(th-round(th/pi)*pi), n*cos(th-round(th/pi)*pi))+round(th/pi)*pi
                d = (ph(y)-ph(x))/(TP*n)
                if out and out[-1][0] == j: out[-1][1] += d
                else: out.append([j, d])
    return out
def trans(nd, n0, ns):
    """independent: standard characteristic matrix. nd=[(n,d/lambda0)] front to back"""
    M = np.eye(2, dtype=complex)
    for n, d in nd:
        p = TP*n*d; M = M@np.array([[cos(p), 1j*sin(p)/n], [1j*n*sin(p), cos(p)]])
    B = M[0, 0]+ns*M[0, 1]; C = M[1, 0]+ns*M[1, 1]
    return 4*n0*ns/abs(n0*B+C)**2
