"""Contrôles pour la volatilité implicite en fonction du prix, à strike fixé.
1) x(c) = v(k,c)^2/(2k) vérifie y'/y = -l(x) y, avec y = x', l = f'/f, f = x^(-1/2) exp(-(k/4)(x+1/x)).
2) Pour k < 0 : v(k,c) = v(-k, 1 - e^(-k)(1-c)).
"""
from mpmath import mp, mpf, exp, sqrt, ncdf, findroot, diff
mp.dps = 40


def prix(k, v):
    return ncdf(-k / v + v / 2) - exp(k) * ncdf(-k / v - v / 2)


def vol(k, c):
    a, b = mpf("1e-2"), mpf(30)
    for _ in range(140):
        m = (a + b) / 2
        a, b = (m, b) if prix(k, m) < c else (a, m)
    return (a + b) / 2


for k in (mpf("0.3"), mpf(2)):
    for c in (mpf("0.2"), mpf("0.7")):
        x = lambda t: vol(k, t) ** 2 / (2 * k)
        l = lambda s: -1 / (2 * s) - (k / 4) * (1 - 1 / s ** 2)
        h = mpf(10) ** -9
        x0, y = x(c), (x(c + h) - x(c - h)) / (2 * h)
        y2 = (x(c + h) - 2 * x(c) + x(c - h)) / h ** 2
        print("k=%s c=%s résidu %s" % (k, c, mp.nstr(abs(y2 / y + l(x0) * y) / abs(y2 / y), 3)))
for k, c in ((mpf("-0.4"), mpf("0.5")), (mpf(-1), mpf("0.8"))):
    print("k=%s c=%s écart %s" % (k, c, mp.nstr(abs(vol(k, c) - vol(-k, 1 - exp(-k) * (1 - c))), 3)))
