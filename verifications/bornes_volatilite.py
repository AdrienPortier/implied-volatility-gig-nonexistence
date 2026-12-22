"""Contrôle numérique du théorème 1.2 (bornes de la volatilité implicite). Illustration : rien n'est utilisé dans les preuves.

1. identités et inégalités de la preuve sur une grille (concavité, convexité, theta, premier point) ;
2. encadrement L(w) <= v <= U(w) et formule de la longueur, pour des points w quelconques ;
3. les mêmes bornes écrites avec le prix relatif, pour des strikes K < F et K > F ;
4. lignes « volatilité implicite » du tableau des étapes ;
5. plus grand écart relatif sur tous les prix, pour plusieurs strikes.
"""
import os
import random
import sys
import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures"))
from make_figures import Phi, bornes_iv, depart, encadrement, mills, prix_mp, volatilite  # noqa: E402

mp.mp.dps = 80
random.seed(1)


def preuve():
    n = 0
    for e in range(-12, 5):
        k = mp.mpf(10) ** (mp.mpf(e) / 2) if e > -12 else mp.mpf(0)
        for j in range(-60, 41):
            v = volatilite(k, mp.mpf(j) / 4) if k > 0 else mp.mpf(j + 61) / 8
            a, b = -k / v + v / 2, k / v + v / 2
            m1, m2 = mills(-a) - mills(b), mills(a) + mills(b)
            d1, d2 = 1 + a * b / v * m1, a * b / v * m2 - 1
            assert d1 > 0 > d2                                        # log c concave, -log(1-c) convexe
            c, q, vega, x, y = prix_mp(k, v)
            t = c * (1 + q * x * y / (v * vega))
            assert 0 < t < 1 and abs(t + c * d2) < mp.mpf(10) ** -50 * abs(c) + mp.mpf(10) ** -60
            if mp.mpf(10) ** -30 < c < 1 - mp.mpf(10) ** -30:
                h = v * mp.mpf(10) ** -20
                assert abs((prix_mp(k, v + h)[0] - prix_mp(k, v - h)[0]) / (2 * h) / vega - 1) < mp.mpf(10) ** -15
                w0 = depart(k, c) if k > 0 else 2 * mp.sqrt(2) * mp.erfinv(c)
                assert w0 <= v * (1 + mp.mpf(10) ** -40)
            n += 1
    print("preuve : %d points, aucun échec" % n)


def quelconque():
    n = 0
    for _ in range(4000):
        k = mp.mpf(10) ** random.uniform(-4, 2)
        v = volatilite(k, mp.mpf(random.uniform(-9, 5)))
        w = v * mp.mpf(10) ** random.uniform(-.5, .5)
        c, r = prix_mp(k, v)[:2]
        p, q, vega = prix_mp(k, w)[:3]
        if min(p, q, c, r) < mp.mpf(10) ** -25:
            continue
        L, U = w + p / vega * mp.log(c / p), w + q / vega * mp.log(q / r)
        assert L < v < U
        kl = (p * mp.log(p / c) + q * mp.log(q / r)) / vega
        assert abs((U - L) / kl - 1) < mp.mpf(10) ** -20 and kl <= (p - c) ** 2 / (c * r * vega)
        # strikes K < F : v(k, c) = v(-k, 1 - e^{-k}(1 - c))
        c2 = Phi(k / v + v / 2) - mp.exp(-k) * Phi(k / v - v / 2)
        assert abs(1 - mp.exp(k) * (1 - c2) - c) < mp.mpf(10) ** -70 * mp.exp(k)
        n += 1
    print("points quelconques : %d cas, aucun échec" % n)


def tous_les_strikes():
    n = [0, 0]
    for _ in range(3000):
        k = mp.mpf(random.uniform(-4, 4))
        v = mp.mpf(10) ** random.uniform(-1, .8)
        w = v * mp.mpf(10) ** random.uniform(-.4, .4)
        cmin = max(mp.mpf(0), 1 - mp.exp(k))
        c, p = [(Phi(-k / x + x / 2) - mp.exp(k) * Phi(-k / x - x / 2) - cmin) / (1 - cmin) for x in (v, w)]
        if min(c, 1 - c, p, 1 - p) < mp.mpf(10) ** -20:
            continue
        vega = mp.npdf(-k / w + w / 2) / (1 - cmin)
        L, U = w + p / vega * mp.log(c / p), w + (1 - p) / vega * mp.log((1 - p) / (1 - c))
        assert L < v < U
        e = mp.exp(abs(k))
        d = mp.sqrt(2) * mp.erfinv(2 * c * (c + e) / (2 * c + e - 1) - 1)
        assert d + mp.sqrt(d * d + 2 * abs(k)) <= v * (1 + mp.mpf(10) ** -20)
        assert 0 < p * (1 + (1 - p) * (k * k / w ** 2 - w * w / 4) / (w * vega)) < 1
        n[k < 0] += 1
    print("prix relatif : %d cas avec K > F, %d cas avec K < F, aucun échec" % tuple(n))


def tableau():
    k, c = mp.log(mp.mpf("1.2")), mp.mpf("0.05")
    print("K/F = 1.2, c = 0.05 : w0 =", mp.nstr(depart(k, c), 12))
    for n, (x, y) in enumerate(encadrement(k, c, 4), 1):
        print(n, mp.nstr(x, 22), mp.nstr(y, 22), mp.nstr(y / x - 1, 3))
    print("connues :", [mp.nstr(y / x - 1, 3) for x, y in bornes_iv(k, c)])


def pire(k, pas, a0, a1, cmin=0):
    m = [mp.mpf(0)] * 4
    a = mp.mpf(a0)
    while a <= a1:
        c = prix_mp(k, volatilite(k, a))[0]
        if c >= cmin:
            for i, (x, y) in enumerate(encadrement(k, c, 4)):
                m[i] = max(m[i], y / x - 1)
        a += pas
    return [mp.nstr(x, 4) for x in m]


if __name__ == "__main__":
    preuve()
    quelconque()
    tous_les_strikes()
    tableau()
    for k in ("1e-6", "1e-3", "0.1", "1", "10"):
        print("k =", k, "plus grand écart, tous les prix :", pire(mp.mpf(k), mp.mpf(".1"), -10, 2),
              "| c >= 0,001 :", pire(mp.mpf(k), mp.mpf(".25"), -10, 5, mp.mpf("0.001")))
