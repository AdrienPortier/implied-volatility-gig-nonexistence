"""Contrôles numériques et symboliques de l'article (aucun rôle dans les preuves).

Notations de l'article : x(omega) quantile, D = d/d omega, Lambda = D(f(x,omega))/f,
    g_0 = 0,  g_{j+1} = D g_j + Lambda g_j - c_j(x) D x,  somme a_j g_j = R(x).          (*)
1. Équation (*) pour GIG(p, omega, omega).
2. Volatilité implicite : c'est un quantile de GIG(1/2, 1, u^2), et (*) reste vraie pour k < 0.
3. Loi gamma : x_alpha(p) = h + h^2/(p+1) + O(h^3), h = (alpha Gamma(1+p))^{1/p}, quand p -> 0.
4. Inverse gaussienne : bornes rationnelles (polynômes P_c, signes), puis encadrement après n étapes, largeur < 10^{-2 * 3^n}.
5. GIG, p > 0 : |arg f| < pi/2 sur le disque, p - 1/3 < q < p, formule intégrale.
6. Loi gamma et GIG : encadrement après n étapes, erreurs de la borne supérieure <= eps^(3^(n-1)) si p >= 1.
Durée : environ une minute.
"""
import numpy as np
import sympy as sp
from mpmath import (cosh, erfc, erfinv, exp, expjpi, factorial, findroot, gamma, hyp1f1, log, lu_solve, matrix, mp, mpf,
                    nstr, quad, sqrt)
from numpy.polynomial.legendre import leggauss

mp.dps = 40
ncdf = lambda x: erfc(-x / sqrt(2)) / 2

# ------------------------------------------------------------------ 1
w, x = sp.symbols("omega x")
X = sp.Function("X")(w)


def equation(S, sigma, a, R):
    """Somme a_j g_j - R(x), après contrôle de l'identité somme a_j c_j = R' + l_x R."""
    n = len(a) - 1
    lx, lw = sp.diff(S, x) + sp.S(sigma) / x, sp.diff(S, w)
    c = [sp.Integer(1)]
    for _ in range(n):
        c.append(sp.expand(sp.diff(c[-1], w) + lw * c[-1]))
    assert sp.simplify(sum(s * t for s, t in zip(a, c)) - sp.diff(R, x) - lx * R) == 0
    Lam = (lw + lx * sp.diff(X, w)).subs(x, X)
    g = [sp.Integer(0)]
    for j in range(n):
        g.append(sp.diff(g[-1], w) + Lam * g[-1] - c[j].subs(x, X) * sp.diff(X, w))
    return sum(s * t for s, t in zip(a, g)) - R.subs(x, X)


def residu(e, n, quantile, w0):
    """Valeur de e en w0, les dérivées du quantile étant calculées par interpolation."""
    h, m = mpf("0.02"), 6
    A, b = matrix(2 * m + 1), matrix([quantile(w0 + h * j) for j in range(-m, m + 1)])
    for i in range(2 * m + 1):
        for j in range(2 * m + 1):
            A[i, j] = mpf(i - m) ** j
    co = lu_solve(A, b)
    d = sp.symbols("d0:%d" % (n + 1))
    for j in range(n, 0, -1):
        e = e.subs(sp.Derivative(X, (w, j)), d[j])
    return sp.lambdify((w,) + d, e.subs(X, d[0]), "mpmath")(w0, *[co[j] * factorial(j) / h ** j for j in range(n + 1)])


def quantile_num(f, pts, y0, alpha):
    def q(ww):
        tot = quad(lambda t: f(t, ww), pts)
        return findroot(lambda y: quad(lambda t: f(t, ww), [t for t in pts if t < y] + [y]) - alpha * tot, (y0, y0 + mpf(1) / 5))
    return q


p = mpf("0.3")
P = sp.Rational(3, 10)
cas = [
    # variable t = log x pour l'intégration ; opérateur de Bessel : d^2 + (1/omega) d - (1 + p^2/omega^2)
    ("GIG(3/10, omega, omega)", -w * (x + 1 / x) / 2, P - 1, [-(1 + P ** 2 / w ** 2), 1 / w, 1], -(x - 1 / x) * x / (2 * w) - P * x / w ** 2, None, None, None),
]
print("1. résidus de (*)")
for nom, S, sigma, a, R, f, pts, y0 in cas:
    e = equation(S, sigma, a, R)
    if f is None:
        base = quantile_num(lambda t, ww: exp(p * t - ww * cosh(t)), [-7, -3, 0, 3, 7], mpf(0), mpf("0.3"))
        q = lambda ww: exp(base(ww))
        V = w * sp.diff(X, w) / X
        forme = w * sp.diff(V, w) - P * (1 - V ** 2) - w / 2 * (X * (1 + V) ** 2 - (1 - V) ** 2 / X)
        rapport = sp.simplify(sp.expand(e / forme))
        print("   (*) = facteur * équation en V, facteur =", rapport)
    else:
        q = quantile_num(f, pts, y0, mpf("0.3"))
    print("   %-24s résidu %s" % (nom, nstr(residu(e, len(a) - 1, q, mpf("0.7")), 3)))

# ------------------------------------------------------------------ 2
print("2. volatilité implicite")
bs = lambda k, v: ncdf(-k / v + v / 2) - exp(k) * ncdf(-k / v - v / 2)
vol = lambda k, c: findroot(lambda v: bs(k, v) - c, sqrt(2 * abs(k)) + mpf("1.8") * abs(erfinv(c)))
for k0, c0 in ((mpf("0.3"), mpf("0.2")), (mpf(2), mpf("0.6")), (mpf("-0.4"), mpf("0.5"))):
    h = mpf(10) ** -8
    L = [log(abs(vol(k0 * exp(s), c0) ** 2 / (2 * k0 * exp(s)))) for s in (-h, 0, h)]
    V, dV, u = (L[2] - L[0]) / (2 * h), (L[2] - 2 * L[1] + L[0]) / h ** 2, k0 / 2
    Y = vol(k0, c0) ** 2 / (2 * k0)
    z = u * Y
    print("   k=%s c=%s : équation en V %s, P(Z <= v^2/4) - c = %s" % (
        nstr(k0, 3), nstr(c0, 3), nstr(dV - (1 - V ** 2) / 2 - u / 2 * (Y * (1 + V) ** 2 - (1 - V) ** 2 / Y), 3),
        nstr(ncdf((z - u) / sqrt(z)) - exp(2 * u) * ncdf(-(z + u) / sqrt(z)) - c0, 3)))

# ------------------------------------------------------------------ 3
print("3. gamma : (x - h - h^2/(p+1)) / h^3 reste borné")
for al in (mpf("0.5"), mpf("0.9")):
    r = []
    for s in (mpf("0.05"), mpf("0.02")):
        h = (al * gamma(1 + s)) ** (1 / s)
        y = h
        for _ in range(80):
            y = h * hyp1f1(s, s + 1, -y) ** (-1 / s)
        r.append(nstr((y - h - h * h / (s + 1)) / h ** 3, 5))
    print("   alpha=%s : %s" % (nstr(al, 2), r))

# ------------------------------------------------------------------ 4
print("4. inverse gaussienne")
mp.dps = 150
kappa = 2 * erfinv(mpf(1) / 2) ** 2
eta, dens = mpf(1) / 2 - kappa, lambda t: exp(-t * t / 2) / sqrt(2 * mp.pi)
c1, c2 = 24 * eta, (sqrt(kappa) / (2 * dens(sqrt(kappa))) - 1) / eta
uu, cc, kk = sp.symbols("u c kappa", positive=True)
rh = sp.Rational(1, 2) - (sp.Rational(1, 2) - kk) / (1 + cc * uu)
r1, r2, zz = sp.diff(rh, uu), sp.diff(rh, uu, 2), uu + rh
Q = zz * (1 + r1) ** 2 - (2 * zz - (2 * uu + rh) * (1 + r1)) * (2 * zz + rh * (1 + r1)) - 2 * zz ** 2 * r2
yy, tt = 2 * sp.sqrt(zz), (2 * uu + rh) / sp.sqrt(zz)
WW = (tt * sp.diff(yy, uu) / 2 - 1) * sp.diff(tt, uu) - sp.diff(yy, uu, 2) / 2
val = {uu: sp.Rational(7, 10), cc: sp.Rational(13, 10), kk: sp.Rational(9, 20)}
assert abs(sp.N((2 * zz ** 2 * yy * WW - Q).subs(val), 30)) < 1e-25
pol = sp.Poly(sp.cancel(sp.together(Q * (1 + cc * uu) ** 6)), uu)
assert pol.degree() == 6 and sp.expand(pol.LC() - cc ** 5 * (24 * (sp.Rational(1, 2) - kk) - cc) / 4) == 0
for nom, c in (("c1", c1), ("c2", c2)):
    co = [sp.lambdify((cc, kk), t, "mpmath")(c, kappa) for t in pol.all_coeffs()]
    print("   P_%s :" % nom, [nstr(t, 3) if abs(t) > 1e-100 else "0" for t in co])


def etape(G, g, a, b):
    A, B = G(a), G(b)
    h = (a * B - b * A) / (B - A)
    return max(a, h - G(h) / g(h)), h


rho = lambda c, u: mpf(1) / 2 - eta / (1 + c * u)
pire = [mpf(0)] * 4
for j in range(-20, 17):
    u = mpf(10) ** (mpf(j) / 5)
    G = lambda z: ncdf((z - u) / sqrt(z)) - exp(2 * u) * ncdf(-(z + u) / sqrt(z)) - mpf(1) / 2
    g = lambda z: exp(-(z - u) ** 2 / (2 * z)) / sqrt(2 * mp.pi * z)
    a, b = u + rho(c1, u), u + rho(c2, u)
    for n in range(4):
        pire[n] = max(pire[n], b / a - 1)
        assert b / a - 1 < mpf(10) ** (-2 * 3 ** n)
        if n < 3:
            assert G(a) < 0 < G(b)
            a, b = etape(G, g, a, b)
print("   largeur relative maximale, n = 0..3 :", [nstr(t, 3) for t in pire])
mp.dps = 40

# ------------------------------------------------------------------ 5
print("5. GIG(p, 1, omega^2)")
T = lambda q, s: q + np.hypot(q, s) if q > 0 else s * s / (np.hypot(q, s) - q)
phi = lambda t, s: (t - s * s / t) / 2
pire = 0
th = np.concatenate([np.linspace(0, np.pi, 400), np.pi - np.geomspace(1e-9, 1, 400)])
for q in np.concatenate([np.linspace(.01, 1, 25), np.geomspace(1, 200, 25)]):
    for s in np.geomspace(1e-4, 300, 30):
        x0, x1 = T(q - 1, s), T(q + .5, s)
        for r in (1, .7, .4):
            z = (x0 + x1) / 2 + r * (x1 - x0) / 2 * np.exp(1j * th)
            ph = np.angle(z)
            pire = max(pire, abs((q - 1) * ph - phi(abs(z), s) * np.sin(ph)).max())
print("   max |arg f| / (pi/2) = %.4f" % (pire / (np.pi / 2)))
assert pire < np.pi / 2
xg, wg = leggauss(60)


def gig(q, s):
    """log(m/omega), fonction F - 1/2 (argument complexe)."""
    ym = np.arcsinh(q / s)
    f = lambda y: np.exp(q * (y - ym) - s * (np.cosh(y) - np.cosh(ym)))
    a = b = ym
    while f(b) > 1e-20:
        b += .5
    while f(a) > 1e-20:
        a -= .5
    ys = np.linspace(a, b, 200)
    I = lambda c, d: (d - c) / 2 * (wg * f((c + d) / 2 + (d - c) / 2 * xg)).sum()
    C = np.concatenate([[0], np.cumsum([I(c, d) for c, d in zip(ys[:-1], ys[1:])])])
    i = np.searchsorted(C, C[-1] / 2) - 1
    y = ys[i]
    for _ in range(60):
        y -= (C[i] + I(ys[i], y) - C[-1] / 2) / f(y)
    return y, lambda z: np.array([I(y, t) / C[-1] for t in np.log(np.asarray(z, complex) / s)])


def somme(H, c, r, N):
    t = np.exp(2j * np.pi * np.arange(N) / N)
    h = H(c + r * t)
    return c + r * ((t * t / h).sum() / (t / h).sum()).real


ecart = 0
for q in (.2, .5, .9, 1, 1.3, 2, 4, 10, 50):
    for s in (.01, .1, .5, 1, 3, 10, 60):
        y, H = gig(q, s)
        m = s * np.exp(y)
        assert max(0, q - 1 / 3) < phi(m, s) < q
        x0, x1 = T(q - 1, s), T(q + .5, s)
        c, r = (x0 + x1) / 2, (x1 - x0) / 2
        ecart = max(ecart, abs(somme(H, c, r if q >= 1 else .95 * r, 400) / m - 1))
print("   formule intégrale, écart relatif maximal : %.1e" % ecart)

# ------------------------------------------------------------------ 6
print("6. gamma (omega = 0) et GIG : largeur relative après n étapes")
for q, s in ((mpf("0.4"), 0), (1, 0), (2, 0), (5, 0), (20, 0), (1, 1), (mpf("2.5"), 1), (5, 3)):
    q, s = mpf(q), mpf(s)
    f = lambda y: y ** (q - 1) * exp(-(y + s * s / y) / 2)
    Tm = lambda r: r + sqrt(r * r + s * s)
    a0 = a = Tm(q - mpf(1) / 3)
    b = Tm(q)
    if s == 0:
        F = lambda y: mp.gammainc(q, 0, y / 2, regularized=True) - mpf(1) / 2
        Z = mpf(2) ** q * gamma(q)
    else:
        Z = 2 * s ** q * mp.besselk(q, s)
        h, la = lambda t: exp(t) * f(exp(t)), log(a)                        # variable t = log y
        base = quad(h, [la - 6, la - 4, la - 3, la - 2, la - 1, la]) / Z - mpf(1) / 2
        F = lambda y: base + quad(f, [a0, y]) / Z
    m = findroot(F, (a + b) / 2)
    eps, larg = 3 * q / (8 * (3 * q - 1) ** 3), []
    for n in range(4):
        larg.append(nstr(b / a - 1, 2))
        assert a <= m * (1 + mpf(10) ** -30) and b >= m * (1 - mpf(10) ** -30)
        if q >= 1 and n >= 1:
            assert b / m - 1 <= eps ** (3 ** (n - 1)) + mpf(10) ** -30
            assert 1 - a / m <= eps ** (2 * 3 ** (n - 1)) + mpf(10) ** -30
        if b / a - 1 < mpf(10) ** -28:
            break
        a, b = etape(F, lambda y: f(y) / Z, a, b)
    print("   p=%s omega=%s : %s" % (nstr(q, 3), nstr(s, 2), larg))
