"""Figures of the paper (illustrations only, not used in the proofs).

Usage: python make_figures.py [name ...]     (without argument: all the figures)
The .pdf files are written in the folder of this script.
Requirements: numpy, scipy, mpmath, matplotlib.
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
from scipy.optimize import brentq
from scipy.special import wofz
from scipy.stats import chi2, norm

DOSSIER = os.path.dirname(os.path.abspath(__file__))
ENCRE, GRIS, TRAIT = "#191919", "#666666", "#d9d9d9"
BLEUS = ["#9cc7f5", "#5ea3ea", "#257de0", "#0f4f9e"]
ORANGE = "#f47230"
mp.mp.dps = 60
KAPPA = 2 * mp.erfinv(mp.mpf(1) / 2) ** 2
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix",
    "font.size": 9.5, "axes.edgecolor": GRIS, "axes.linewidth": .6, "axes.labelcolor": ENCRE,
    "xtick.color": GRIS, "ytick.color": GRIS, "xtick.labelcolor": ENCRE, "ytick.labelcolor": ENCRE,
    "axes.titlesize": 10, "axes.titlecolor": ENCRE, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
})

TEXTE = dict(fontsize=8.5, color=ENCRE)


def enregistrer(fig, nom, **options):
    fig.savefig(os.path.join(DOSSIER, nom + ".pdf"), **options)


def pourcents(ax, exposants):
    """Logarithmic vertical axis, labeled in %; exposants = powers of 10 of the relative gap."""
    def nom(e):
        return {0: r"$100\,\%$", -1: r"$10\,\%$", -2: r"$1\,\%$"}.get(e, r"$10^{%d}\,\%%$" % (e + 2))
    ax.set_yscale("log")
    ax.set_yticks([10. ** e for e in exposants], [nom(e) for e in exposants])
    ax.minorticks_off()
    ax.grid(axis="y", color=TRAIT, lw=.5)
    ax.set_axisbelow(True)


# ---------- normal distribution, with mpmath ----------
Phi = lambda x: mp.erfc(-x / mp.sqrt(2)) / 2
mills = lambda t: mp.sqrt(mp.pi / 2) * mp.exp(t * t / 2) * mp.erfc(t / mp.sqrt(2))


def Phi_inv_log(L):
    """Phi^{-1}(e^L), also for very small e^L."""
    if L > -1:
        return mp.sqrt(2) * mp.erfinv(2 * mp.exp(L) - 1)
    x = -mp.sqrt(-2 * L)
    for _ in range(80):
        d = (mp.log(Phi(x)) - L) * mills(-x)
        x -= d
        if abs(d) < mp.mpf(10) ** (8 - mp.mp.dps) * (1 + abs(x)):
            break
    return x


Phi_inv = lambda p: Phi_inv_log(mp.log(p))


# ---------- implied volatility: bounds of Theorem 1.3 ----------
def prix(k, v):
    return norm.cdf(-k / v + v / 2) - np.exp(k) * norm.cdf(-k / v - v / 2)


def prix_mp(k, w):
    """(price c, 1 - c, vega, d1, d2) without loss of precision for very small prices."""
    a, b = -k / w + w / 2, k / w + w / 2
    n = mp.npdf(a)
    return n * (mills(-a) - mills(b)), n * (mills(a) + mills(b)), n, a, -b


def volatilite(k, a):
    """The solution v > 0 of d1(v) = a."""
    r = mp.sqrt(a * a + 2 * k)
    return a + r if a > 0 else 2 * k / (r - a)


def depart(k, c):
    """The lower bound w_0 (from Choi, Huh, and Su)."""
    E = mp.exp(k)
    p, q = c * (c + E) / (2 * c + E - 1), (1 - c) * (E + c - 1) / (E + 2 * c - 1)
    return volatilite(k, Phi_inv(p) if p < .5 else -Phi_inv(q))


def encadrement(k, c, N):
    """Intervals [v_n^-, v_n^+] for n = 1, ..., N."""
    w = bas = depart(k, c)
    haut, sortie = mp.inf, []
    for _ in range(N):
        p, q, vega, d1, d2 = prix_mp(k, w)
        L = w + p / vega * mp.log(c / p)
        U = w + q / vega * mp.log1p((c - p) / (1 - c))
        bas, haut = max(bas, L), min(haut, U)
        sortie.append((bas, haut))
        t = p * (1 + q * d1 * d2 / (w * vega))
        w = min(max(t * L + (1 - t) * U, bas), haut)
    return sortie


def bornes_iv(k, c=mp.mpf(1) / 2):
    """Known bounds of v, k > 0: (Tehranchi lower, upper), (Choi-Huh-Su lower, upper)."""
    E = mp.exp(k)
    d1 = lambda x: volatilite(k, x)
    H = lambda D: Phi_inv(D) - Phi_inv((D - c) / E)
    D2 = c + E * Phi(-mp.sqrt(2 * k))
    L1, L2 = -2 * Phi_inv((1 - c) / 2), d1(Phi_inv(c))
    L3 = depart(k, c)
    U1, U23 = -2 * Phi_inv((1 - c) / (1 + E)), H(min((1 + c) / 2, D2))
    a = -k / U23 + U23 / 2
    LU = d1(Phi_inv(c / (1 - E * Phi(a - U23) / Phi(a))))
    hauts = [U1] + ([H(D2)] if D2 < 1 else [])
    return (max(L1, L2), min(hauts)), (max(L1, L3, LU), U23)


# ---------- inverse Gaussian distribution ----------
def erfcx_c(z):
    return wofz(1j * np.asarray(z, complex))


def G(z, u):
    """G_u(z) = Phi((z-u)/sqrt z) - e^{2u} Phi(-(z+u)/sqrt z) - 1/2."""
    z = np.asarray(z, complex)
    s = np.sqrt(z)
    d, e = (z - u) / s / np.sqrt(2), (z + u) / s / np.sqrt(2)
    g = np.exp(-d * d)
    return .5 - .5 * g * (erfcx_c(d) + erfcx_c(e))


def zero_ig(u):
    f = lambda z: float(G(z, u).real)
    return brentq(f, u + .45, u + .5, xtol=1e-15 * max(1, u), rtol=1e-15)


def zero_mp(u):
    H = lambda z: Phi((z - u) / mp.sqrt(z)) - mp.exp(2 * u) * Phi(-(z + u) / mp.sqrt(z)) - mp.mpf(1) / 2
    return mp.findroot(H, (u + mp.mpf("0.45"), u + mp.mpf("0.5")), solver="anderson", tol=1e-45)


# ---------- the circle ----------
def portrait(ax, H, x0, x1, m, cadre, titre, marge):
    xs, ys = np.linspace(*cadre[:2], 560), np.linspace(*cadre[2:], 460)
    Z = xs[None, :] + 1j * ys[:, None]
    V = H(Z)
    ax.imshow(np.angle(V), extent=cadre, origin="lower", cmap="twilight", vmin=-np.pi, vmax=np.pi,
              interpolation="bilinear", aspect="equal", rasterized=True)
    ax.contour(xs, ys, np.log2(np.abs(V)), levels=np.arange(-8, 3), colors="white", linewidths=.45, alpha=.55,
               linestyles="solid")
    t = np.linspace(0, 2 * np.pi, 400)
    c, r = (x0 + x1) / 2, (x1 - x0) / 2
    ax.plot(c + r * np.cos(t), r * np.sin(t), color="white", lw=3.4)
    ax.plot(c + r * np.cos(t), r * np.sin(t), color=ORANGE, lw=1.9)
    ax.axhline(0, color="white", lw=.6, alpha=.8)
    ax.plot([m], [0], "o", ms=6.5, mfc="white", mec=ENCRE, mew=1.1)
    boite = dict(boxstyle="round,pad=.2", fc="white", ec="none", alpha=.88)
    ax.annotate(marge[0], (m, 0), (m, .46 * r), ha="center", va="center", fontsize=9, color=ENCRE, bbox=boite,
                arrowprops=dict(arrowstyle="-", color=ENCRE, lw=.7, shrinkA=0, shrinkB=4))
    ax.text(x0 - .06 * r, -.13 * r, marge[1], ha="right", va="top", fontsize=9, color=ENCRE, bbox=boite)
    ax.text(x1 + .06 * r, -.13 * r, marge[2], ha="left", va="top", fontsize=9, color=ENCRE, bbox=boite)
    ax.text(c + r * .74, r * .76, r"$\mathcal{C}$", fontsize=12, color=ENCRE, ha="left", va="bottom", bbox=boite)
    ax.set_title(titre, pad=6)
    ax.set_xlabel("real part")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=2.5)


def figure_cercle():
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.95), layout="constrained")
    Fg = lambda z: .5 - np.exp(-z) * (1 + z + z * z / 2)
    m = brentq(lambda x: Fg(x), 2, 3)
    portrait(axes[0], Fg, 2, 3.5, m, (1.0, 4.5, -1.4, 1.4),
             r"Gamma distribution, shape $3$: $F_X(x)-\frac{1}{2}$",
             (r"median $2.674$", r"mode $2$", r"$\frac{7}{2}$"))
    portrait(axes[1], lambda z: G(z, 1.), 1, 2, zero_ig(1.), (1 / 3, 1 / 3 + 3.5 / 1.5, -1.4 / 1.5, 1.4 / 1.5),
             r"Inverse Gaussian, $\lambda/\mu=1$: $G_1(z)$",
             (r"zero $z=1.480$", r"$u=1$", r"$u+1$"))
    axes[0].set_ylabel("imaginary part")
    sm = plt.cm.ScalarMappable(cmap="twilight", norm=plt.Normalize(-np.pi, np.pi))
    cb = fig.colorbar(sm, ax=axes, shrink=.8, aspect=22, pad=.015, ticks=[-np.pi, 0, np.pi])
    cb.ax.set_yticklabels([r"$-\pi$", "$0$", r"$\pi$"])
    cb.set_label("argument", labelpad=-2)
    cb.outline.set_visible(False)
    enregistrer(fig, "fig_circle", dpi=260, bbox_inches="tight", pad_inches=.03)


# ---------- chord and tangent ----------
def pas(G, g, x1, x2):
    """One step: (zero of the tangent, zero of the chord)."""
    a, b = G(x1), G(x2)
    c = (x1 * b - x2 * a) / (b - a)
    return c - G(c) / g(c), c


def largeurs_ig(u):
    k = KAPPA
    n = mp.npdf(mp.sqrt(k))
    c1, c2 = 24 * (mp.mpf(1) / 2 - k), (mp.sqrt(k) / (2 * n) - 1) / (mp.mpf(1) / 2 - k)
    rho = lambda c: mp.mpf(1) / 2 - (mp.mpf(1) / 2 - k) / (1 + c * u)
    P = lambda x: mp.erfc(-x / mp.sqrt(2)) / 2
    H = lambda z: P((z - u) / mp.sqrt(z)) - mp.exp(2 * u) * P(-(z + u) / mp.sqrt(z)) - mp.mpf(1) / 2
    h = lambda z: mp.exp(-(z - u) ** 2 / (2 * z)) / mp.sqrt(2 * mp.pi * z)
    I0 = (u + rho(c1), u + rho(c2))
    I1 = pas(H, h, *I0)
    return [b / a - 1 for a, b in (I0, I1, pas(H, h, *I1))]


def largeurs_gamma(p):
    H = lambda x: mp.gammainc(p, 0, x, regularized=True) - mp.mpf(1) / 2
    h = lambda x: mp.exp((p - 1) * mp.log(x) - x - mp.loggamma(p))
    I0 = (p - mp.mpf(1) / 3, p)
    I1 = pas(H, h, *I0)
    return [b / a - 1 for a, b in (I0, I1, pas(H, h, max(I0[0], I1[0]), I1[1]))]


def figure_bornes():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 2.9), layout="constrained")
    Gx, gx = (lambda x: .5 - np.exp(-x)), (lambda x: np.exp(-x))
    x1, x2 = .3, 1.6                                  # wide interval, for readability
    t, k = pas(Gx, gx, x1, x2)
    xs = np.linspace(.12, 1.75, 200)
    a.axhline(0, color=GRIS, lw=.8)
    a.plot(xs, Gx(k) + gx(k) * (xs - k), color=ORANGE, lw=1.5)
    a.plot([x1, x2], [Gx(x1), Gx(x2)], color=BLEUS[1], lw=1.5)
    a.plot(xs, Gx(xs), color=ENCRE, lw=2)
    a.plot([x1, x2], [Gx(x1), Gx(x2)], "o", ms=5, color=BLEUS[1], mec="white", mew=.8)
    a.plot([k], [Gx(k)], "o", ms=5, color=ORANGE, mec="white", mew=.8)
    a.plot([t, np.log(2), k], [0, 0, 0], "o", ms=4.5, mfc="white", mec=ENCRE, mew=1)
    for v, nom, dx in ((t, "$x_1^-$", -.1), (np.log(2), "$m$", .045), (k, "$x_1^+$", .09)):
        a.annotate(nom, (v, 0), (v + dx, -.085 if v > t else .075), ha="center", va="center", fontsize=9.5, color=ENCRE)
    a.text(1.68, Gx(1.68) - .03, "$G$", color=ENCRE, ha="left", va="top")
    a.text(.3, -.32, "chord", color=ENCRE, fontsize=8.5, ha="left", va="center")
    a.text(1.02, .27, "tangent", color=ENCRE, fontsize=8.5, ha="right", va="center")
    a.set(xlim=(.1, 1.85), ylim=(-.42, .42), title="Chord and tangent", xlabel="$x$")
    a.set_xticks([x1, x2], ["$x_0^-$", "$x_0^+$"])
    a.set_yticks([0])

    u = np.geomspace(1e-3, 1e3, 73)
    L = np.array([[float(y) for y in largeurs_ig(mp.mpf(v))] for v in u])
    for i, (col, pos) in enumerate(zip(BLEUS[1:], ((1.6e-3, 1.2e-3), (1.6e-3, 3e-9), (4e-2, 2e-19)))):
        b.plot(u, np.maximum(L[:, i], 1e-60), color=col, lw=2)
        b.text(*pos, "$n=%d$" % i, ha="left", va="bottom", **TEXTE)
    b.set(xscale="log", ylim=(1e-26, 30), xlabel=r"$\lambda/\mu$", title="Inverse Gaussian: gap between the bounds")
    b.set_xticks([1e-3, 1, 1e3])
    pourcents(b, [-24, -18, -12, -6, 0])
    enregistrer(fig, "fig_bounds")


def mediane_gig(p, w):
    """Median of GIG(p, w, w), by integration in y = log x."""
    y = np.linspace(-14, 14, 280001)
    l = p * y - w * np.cosh(y)
    d = np.exp(l - l.max())
    F = np.concatenate([[0], np.cumsum((d[1:] + d[:-1]) / 2)])
    return np.exp(np.interp(F[-1] / 2, F, y))


# ---------- signed errors of the bounds of the inverse Gaussian median ----------
def erreurs_ig(u, z):
    """Errors (upper, lower) in % of the bounds of m = lambda/z: ours (n=0), then Choi-Huh-Su with z = v^2/4."""
    e = mp.mpf(1) / 2 - KAPPA
    c1, c2 = 24 * e, (mp.sqrt(KAPPA) / (2 * mp.npdf(mp.sqrt(KAPPA))) - 1) / e
    rho = lambda c: mp.mpf(1) / 2 - e / (1 + c * u)
    b, h = bornes_iv(2 * u)[1]
    return [float(100 * (z / y - 1)) for y in (u + rho(c1), u + rho(c2), b * b / 4, h * h / 4)]


def figure_rationnelles():
    u = np.geomspace(1e-2, 1e2, 160)
    E = np.array([erreurs_ig(mp.mpf(x), zero_mp(mp.mpf(x))) for x in u])
    for nom, col in (("haut", 0), ("bas", 1), ("Choi haut", 2), ("Choi bas", 3)):
        i = np.abs(E[:, col]).argmax()
        print(nom, "erreur max %.4f %% en u = %.3g" % (E[i, col], u[i]))
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 3.0), layout="constrained")
    for ax, lim, pas_ in ((a, 3.2, 1), (b, .32, .1)):
        ax.fill_between(u, E[:, 3], E[:, 2], color=ORANGE, alpha=.16, lw=0)
        ax.plot(u, E[:, 2], color=ORANGE, lw=1.6)
        ax.plot(u, E[:, 3], color=ORANGE, lw=1.6)
        ax.fill_between(u, E[:, 1], E[:, 0], color=BLEUS[1], alpha=.55, lw=0)
        ax.plot(u, E[:, 0], color=BLEUS[3], lw=1.6)
        ax.plot(u, E[:, 1], color=BLEUS[3], lw=1.6)
        ax.axhline(0, color=ENCRE, lw=1)
        t = np.arange(-3, 4) * pas_
        ax.set_yticks(t, ["$0$" if abs(x) < 1e-9 else r"$%+.*f\,\%%$" % (0 if pas_ == 1 else 1, x) for x in t])
        ax.set(xscale="log", ylim=(-lim, lim), xlabel=r"$\lambda/\mu$")
        ax.set_xticks([.01, .1, 1, 10, 100], ["0.01", "0.1", "1", "10", "100"])
        ax.minorticks_off()
    a.set_title("Error of the bounds of the median")
    b.set_title("The same, enlarged ten times")
    return fig, a, b


def figure_rationnelles_fin():
    fig, a, b = figure_rationnelles()
    t = dict(fontsize=8.5, color=ENCRE)
    a.text(.9, 1.7, "Choi, Huh, Su", ha="left", va="bottom", **t)
    a.annotate("our bounds, $n=0$", (.25, .1), (.011, 1.0), ha="left", va="bottom", fontsize=8.5, color=ENCRE,
               arrowprops=dict(arrowstyle="-", color=GRIS, lw=.6))
    b.text(6, .2, "Choi, Huh, Su", ha="left", va="bottom", **t)
    b.text(.23, .03, "our bounds,\n$n=0$", ha="center", va="bottom", **t)
    enregistrer(fig, "fig_rational")


def lyon(p):
    f = mp.mpf(2) ** (-1 / p)
    return f * (mp.log(2) - mp.mpf(1) / 3 + p), f * (mp.exp(-mp.euler) + p)


def bornes_connues(p):
    """Best of the known bounds of the gamma median: Chen-Rubin, Berg-Pedersen, Gaunt-Merkle (p > 1), Lyon."""
    bas, haut = lyon(p)
    hauts = [haut, p * mp.exp(-1 / (3 * p))] + ([p - 1 + mp.log(2)] if p > 1 else [])
    return max(p - mp.mpf(1) / 3, bas), min(hauts)


def suite(G, g, a, b, N):
    out = [(a, b)]
    for _ in range(N):
        t, h = pas(G, g, a, b)
        a, b = max(a, t), h
        out.append((a, b))
    return [float(y / x - 1) for x, y in out]


# ---------- implied volatility, as a function of the price, then of the strike ----------
def vol_implicite(k, c):
    if k == 0:
        return 2 * norm.ppf((1 + c) / 2)
    return brentq(lambda t: prix(k, t) - c, 1e-3, 20)


def figure_volatilite():
    fig, (a, b, d) = plt.subplots(1, 3, figsize=(7.4, 2.75), layout="constrained")
    for q, col in ((.5, BLEUS[1]), (1, ORANGE), (1.5, BLEUS[2]), (3, BLEUS[3])):
        c0 = max(0, 1 - q)
        c = np.concatenate([c0 + np.geomspace(1e-9, .02, 50), np.linspace(c0 + .025, .95, 90)])
        v = [vol_implicite(np.log(q), x) for x in c]
        a.plot(np.r_[c0, c], np.r_[0, v], color=col, lw=2, ls="--" if q == 1 else "-", label="$K/F=%g$" % q)
    a.legend(frameon=False, fontsize=8, loc="upper left", handlelength=2.2, labelspacing=.25, borderaxespad=.1)
    a.set(xlim=(0, 1), ylim=(0, 4.2), xlabel="price $c$", ylabel=r"volatility $v=\sigma\sqrt{T}$", title="The price varies")
    a.set_xticks([0, .5, 1], ["0", "0.5", "1"])
    for c, col, nom in ((.6, BLEUS[3], "$c=0.6$"), (.3, BLEUS[2], "$c=0.3$"), (.1, BLEUS[1], "$c=0.1$")):
        q = np.concatenate([1 - c + np.geomspace(1e-6, .03, 40), np.linspace(1 - c + .035, 3, 120)])
        v = [vol_implicite(np.log(x), c) for x in q]
        b.plot(np.r_[1 - c, q], np.r_[0, v], color=col, lw=2)
        b.text(3.12, v[-1], nom, ha="left", va="center", **TEXTE)
        b.plot([1], [2 * norm.ppf((1 + c) / 2)], "o", ms=6, color=ORANGE, mec="white", mew=1, zorder=3)
    b.annotate("$K=F$: formula", (1, 2 * norm.ppf(.55)), (1.35, .1), ha="left", va="center",
               arrowprops=dict(arrowstyle="-", color=GRIS, lw=.6), **TEXTE)
    b.set(xlim=(0, 4.25), ylim=(0, 2.9), xlabel="strike $K/F$", title="The strike varies")
    b.set_xticks([0, 1, 2, 3])
    for c, col in ((.6, BLEUS[3]), (.3, BLEUS[2]), (.1, BLEUS[1])):     # c = exp(rT) C / K, x = F / K
        x = np.concatenate([c + np.geomspace(1e-7, .03, 60), np.linspace(c + .04, c + .97, 100), c + 1 - np.geomspace(.025, 1e-6, 40)])
        v = [vol_implicite(-np.log(y), c / y) for y in x]
        d.plot(np.r_[x, c + 1], np.r_[v, 0], color=col, lw=2)
        d.plot([1], [2 * norm.ppf((1 + c) / 2)], "o", ms=6, color=ORANGE, mec="white", mew=1, zorder=3)
    d.text(.03, .55, "$c_K=0.1$", ha="left", va="center", **TEXTE)
    d.text(.45, 3.55, "$0.3$", ha="left", va="center", **TEXTE)
    d.text(.77, 3.55, "$0.6$", ha="left", va="center", **TEXTE)
    d.set(xlim=(0, 1.7), ylim=(0, 5), xlabel="forward price $F/K$", title="The forward price varies")
    d.set_xticks([0, .5, 1, 1.5], ["0", "0.5", "1", "1.5"])
    enregistrer(fig, "fig_volatility")


# ---------- quantile functions of the chi-squared distribution ----------
def figure_chi2():
    fig, ax = plt.subplots(figsize=(4.7, 3.1), layout="constrained")
    u = np.concatenate([np.linspace(1e-4, .95, 300), np.linspace(.9505, .995, 60)])
    for nu in range(1, 7):
        formule = nu == 1 or nu % 2 == 0
        q = chi2.ppf(u, nu)
        ax.plot(u, q, color=ORANGE if formule else BLEUS[3], lw=1.8, ls="--" if formule else "-")
        ax.text(.968, chi2.ppf(.95, nu), r"$\nu=%d$" % nu, ha="left", va="center", **TEXTE)
    ax.plot([], [], color=ORANGE, lw=1.8, ls="--", label="explicit formula")
    ax.plot([], [], color=BLEUS[3], lw=1.8, label="no explicit formula")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left", handlelength=2.4)
    for l in ax.lines[:6]:
        x, y = l.get_data(); g = x <= .95; l.set_data(x[g], y[g])
    ax.set(xlim=(0, 1.08), ylim=(0, 13), xlabel=r"order $\alpha$", ylabel=r"quantile $x_\alpha$")
    ax.set_xticks([0, .25, .5, .75, .95], ["0", "0.25", "0.5", "0.75", "0.95"])
    enregistrer(fig, "fig_chi2")


# ---------- the two tangents ----------
def figure_newton():
    k, w, c = np.log(1.2), .2, .05
    v = brentq(lambda x: prix(k, x) - c, .05, 1)
    vega = norm.pdf(-k / w + w / 2)
    x = np.linspace(.166, .326, 300)
    p, pw = prix(k, x), prix(k, w)
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.2), layout="constrained")
    cas = ((np.log(p), np.log(pw), vega / pw, np.log(c), r"$\log c_k(\cdot)$ is concave", "$L(w)$"),
           (-np.log(1 - p), -np.log(1 - pw), vega / (1 - pw), -np.log(1 - c), r"$-\log(1-c_k(\cdot))$ is convex", "$U(w)$"))
    for ax, (y, y0, pente, niveau, titre, nom) in zip(axes, cas):
        lim = (y[0], y[-1])
        z = w + (niveau - y0) / pente
        ax.plot([x[0], max(z, v)], [niveau] * 2, color=GRIS, lw=.8, ls=(0, (4, 3)))
        ax.plot([x[0], w], [y0] * 2, color=GRIS, lw=.8, ls=(0, (4, 3)))
        ax.plot(x, y0 + pente * (x - w), color=ORANGE, lw=1.6)
        ax.plot(x, y, color=BLEUS[3], lw=2.2)
        ax.plot([w], [y0], "o", ms=6, color=ORANGE, mec="white", mew=1, zorder=3)
        ax.plot([z, v], [niveau] * 2, "o", ms=5.5, mfc="white", mec=ENCRE, mew=1.1, zorder=3)
        for t, h in ((z, niveau), (v, niveau), (w, y0)):
            ax.plot([t, t], [lim[0], h], color=GRIS, lw=.6, ls=(0, (1, 2)))
        ax.set(xlim=(x[0], x[-1]), ylim=lim, title=titre, xlabel="volatility")
        ax.set_xticks([w, z, v], ["$w$\n%.3f" % w, nom + "\n%.3f" % z, "$v$\n%.3f" % v])
        if z > v:
            for t, cote in zip(ax.get_xticklabels(), ("center", "left", "right")):
                t.set_ha(cote)
        ax.set_yticks([y0, niveau], ["computed\n$c_k(w)=%.3f$" % pw, "observed\n$c=%.3f$" % c])
    enregistrer(fig, "fig_newton")


# ---------- implied volatility: all prices, all strikes ----------
def pire_ecart(k, N):
    """Largest relative gap over all prices, after n = 1..N evaluations of the price; the price is given by d1."""
    pire = [0.] * N
    for a in np.concatenate([np.arange(-32, -12, 1.), np.arange(-12, 6, .4)]):
        c = prix_mp(k, volatilite(k, mp.mpf(a)))[0]
        for i, (x, y) in enumerate(encadrement(k, c, N)):
            pire[i] = max(pire[i], float(y / x - 1))
    return pire


def figure_iv():
    mp.mp.dps = 80
    fig, (b, d) = plt.subplots(1, 2, figsize=(7.1, 3.2), layout="constrained")
    k = mp.log(mp.mpf("1.2"))
    c = np.concatenate([np.geomspace(1e-4, .02, 24), np.linspace(.03, .1, 6), np.linspace(.11, .25, 57), np.linspace(.27, .97, 32), [.98, .99, .995]])
    E = np.array([[float(h / l - 1) for l, h in encadrement(k, mp.mpf(x), 3)] for x in c])
    K = np.array([[float(h / l - 1) for l, h in bornes_iv(k, mp.mpf(x))] for x in c])
    for i in range(3):
        b.plot(c, E[:, i], color=BLEUS[i + 1], lw=2)
    b.plot(c, K[:, 0], color=ORANGE, lw=1.6, ls=(0, (1, 1.5)))
    b.plot(c, K[:, 1], color=ORANGE, lw=1.8)
    b.set(xlim=(0, 1), ylim=(1e-15, 90), xlabel="price $c$", title="Gap between the bounds, $K/F=1.2$")
    pourcents(b, [-14, -10, -6, -2, 0])
    x = np.geomspace(1e-3, 1e2, 21)
    W = np.array([pire_ecart(mp.mpf(q), 4) for q in x])
    for i in range(4):
        d.plot(x, W[:, i], color=BLEUS[i], lw=2)
    d.set(xscale="log", ylim=(1e-24, 90), xlabel=r"$k=\log(K/F)$", title="Largest gap over all prices")
    d.set_xticks([1e-3, 1, 1e2], ["0.001", "1", "100"])
    pourcents(d, [-22, -16, -10, -6, -2, 0])
    print("ecart max pour K/F = 1.2 :", E.max(0), "connus :", K.max(0))
    print("pire ecart sur la grille :", W.max(0))
    b.text(.6, .3, "Tehranchi", ha="left", va="bottom", **TEXTE)
    b.text(.62, 3e-4, "Choi, Huh, Su", ha="right", va="top", **TEXTE)
    b.text(.53, 6e-3, "$n=1$", ha="left", va="bottom", **TEXTE)
    b.text(.5, 1e-9, "$n=2$", ha="right", va="top", **TEXTE)
    b.text(.06, 1e-13, "$n=3$", ha="left", va="center", **TEXTE)
    for t, y, n in ((1.5e-3, W[0, i], i + 1) for i in range(4)):
        d.text(t, y * 1.6, "$n=%d$" % n, ha="left", va="bottom", **TEXTE)
    enregistrer(fig, "fig_iv")
    mp.mp.dps = 60


# ---------- convergence in n ----------
def bissection(H, a, b, n):
    for _ in range(n):
        m = (a + b) / 2
        a, b = (m, b) if H(m) < 0 else (a, m)
    return float(b / a - 1)


def figure_convergence():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 3.2), layout="constrained")
    k, c = mp.log(mp.mpf("1.2")), mp.mpf("0.05")
    I = encadrement(k, c, 3)
    nous = [float(y / x - 1) for x, y in I]
    bis = [bissection(lambda w: prix_mp(k, w)[0] - c, *I[0], n) for n in range(3)]
    teh, choi = (float(y / x - 1) for x, y in bornes_iv(k, c))
    p = mp.mpf(2)
    G = lambda x: mp.gammainc(p, 0, x, regularized=True) - mp.mpf(1) / 2
    g = lambda x: mp.exp((p - 1) * mp.log(x) - x - mp.loggamma(p))
    cr, ly = suite(G, g, p - mp.mpf(1) / 3, p, 2), float(lyon(p)[1] / lyon(p)[0] - 1)
    co = suite(G, g, *bornes_connues(p), 2)
    bg = [bissection(G, p - mp.mpf(1) / 3, p, n) for n in (0, 3, 5)]        # 3, then 5 values of G
    print("volatilite :", nous, "bissection", bis, "Tehranchi", teh, "Choi", choi, "\np=2 :", cr, "Lyon", ly, "connues", co, bg)
    a.axhline(teh, color=ORANGE, lw=1.4, ls=(0, (1, 1.5)))
    a.axhline(choi, color=ORANGE, lw=1.4)
    a.plot([1, 2, 3], bis, "o--", color=GRIS, lw=1.2, ms=4)
    a.plot([1, 2, 3], nous, "o-", color=BLEUS[3], lw=2, ms=5.5)
    a.set(ylim=(1e-19, 100), xlim=(.85, 3.45), xlabel="number of evaluations of the price", title="Implied volatility, $K/F=1.2$, $c=0.05$")
    a.set_xticks([1, 2, 3])
    b.plot([-.15, 2.2], [ly, ly], color=ORANGE, lw=1.4, ls=(0, (1, 1.5)))
    b.plot([-.15, 2.2], [co[0]] * 2, color=ORANGE, lw=1.4)
    b.plot([0, 1, 2], bg, "o--", color=GRIS, lw=1.2, ms=4)
    b.plot([0, 1, 2], cr, "o-", color=BLEUS[3], lw=2, ms=5.5)
    b.plot([0, 1, 2], co, "o-", color=BLEUS[1], lw=2, ms=5.5)
    b.set(ylim=(1e-17, 30), xlim=(-.15, 2.95), xlabel="number of steps $n$", title="Median of the gamma distribution, $p=2$")
    b.set_xticks([0, 1, 2])
    pourcents(a, [-18, -14, -10, -6, -2, 0])
    pourcents(b, [-16, -12, -8, -4, 0])
    a.text(3.42, teh * 1.6, "Tehranchi", ha="right", va="bottom", **TEXTE)
    a.text(3.42, choi * 1.5, "Choi, Huh, Su", ha="right", va="bottom", **TEXTE)
    a.text(3.0, bis[2] / 5, "bisection", ha="center", va="top", **TEXTE)
    a.text(2.2, 1e-10, "our bounds", ha="right", va="center", **TEXTE)
    b.text(2.27, ly * 3, "Lyon", ha="left", va="center", **TEXTE)
    b.text(2.27, co[0], "best known", ha="left", va="center", **TEXTE)
    b.text(2.27, bg[2] / 8, "bisection", ha="left", va="center", **TEXTE)
    b.text(1.2, 1e-10, "our bounds,\nstarting from\nthe best known", ha="right", va="center", **TEXTE)
    b.text(1.68, 3e-7, "our bounds,\nstarting from\nChen, Rubin", ha="left", va="center", **TEXTE)
    enregistrer(fig, "fig_convergence")


# ---------- the whole family ----------
def figure_famille():
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.4, 2.9), layout="constrained")
    w = np.geomspace(.05, 20, 60)
    for p, nom, col in ((2, "$p=2$", BLEUS[3]), (.5, r"$p=\frac{1}{2}$", BLEUS[1]), (0, "$p=0$", ORANGE),
                        (-.5, r"$p=-\frac{1}{2}$", BLEUS[1]), (-2, "$p=-2$", BLEUS[3])):
        m = np.array([mediane_gig(p, x) for x in w])
        a.plot(w, m, color=col, lw=2, ls="-" if p >= 0 else (0, (4, 1.6)))
        a.text(w[0] * .85, m[0], nom, ha="right", va="center", **TEXTE)
    a.set(xscale="log", yscale="log", xlim=(.008, 22), xlabel=r"$\omega=\sqrt{ab}$", title=r"Median of $\mathrm{GIG}(p,\omega,\omega)$")
    a.set_xticks([.1, 1, 10], ["0.1", "1", "10"])
    a.set_yticks([.01, .1, 1, 10, 100], ["0.01", "0.1", "1", "10", "100"])
    a.minorticks_off()
    y = np.linspace(-16, 16, 320001)
    w = np.geomspace(1e-2, 1e2, 33)
    for p, col in zip((.5, 1., 2., 5.), BLEUS):
        L = []
        for x in w:                             # distribution of Y = log X: density exp(p y - x cosh y), trapezoidal rule
            l = p * y - x * np.cosh(y)
            d = np.exp(l - l.max())
            F = np.concatenate([[0], np.cumsum((d[1:] + d[:-1]) / 2)])
            s, h = F[-1], y[1] - y[0]
            T = lambda q: (q + np.hypot(q, x)) / x
            G = lambda t: np.interp(np.log(t), y, F) / s - .5
            g = lambda t: np.interp(np.log(t), y, d) / (s * h) / t
            x0, x1 = T(p - 1 / 3), T(p)
            t, z = pas(G, g, x0, x1)
            L.append((x1 / x0 - 1, z / max(x0, t) - 1))
        L = np.array(L)
        b.plot(w, L[:, 0], color=col, lw=1.6, ls=(0, (4, 1.6)))
        b.plot(w, L[:, 1], color=col, lw=2)
        b.text(w[0] * .8, L[0, 1], r"$p=\frac{1}{2}$" if p < 1 else "$p=%d$" % p, ha="right", va="center", **TEXTE)
        print("p =", p, "n = 0, 1 : max", L.max(0))
    b.set(xscale="log", ylim=(1e-7, 20), xlim=(8e-4, 130), xlabel=r"$\omega=\sqrt{ab}$", title="Gap between our bounds")
    b.set_xticks([.01, 1, 100], ["0.01", "1", "100"])
    pourcents(b, [-6, -4, -2, 0])
    b.text(18, .25, "$n=0$", **TEXTE)
    b.text(1.0, 1.0e-6, "$n=1$", **TEXTE)
    p = np.concatenate([np.geomspace(.4, .9999, 14), np.geomspace(1.0001, 100, 40)])
    ly = np.array([float(U / B - 1) for B, U in (lyon(mp.mpf(q)) for q in p)])
    co = np.array([float(U / B - 1) for B, U in (bornes_connues(mp.mpf(q)) for q in p)])
    M = np.array([[float(x) for x in largeurs_gamma(mp.mpf(q))] for q in p])
    c.plot(p, M[:, 0], color=GRIS, lw=1.6)
    c.plot(p, ly, color=ORANGE, lw=1.6, ls=(0, (1, 1.5)))
    for morceau in (p < 1, p > 1):              # the bound of Gaunt and Merkle holds for p > 1
        c.plot(p[morceau], co[morceau], color=ORANGE, lw=1.8)
    for z, col in ((M[:, 1], BLEUS[2]), (M[:, 2], BLEUS[3])):
        c.plot(p, z, color=col, lw=2)
    c.set(xscale="log", ylim=(1e-14, 30), xlabel="shape $p$", title="Gap, gamma distribution")
    c.set_xticks([1, 10, 100], ["1", "10", "100"])
    pourcents(c, [-12, -8, -4, 0])
    c.text(1.5, 1.2, "Chen, Rubin", ha="left", va="bottom", **TEXTE)
    c.text(8.5, 4.2e-3, "Lyon", ha="center", va="center", **TEXTE)
    c.text(125, 4.5e-4, "best known", ha="right", va="center", **TEXTE)
    c.text(12, 2e-7, "ours, $n=1$", ha="right", va="top", **TEXTE)
    c.text(4.5, 4e-11, "ours, $n=2$", ha="left", va="bottom", **TEXTE)
    enregistrer(fig, "fig_family")


# ---------- the integral formula with N points ----------
def cercle_points(H, x0, x1, N):
    c, r = (x0 + x1) / 2, (x1 - x0) / 2
    t = [mp.expjpi(mp.mpf(2 * j + 1) / N) for j in range(N)]
    h = [1 / H(c + r * e) for e in t]
    A = mp.fsum(e * e * v for e, v in zip(t, h))
    B = mp.fsum(e * v for e, v in zip(t, h))
    return (c + r * A / B).real


def figure_integrale():
    mp.mp.dps = 30
    fig, ax = plt.subplots(figsize=(5.9, 2.9), layout="constrained")
    Ns = list(range(4, 41, 4))
    cas = []
    for u, col in ((mp.mpf("0.1"), BLEUS[1]), (mp.mpf(1), BLEUS[2]), (mp.mpf(10), BLEUS[3])):
        H = lambda z, u=u: Phi((z - u) / mp.sqrt(z)) - mp.exp(2 * u) * Phi(-(z + u) / mp.sqrt(z)) - mp.mpf(1) / 2
        cas.append((r"IG, $\lambda/\mu=%s$" % mp.nstr(u, 2).replace(".0", ""), H, u, u + 1, zero_mp(u), col, "-"))
    for p in (1, 3, 10):
        H = lambda x, p=p: mp.mpf(1) / 2 - mp.exp(-x) * mp.fsum(x ** i / mp.factorial(i) for i in range(p))
        m = mp.findroot(H, (p - mp.mpf(1) / 3, p), solver="anderson", tol=1e-28)
        cas.append(("gamma, $p=%d$" % p, H, mp.mpf(p - 1), p + mp.mpf(1) / 2, m, ORANGE, "-"))
    for (nom, H, x0, x1, m, col, ls), mk in zip(cas, "osDosD"):
        e = [float(abs(cercle_points(H, x0, x1, N) / m - 1)) + 1e-30 for N in Ns]
        print(nom, ["%.1e" % v for v in e])
        ax.plot(Ns, e, ls + mk, ms=4, color=col, lw=1.6, label=nom)
    ax.set(yscale="log", ylim=(1e-20, 3), xlim=(3, 41), xlabel="number of points $N$ on the circle", title="Error of the integral formula")
    ax.set_yticks([1, 1e-5, 1e-10, 1e-15, 1e-20],
                  [r"$100\,\%$", r"$10^{-3}\,\%$", r"$10^{-8}\,\%$", r"$10^{-13}\,\%$", r"$10^{-18}\,\%$"])
    ax.minorticks_off()
    ax.grid(axis="y", color=TRAIT, lw=.5)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=8.5, loc="center left", bbox_to_anchor=(1.0, .5), handlelength=2)
    enregistrer(fig, "fig_integral")
    mp.mp.dps = 60


FIGURES = dict(volatility=figure_volatilite, chi2=figure_chi2, newton=figure_newton, circle=figure_cercle, bounds=figure_bornes,
               iv=figure_iv, rational=figure_rationnelles_fin, convergence=figure_convergence, family=figure_famille,
               integral=figure_integrale)

if __name__ == "__main__":
    for nom in sys.argv[1:] or FIGURES:
        FIGURES[nom]()
