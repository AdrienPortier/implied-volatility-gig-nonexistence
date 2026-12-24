# Nonexistence of Explicit Formulas for the Black–Scholes Implied Volatility and for the Median of the Generalized Inverse Gaussian Distribution

**Adrien Portier** (`portier.adrien@outlook.com`)

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/black-scholes-implied-volatility-gig-median.pdf)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

Companion repository for the paper [*Nonexistence of Explicit Formulas for the Black–Scholes Implied Volatility and for the Median of the Generalized Inverse Gaussian Distribution*](paper/black-scholes-implied-volatility-gig-median.pdf). It contains the LaTeX manuscript and the figures with the program that draws them.

---

## Main Results

The implied volatility is the volatility which gives the observed price of an option in the Black–Scholes formula. With $k = \log(K/F)$ (strike $K$, forward price $F$), the normalized price $c = e^{rT}C/F$ and $v = \sigma\sqrt{T}$, assume $\max(0,1-e^k)<c<1$. The total implied volatility is the unique positive solution $v = v(k,c)$ of

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-bs-price-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-bs-price-light.svg">
    <img alt="Normalized Black-Scholes call price equation" src="assets/eq-bs-price-light.svg">
  </picture>
</p>

The table lists the cases covered by the nonexistence theorems and their explicit exceptions.

| Quantity | Variable | Explicit formula? | Proof |
| :--- | :--- | :--- | :--- |
| Implied volatility, strike $K = F$ | price | **Yes:** $v = 2\Phi^{-1}((1+c)/2)$ | Classical |
| Implied volatility, every strike $K \ne F$ | price | **No** | Theorem 1.1(i) |
| Implied volatility, fixed $c\in(0,1)$ | log-strike $k>\log(1-c)$ | **No** | Theorem 1.1(ii) |
| Median of $\mathrm{GIG}(0,a,b)$ | $a$ or $b$ | **Yes:** $\sqrt{b/a}$ | By symmetry |
| Median of $\mathrm{GIG}(p,a,b)$, $p \ne 0$ (includes the inverse Gaussian distribution) | $a$ or $b$ | **No** | Theorem 1.4 |
| Median of the gamma distribution | shape $p$ | **No** | Theorem 1.5 |

**What "explicit" means (Definition 1).** An explicit function is obtained in finitely many steps, each of which is an algebraic operation, a solution of an algebraic differential equation of order one, a solution of a linear differential equation of any order, or an application of $\Phi$ or $\Phi^{-1}$. This includes the exponential, the logarithm, the trigonometric functions, all antiderivatives, and the Lambert, elliptic, Airy, Bessel and hypergeometric functions.

**Minimal differential order.** Corollary 1.2 proves that the least order of a polynomial-coefficient algebraic differential equation for $c\mapsto v(k,c)$ at fixed $k\ne0$, or for $k\mapsto v(k,c)$ at fixed $c\in(0,1)$, is two on the stated domains. In the price variable the equation is

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-iv-ode-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-iv-ode-light.svg">
    <img alt="Second-order algebraic ODE satisfied by Black-Scholes implied volatility" src="assets/eq-iv-ode-light.svg">
  </picture>
</p>

The corollary also gives the equation in the strike variable.

![The implied volatility as a function of the price and of the strike](assets/fig_volatility.png)

> The implied volatility. Left: as a function of the price, for four strikes. Right: as a function of the strike, for three prices. The cases which have an explicit formula are in orange: the curve $K = F$ on the left, single points on the right.

---

## Proof Architecture

The Black–Scholes price is, as a function of the total variance, the distribution function of a last passage time of a Brownian motion with drift (Bentata and Yor, [arXiv:0806.0239](https://arxiv.org/abs/0806.0239), 2008; Madan, Roynette, and Yor, 2008). The implied volatility is therefore, up to a simple transformation, a quantile of an inverse Gaussian distribution, as observed by W. Schadner ([arXiv:2604.24480](https://arxiv.org/abs/2604.24480), 2026). The paper studies the quantiles of all the densities proportional to $x^{p-1}e^{S(x)}$, where $S$ is a polynomial in $x$ and $1/x$ with positive and negative powers. A quantile satisfies a differential equation; if a formula existed, this equation would allow one to remove its last function, then the previous one, until nothing remains.

![Logical structure of the proofs](assets/proof_structure.png)

---

## Bounds

### Implied Volatility (Theorem 1.3)

The explicit bounds apply to every admissible strike and price. One evaluation of the Black–Scholes price, at any volatility $w$, gives a lower bound $L(w)$ and an upper bound $U(w)$ of $v$. When this is repeated, the number of exact digits is about tripled at each step.

![One evaluation of the price gives a lower and an upper bound](assets/fig_newton.png)

> How the bounds work, for $K = 1.2F$ and the observed price $c = 0.05$. The price is computed at $w = 0.2$ only. Left: the logarithm of the price is concave, so its tangent reaches the observed price too early, at $L(w) = 0.263$. Right: the other function is convex, so its tangent reaches it too late, at $U(w) = 0.301$. The exact value is $v = 0.2876\ldots$

![Gap between the bounds of the implied volatility](assets/fig_iv.png)

> Gap between the lower and the upper bound after $n$ evaluations of the price (logarithmic scale; the lower the curve, the better the bounds). Left: strike $K/F = 1.2$, compared with the fixed bounds of Tehranchi and of Choi, Huh, and Su. Right: largest gap over all prices, as a function of the strike (numerical illustration).

### Median of the Generalized Inverse Gaussian Distribution (Theorems 9.1, 10.1 and 10.2)

![The median in the whole family and the gap between its bounds](assets/fig_family.png)

> Left: the median of $\mathrm{GIG}(p,\omega,\omega)$; in orange, the only case which has an explicit formula. Center: gap between our bounds for this distribution, for $n = 0$ (dashed) and $n = 1$ (solid). Right: gap for the gamma distribution, compared with the bounds of Chen and Rubin, those of Lyon (dotted), and the best of the known bounds (Chen and Rubin, Berg and Pedersen, Gaunt and Merkle, Lyon).

![Simple bounds of the median of the inverse Gaussian distribution](assets/fig_rational.png)

> Inverse Gaussian distribution: errors of our simplest bounds ($n = 0$, rational functions of the parameters), in percent of the exact median, and of the best bounds of Choi, Huh, and Su. The two panels differ only by the vertical scale.

![Convergence of the bounds](assets/fig_convergence.png)

> Gap after $n$ steps. Left: implied volatility. Right: median of the gamma distribution, starting from the interval of Chen and Rubin and from the best of the known bounds. Dashed: bisection.

![The circle of the integral formula](assets/fig_circle.png)

> The exact formula with integrals: the median is a quotient of two integrals on an explicit circle. Colors give the argument of a function which vanishes at the median; the circle encloses this zero and no other. White curves: level lines of the modulus.

---

## Repository Structure

| Path | Description |
| :--- | :--- |
| [paper/](paper) | Manuscript source `black-scholes-implied-volatility-gig-median.tex`, compiled `black-scholes-implied-volatility-gig-median.pdf`, and figures (`figures/make_figures.py`, `figures/proof_structure.tex`). |
| [assets/](assets) | Images used in this README. |

### Building the Manuscript

```sh
cd paper
latexmk -pdf black-scholes-implied-volatility-gig-median.tex
python3 figures/make_figures.py          # optionally redraw the figures
```

## Citation

```bibtex
@misc{portier2026impliedvol,
  title  = {Nonexistence of Explicit Formulas for the {B}lack--{S}choles Implied Volatility and for the Median of the Generalized Inverse {G}aussian Distribution},
  author = {Portier, Adrien},
  year   = {2026},
  note   = {Preprint}
}
```
