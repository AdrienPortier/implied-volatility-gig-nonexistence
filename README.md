# Nonexistence of Explicit Formulas for the Black–Scholes Implied Volatility and for the Median of the Generalized Inverse Gaussian Distribution

**Adrien Portier**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/black-scholes-implied-volatility-gig-median.pdf)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

The implied volatility is the volatility which gives the observed price of an option in the Black–Scholes formula. It is computed numerically, and no formula for it is known except at the money. The same holds for the median of the generalized inverse Gaussian distribution, which contains the inverse Gaussian and the gamma distributions. The [manuscript](paper/black-scholes-implied-volatility-gig-median.pdf) proves that neither quantity has an explicit formula, in a sense that includes all the classical special functions, and gives explicit two-sided bounds that can be refined to any precision. This repository contains the [LaTeX source](paper/black-scholes-implied-volatility-gig-median.tex) and the figures with the program that draws them.

## Results

With the log-strike $k=\log(K/F)$ (strike $K$, forward price $F$), the normalized price $c=e^{rT}C/F$, and $\max(0,1-e^k)\lt c\lt 1$, the total implied volatility is the unique positive solution $v=v(k,c)$ of

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-bs-price-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-bs-price-light.svg">
    <img alt="Normalized Black-Scholes call price" src="assets/eq-bs-price-light.svg">
  </picture>
</p>

| Quantity | Variable | Explicit formula | Reference |
| :--- | :--- | :--- | :--- |
| Implied volatility, strike <i>K</i> = <i>F</i> | price | **yes:** <i>v</i> = 2 Φ<sup>−1</sup>((1 + <i>c</i>)/2) | classical |
| Implied volatility, every strike <i>K</i> ≠ <i>F</i> | price | **no** | Theorem&nbsp;1.1(i) |
| Implied volatility, fixed <i>c</i> ∈ ]0, 1[ | log-strike <i>k</i> > log(1 − <i>c</i>) | **no** | Theorem&nbsp;1.1(ii) |
| Median of GIG(0, <i>a</i>, <i>b</i>) | <i>a</i> or <i>b</i> | **yes:** √(<i>b</i>/<i>a</i>) | Theorem&nbsp;1.4(i) |
| Quantile of order <i>α</i> of GIG(<i>p</i>, <i>a</i>, <i>b</i>) in every other case, the inverse Gaussian distribution included | <i>a</i> or <i>b</i> | **no** | Theorem&nbsp;1.4(ii) |
| Quantile of order <i>α</i> of the gamma distribution | shape <i>p</i> | **no**, and no algebraic differential equation | Theorem&nbsp;1.5 |

An *explicit* function (Definition 1) is obtained in finitely many steps, each of which is an algebraic operation, a solution of an algebraic differential equation of order one, a solution of a linear differential equation of any order, or an application of $\Phi$ or $\Phi^{-1}$. This includes the exponential, the logarithm, the trigonometric functions, all antiderivatives, and the Lambert, elliptic, Airy, Bessel, and hypergeometric functions.

The implied volatility nevertheless satisfies an algebraic differential equation of order two, and none of order one (Corollary 1.2). In the price variable it reads

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-iv-ode-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-iv-ode-light.svg">
    <img alt="Second-order differential equation of the implied volatility in the price" src="assets/eq-iv-ode-light.svg">
  </picture>
</p>

![The implied volatility as a function of the price and of the strike](assets/fig_volatility.png)

> Figure 1 of the manuscript. The implied volatility. Left: as a function of the price, for four strikes. Right: as a function of the strike, for three prices. The cases which have an explicit formula are in orange: the curve $K=F$ on the left, single points on the right.

![Structure of the proofs (Figure 3 of the manuscript)](assets/proof_structure.png)

As a function of the total variance, the Black–Scholes price is the distribution function of a last passage time of a Brownian motion with drift (Bentata and Yor, [arXiv:0806.0239](https://arxiv.org/abs/0806.0239), 2008; Madan, Roynette, and Yor, 2008). The implied volatility is therefore, up to a simple transformation, a quantile of an inverse Gaussian distribution, as observed by Schadner ([arXiv:2604.24480](https://arxiv.org/abs/2604.24480), 2026). The manuscript studies the quantiles of all the densities proportional to $x^{p-1}e^{S(x)}$, where $S$ is a polynomial in $x$ and $1/x$. A quantile satisfies a differential equation. If a formula existed, this equation would allow one to remove its last function, then the previous one, until nothing remains.

## Explicit bounds

### Implied volatility (Theorem 1.3)

The bounds apply to every admissible strike and price. One evaluation of the Black–Scholes price, at any volatility $w$, gives a lower bound $L(w)$ and an upper bound $U(w)$ of $v$. When this is repeated, the number of exact digits is about tripled at each step.

![One evaluation of the price gives a lower and an upper bound](assets/fig_newton.png)

> Figure 2 of the manuscript, for $K=1.2F$ and the observed price $c=0.05$. The price is computed at $w=0.2$ only. Left: the logarithm of the price is concave, so its tangent reaches the observed price too early, at $L(w)=0.263$. Right: the other function is convex, so its tangent reaches it too late, at $U(w)=0.301$. The exact value is $v=0.2876\ldots$

![Gap between the bounds of the implied volatility](assets/fig_iv.png)

> Figure 6 of the manuscript. Gap between the lower and the upper bound after $n$ evaluations of the price, on a logarithmic scale. Left: strike $K/F=1.2$, compared with the fixed bounds of Tehranchi and of Choi, Huh, and Su. Right: largest gap over all prices, as a function of the strike (numerical illustration).

### Median of the generalized inverse Gaussian distribution (Theorems 9.1, 10.1, and 10.2)

![The median in the whole family and the gap between its bounds](assets/fig_family.png)

> Figure 9 of the manuscript. Left: the median of $\mathrm{GIG}(p,\omega,\omega)$; in orange, the only case which has an explicit formula. Center: gap between the bounds of the manuscript for this distribution, for $n=0$ (dashed) and $n=1$ (solid). Right: gap for the gamma distribution, compared with the bounds of Chen and Rubin, those of Lyon (dotted), and the best of the known bounds (Chen and Rubin, Berg and Pedersen, Gaunt and Merkle, Lyon).

![Simple bounds of the median of the inverse Gaussian distribution](assets/fig_rational.png)

> Figure 8 of the manuscript. Inverse Gaussian distribution: errors of the simplest bounds ($n=0$, rational functions of the parameters), in percent of the exact median, and of the best bounds of Choi, Huh, and Su. The two panels differ only by the vertical scale.

![Convergence of the bounds](assets/fig_convergence.png)

> Figure 7 of the manuscript. Gap after $n$ steps. Left: implied volatility. Right: median of the gamma distribution, starting from the interval of Chen and Rubin and from the best of the known bounds. Dashed: bisection.

![The circle of the integral formula](assets/fig_circle.png)

> Figure 4 of the manuscript. The median is a quotient of two integrals on an explicit circle (Theorem 9.1). Colors give the argument of a function which vanishes at the median; the circle encloses this zero and no other. White curves: level lines of the modulus.

## Reproduce the figures

| Script | What it does |
| :--- | :--- |
| [`make_figures.py`](paper/figures/make_figures.py) | Computes and draws the figures of the manuscript. The proof structure is drawn by [`proof_structure.tex`](paper/figures/proof_structure.tex). |

```sh
cd paper/figures
python -m pip install numpy scipy mpmath matplotlib
python make_figures.py
```

The proofs do not depend on any numerical computation.

## Build the manuscript

```sh
cd paper
latexmk -pdf black-scholes-implied-volatility-gig-median.tex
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
