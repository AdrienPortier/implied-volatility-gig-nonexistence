# No Explicit Formula for Black–Scholes Implied Volatility or Generalized Inverse Gaussian Quantiles

**Adrien Portier** · Master's student in Actuarial Science, UCLouvain, Belgium

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/black-scholes-implied-volatility-gig-median.pdf)
[![Hexagon](https://img.shields.io/badge/Hexagon-2612.08905v1-0d7a72.svg)](https://hexagonmath.org/2612.08905v1)
[![Zenodo](https://img.shields.io/badge/Zenodo-25869767-1682d4.svg)](https://zenodo.org/records/25869767)
[![alphaXiv](https://img.shields.io/badge/alphaXiv-10.83249%2F1pzr--hz37-9a2036.svg)](https://www.alphaxiv.org/abs/2612.implied-volatility-generalized-inverse-gaussian-quantiles)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0008--5975--0419-A6CE39.svg)](https://orcid.org/0009-0008-5975-0419)
[![Code license: Apache-2.0](https://img.shields.io/badge/Code-Apache--2.0-blue.svg)](LICENSE)
[![Paper license: CC BY 4.0](https://img.shields.io/badge/Paper_license-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

The implied volatility is the volatility which gives the observed price of an option in the Black–Scholes formula. It is computed numerically, and no formula for it is known except at the money. The same holds for the median of the generalized inverse Gaussian distribution, which contains the inverse Gaussian and the gamma distributions. The [manuscript](paper/black-scholes-implied-volatility-gig-median.pdf) proves that neither quantity has an explicit formula, in a sense that includes all the classical special functions, and classifies the densities of the form $x^{p-1}e^{S(x)}$ whose quantile function is explicit. Explicit two-sided bounds and a circular contour integral formula are treated in the companion repository [`implied-volatility-gig-bounds`](https://github.com/AdrienPortier/implied-volatility-gig-bounds). This repository contains the [LaTeX source](paper/black-scholes-implied-volatility-gig-median.tex), the figures, and the verification script.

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
| Implied volatility | forward price, spot price, or interest rate | **no** | Theorem&nbsp;1.1(iii), Corollary&nbsp;1.2 |
| Implied volatility at one strike, when it is known at all the other strikes | price | **no** | Theorem&nbsp;1.3 |
| Median of GIG(0, <i>a</i>, <i>b</i>) | <i>a</i> or <i>b</i> | **yes:** √(<i>b</i>/<i>a</i>) | Theorem&nbsp;1.5(i) |
| Quantile of order <i>α</i> of GIG(<i>p</i>, <i>a</i>, <i>b</i>) in every other case, the inverse Gaussian distribution included | <i>a</i> or <i>b</i> | **no** | Theorem&nbsp;1.5(ii) |
| Quantile of order <i>α</i> of the gamma distribution | shape <i>p</i> | **no**, and no algebraic differential equation, even if the gamma function is admitted | Theorem&nbsp;1.6 |
| Quantile of the gamma distribution with shape <i>p</i> | order <i>α</i> | **yes** if and only if <i>p</i> = 1/2 or <i>p</i> is a positive integer | Corollary&nbsp;1.10 |
| Quantile of the <i>χ</i><sup>2</sup> distribution with <i>ν</i> degrees of freedom | order <i>α</i> | **yes** if and only if <i>ν</i> = 1 or <i>ν</i> is even | Corollary&nbsp;1.10 |

An *explicit* function (Definition 1) is obtained in finitely many steps, each of which is an algebraic operation, a solution of an algebraic differential equation of order one, a solution of a linear differential equation of any order, or an application of $\Phi$ or $\Phi^{-1}$. This includes the exponential, the logarithm, the trigonometric functions, all antiderivatives, and the Lambert, elliptic, Airy, Bessel, and hypergeometric functions.

The implied volatility nevertheless satisfies an algebraic differential equation of order two, and none of order one (Corollary 1.4). In the price variable it reads

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-iv-ode-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-iv-ode-light.svg">
    <img alt="Second-order differential equation of the implied volatility in the price" src="assets/eq-iv-ode-light.svg">
  </picture>
</p>

**Classes of functions.** The diagram compares these results with what was known. Gerhold ([arXiv:1211.4978](https://arxiv.org/abs/1211.4978), 2013) proved that the implied volatility is not D-finite jointly in the spot price, the strike, and the option price.

![Classes of functions: known functions on the left, results of this paper on the right](assets/function_classes.png)

> Made for this page. Classes of functions, from the largest to the smallest. Left: known functions and results. Right (blue): results of the manuscript. Each function is placed in the smallest of these classes in which it is known to lie. A cross marks a function that is proved not to belong to the class.

![The implied volatility as a function of the price and of the strike](assets/fig_volatility.png)

> Figure 1 of the manuscript. The implied volatility. Left: as a function of the price, for four strikes. Center: as a function of the strike, for three prices. Right: as a function of the forward price, for three prices. The cases which have an explicit formula are in orange: the curve $K=F$ on the left, single points on the other two panels.

**Which quantile functions are explicit (Theorem 1.9).** Take a density proportional to $`x^{p-1}e^{S(x)}`$ on an interval of $`]0,\infty[`$, where $S$ is a polynomial in $x$ and $1/x$. Theorem 1.9 decides, for every $p$ and $S$, whether the quantile is an explicit function of its order $\alpha$. The $\chi^2$ distribution gives the simplest example.

![Quantile functions of the chi-square distribution](assets/fig_chi2.png)

> Figure 2 of the manuscript. Quantile functions of the $\chi^2$ distribution with one to six degrees of freedom. The dashed orange curves have an explicit formula; the solid blue curves, for three and five degrees of freedom, have none.

![Structure of the proofs (Figure 3 of the manuscript)](assets/proof_structure.png)

As a function of the total variance, the Black–Scholes price is the distribution function of a last passage time of a Brownian motion with drift (Bentata and Yor, [arXiv:0806.0239](https://arxiv.org/abs/0806.0239), 2008; Madan, Roynette, and Yor, 2008). The implied volatility is therefore, up to a simple transformation, a quantile of an inverse Gaussian distribution, as observed by Schadner ([arXiv:2604.24480](https://arxiv.org/abs/2604.24480), 2026). The manuscript studies the quantiles of all the densities proportional to $x^{p-1}e^{S(x)}$, where $S$ is a polynomial in $x$ and $1/x$. A quantile satisfies a differential equation. If a formula existed, this equation would allow one to remove its last function, then the previous one, until nothing remains.

## Related papers

Explicit two-sided bounds with cubic convergence for Black–Scholes implied volatility and for the median of the generalized inverse Gaussian distribution, together with a circular contour integral formula for the median, are presented in [`AdrienPortier/implied-volatility-gig-bounds`](https://github.com/AdrienPortier/implied-volatility-gig-bounds).

## Reproduce the results

| Script | What it does |
| :--- | :--- |
| [`make_figures.py`](paper/figures/make_figures.py) | Computes and draws Figures 1 and 2 of the manuscript. The proof structure is drawn by [`proof_structure.tex`](paper/figures/proof_structure.tex). |
| [`function_classes.py`](figures/function_classes.py) | Draws the diagram of the classes of functions on this page. It needs LaTeX. |
| [`check_classification.py`](verification/check_classification.py) | Checks the formulas of Theorem&nbsp;1.9, the criterion of the theorem for 108 pairs (<i>p</i>, <i>S</i>), and two formulas used for the forward price and the gamma distribution. |

```sh
cd paper/figures
python -m pip install numpy scipy mpmath matplotlib
python make_figures.py
cd ../../figures
python function_classes.py
cd ../verification
python -m pip install -r requirements.txt
python check_classification.py
```

The proofs do not depend on any numerical computation.

## Build the paper

```sh
cd paper
latexmk -pdf black-scholes-implied-volatility-gig-median.tex
```

## Use of AI

This paper was written with extensive help from Claude Opus (Anthropic), an AI tool. It assisted with the proofs, the programs and the text. The author directed the work and is responsible for its content. The author has checked and understood all parts of the paper. The paper has not been peer reviewed, and corrections are welcome as issues in this repository.

## Citation

```bibtex
@misc{portier2026impliedvol,
  title  = {No Explicit Formula for {B}lack--{S}choles Implied Volatility or Generalized Inverse {G}aussian Quantiles},
  author = {Portier, Adrien},
  year   = {2026},
  note   = {Preprint, Hexagon 2612.08905v1},
  doi    = {10.83249/1pzr-hz37},
  url    = {https://hexagonmath.org/2612.08905v1}
}
```

## License

The paper is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and the code under the [Apache License 2.0](LICENSE).
