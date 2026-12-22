# Nonexistence of Explicit Formulas for the Black–Scholes Implied Volatility and for the Median of the Generalized Inverse Gaussian Distribution

Adrien Portier. The paper: [main.pdf](main.pdf).

We prove that two classical quantities have no explicit formula: the implied volatility of the Black–Scholes model, and the median of the generalized inverse Gaussian distribution.

- **Implied volatility.** For every strike different from the forward price, it is not an explicit function of the option price. For every price, it is not an explicit function of the strike either.
- **What "explicit" means.** A formula is an expression written in finitely many steps with the usual operations and functions, antiderivatives, the Bessel and hypergeometric functions, the normal distribution function and its inverse, and more generally the solutions of algebraic differential equations of order one and of linear differential equations of any order. The precise definition is in the introduction of the paper.
- **Bounds.** For all strikes and all prices, one evaluation of the Black–Scholes price, at any volatility, gives a lower and an upper bound of the implied volatility. When this is repeated, the number of exact digits is about tripled at each step. Similar bounds hold for the median.

## Content

| Path | Content |
| --- | --- |
| [main.tex](main.tex), [main.pdf](main.pdf) | The paper, source and compiled version. |
| [figures/](figures) | The figures of the paper and the program that draws them. |
| [verifications/](verifications) | Numerical and symbolic checks. The proofs do not use them. |

The comments and the printed output of the programs are in French.

| Program | What it checks |
| --- | --- |
| `verifications.py` | The differential equations of the proofs, the bounds of the median and the integral formula. |
| `bornes_volatilite.py` | The bounds of the implied volatility, for strikes below and above the forward price. |
| `prix_variable.py` | The differential equation of the implied volatility as a function of the price. |
| `tableau_etapes.py` | The values of the table of the bounds of the median after each step. |

## Build

```sh
latexmk -pdf main.tex
```

```sh
pip install -r requirements.txt
python3 figures/make_figures.py
python3 verifications/verifications.py
python3 verifications/bornes_volatilite.py
python3 verifications/prix_variable.py
python3 verifications/tableau_etapes.py
```

Each program runs in less than one minute.
