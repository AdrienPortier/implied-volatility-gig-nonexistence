"""Draws assets/function_classes.png: the classes of functions and the results of the paper.

Usage: python function_classes.py
Needs matplotlib and LaTeX.
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

plt.rcParams.update({"text.usetex": True, "font.family": "serif", "font.size": 10,
                     "text.latex.preamble": r"\usepackage{amsmath}"})
BLUE = "#1f4e8c"
WIDTH, STEP, LINE, GAP, PAD = 7.95, 0.17, 0.18, 0.08, 0.14
GREYS = ["1.0", "0.96", "0.91", "0.85"]

NOT = "not in the class"  # first entry of an item drawn with a cross

# Each class: title, short description, known functions, results of the paper.
# An item is a list of lines. The classes are listed from the largest one.
CLASSES = [
    ("All analytic functions", "listed here: no algebraic differential equation",
     [[r"$\Gamma(x)$: H\"older (1886)"]],
     [[r"quantile of the gamma distribution,", r"as a function of its shape $p$ (Theorem 1.6)"]]),
    ("Differentially algebraic functions", "algebraic differential equation of any order",
     [[r"solutions of the first Painlev\'e equation", r"$y''=6y^2+x$"]],
     [[r"\textbf{implied volatility for} $\boldsymbol{K\neq F}$\textbf{:} not explicit",
       r"(Theorem 1.1), equation of order two (Cor.~1.4)"],
      [r"median of the GIG distribution for $p\neq0$,", r"as a function of $a$ or $b$ (Theorem 1.5)"],
      [r"quantile of the $\chi^2_\nu$ distribution, as a function", r"of its order, for $\nu=3,5,7,\dots$ (Corollary 1.10)"]]),
    ("Explicit functions", "Definition 1: finitely many steps",
     [[r"implied volatility for $K=F$:", r"$v=2\,\Phi^{-1}\bigl((1+c)/2\bigr)$"],
      [r"$\tan x$, Lambert function"]],
     [[r"quantile of the $\chi^2_\nu$ distribution, as a function", r"of its order, for $\nu=1,4,6,8,\dots$ (Cor.~1.10)"]]),
    ("D-finite functions", "linear equation with polynomial coefficients",
     [[r"$e^x$, $\log x$, $\Phi(x)$, Bessel functions"],
      [r"median of GIG$(0,a,b)$: $\sqrt{b/a}$"],
      [r"quantile of the $\chi^2_2$ distribution: $-2\log(1-\alpha)$"],
      [NOT, r"\textbf{implied volatility:} not in this class,", r"jointly in spot, strike, and option price:", r"Gerhold (2013)"]],
     [[NOT, r"\textbf{implied volatility for} $\boldsymbol{K\neq F}$\textbf{:} not in this", r"class, in the option price, the strike, or the", r"forward price separately (Theorem 1.1)"]]),
]


def column_height(items):
    return sum(LINE * len([t for t in lines if t != NOT]) + GAP for lines in items)


def draw_items(ax, x, y, items, new):
    colour = BLUE if new else "black"
    for lines in items:
        if lines[0] == NOT:
            lines = lines[1:]
            ax.plot(x, y - LINE / 2, "x", ms=5.5, mew=1.5, color=colour)
        else:
            ax.plot(x, y - LINE / 2, "s" if new else "o", ms=4.6, mew=0.9, mec=colour,
                    mfc=BLUE if new else "white")
        for i, line in enumerate(lines):
            ax.text(x + 0.12, y - LINE * (i + 0.5), line, va="center_baseline", color=colour)
        y -= LINE * len(lines) + GAP


def draw(classes, name):
    heights = [0.34 + max(column_height(c[2]), column_height(c[3])) + 0.04 for c in classes]
    n = len(classes)
    bottom = 0.12
    height = bottom + PAD * (n - 1) + sum(heights) + 0.42
    fig = plt.figure(figsize=(WIDTH, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH)
    ax.set_ylim(0, height)
    ax.axis("off")
    middle = 3.86
    top = height - 0.42
    ax.text(0.2, height - 0.21, r"\textbf{Known functions and results}", va="center")
    ax.text(middle + 0.12, height - 0.21, r"\textbf{Results of this paper}", va="center", color=BLUE)
    for k, (title, text, known, new) in enumerate(classes):
        x = 0.06 + STEP * k
        y0 = bottom + PAD * k
        ax.add_patch(Rectangle((x, y0), WIDTH - 2 * x, top - y0, fc=GREYS[k], ec="black", lw=0.9, zorder=k - 10))
        label = r"\textbf{%s}" % title + (r"\quad{\small(%s)}" % text if text else "")
        ax.text(x + 0.12, top - 0.17, label, va="center")
        y = top - 0.34
        draw_items(ax, x + 0.2, y, known, False)
        draw_items(ax, middle + 0.2, y, new, True)
        ax.plot([middle, middle], [top - heights[k] + 0.08, y - 0.01], color="0.45", lw=0.8, ls=(0, (4, 3)))
        top -= heights[k]
    here = os.path.dirname(os.path.abspath(__file__))
    fig.savefig(os.path.join(here, "..", "assets", name), dpi=220)


if __name__ == "__main__":
    draw(CLASSES, "function_classes.png")
