"""Numerical checks for the results on quantile functions.   python check_classification.py

1. Explicit cases of the classification: gamma distribution of integer shape (first-order equation), density x^(p-1) exp(A x^(2p) + B x^p).
2. Rational solutions of v' + (f'/f) v = 1 for many pairs (p, S): exact linear algebra, compared with the predicted cases.
3. The forward price varies: v^2 + 8 log(F - C) stays small compared with v^2 as F decreases to C.
4. The shape of the gamma distribution varies: derivative of the quantile along the curves q = const * alpha^(1/p), against finite differences, in the two forms used in the proof.
"""
import math, itertools, mpmath as mp, sympy as sp
mp.mp.dps = 30

def gamma_quantile(p, a): return mp.findroot(lambda x: mp.gammainc(p, 0, x, regularized=True) - a, max(p - .3, .05) if p > .5 else (a*mp.gamma(1+p))**(1/p))

def part1():
    err = 0
    for p in (1, 2, 3, 6):
        for a in (.1, .5, .93):
            h = mp.mpf(10)**-8; x = gamma_quantile(p, a); dx = (gamma_quantile(p, a+h) - gamma_quantile(p, a-h))/(2*h)
            v = -sum(mp.ff(p-1, j)/x**j for j in range(p)); err = max(err, abs((a-1)*dx/v - 1))
    print('1. (alpha - 1) x\' = v(x), gamma of shape 1, 2, 3, 6: largest relative error %.1e' % err)
    err = 0; Q = lambda u: mp.sqrt(2)*mp.erfinv(2*u-1); Phi = mp.ncdf
    for p, A, B in ((mp.mpf(1)/2, -1, 0), (mp.mpf(3)/2, -2, 0), (2, -.5, 1.5), (1, -1, .7)):
        t = lambda x: mp.sqrt(-2*A)*(x**p + mp.mpf(B)/(2*A)); Z = mp.quad(lambda x: x**(p-1)*mp.exp(A*x**(2*p)+B*x**p), [0, .5, 1, 2, 4, 9, 60])
        for x in (.3, 1.1): 
            a = mp.quad(lambda s: s**(p-1)*mp.exp(A*s**(2*p)+B*s**p), [0, x/8, x/2, x])/Z; c = Phi(t(mp.mpf(0)))
            tt = Q(c + a*(1-c)); xx = (tt/mp.sqrt(-2*A) - mp.mpf(B)/(2*A))**(1/mp.mpf(p)); err = max(err, abs(xx/x-1))
    print('   formula with the inverse normal distribution function: largest relative error %.1e' % err)

x = sp.symbols('x')
def rational_solution(p, S):
    """exponents of a Laurent polynomial v with v' + ((p-1)/x + S') v = 1, or None; S is a dict exponent -> coefficient"""
    lo = min(-1, -max([p, 0])) - 8 if p == int(p) else -8; idx = list(range(int(lo), 9)); c = sp.symbols('c0:%d' % len(idx)); eq = {}
    for ci, i in zip(c, idx):
        eq[i-1] = eq.get(i-1, 0) + (i + p - 1)*ci
        for m, s in S.items(): eq[i+m-1] = eq.get(i+m-1, 0) + m*s*ci
    eq[0] = eq.get(0, 0) - 1
    sol = sp.linsolve([sp.nsimplify(e) for e in eq.values()], c)
    return None if sol == sp.EmptySet else [i for i, ci in zip(idx, list(sol)[0]) if ci != 0]
def part2():
    bad = 0; n = 0
    for p2 in range(1, 15):                                                      # gamma: p = p2/2
        p = sp.Rational(p2, 2); r = rational_solution(p, {1: -1}); n += 1; bad += (r is not None) != (p == int(p))
    for p2, r_ in itertools.product(range(1, 13), (2, 3, 4)):                     # generalized gamma: exponent r_
        p = sp.Rational(p2, 2); r = rational_solution(p, {r_: -1}); n += 1; bad += (r is not None) != (p/r_ == int(p/r_))
    for p2, a, b in itertools.product(range(-6, 7), (1, 2), (1, 3)):              # both signs
        n += 1; bad += rational_solution(sp.Rational(p2, 2), {1: -a, -1: -b}) is not None
    for p in range(1, 7): n += 1; r = rational_solution(sp.Integer(p), {4: -1, 2: -1}); bad += (r is not None)
    print('2. rational solutions: %d pairs (p, S), %d disagreements with the prediction' % (n, bad))

def part3():
    for e in (4, 10, 30, 100):
        mp.mp.dps = e + 25; K, C = mp.mpf('1.2'), mp.mpf('0.1'); F = C + mp.mpf(10)**-e; k = mp.log(K/F)
        g = lambda v: mp.log((mp.erfc((v/2 - k/v)/mp.sqrt(2)) + mp.exp(k)*mp.erfc((v/2 + k/v)/mp.sqrt(2)))/2) - mp.log((F-C)/F)
        v = mp.findroot(g, (mp.sqrt(8*e*mp.log(10)), mp.sqrt(8*e*mp.log(10))+1)); print('3. F - C = 1e-%d: v = %s, v^2/(-8 log(F - C)) = %s' % (e, mp.nstr(v, 8), mp.nstr(v**2/(8*e*mp.log(10)), 6)))
    mp.mp.dps = 30

def part4():
    err = 0; h = mp.mpf(10)**-9
    for p, a, kap in ((.3, .5, 1), (.45, .2, .8), (.8, .5, 1.1), (1.7, .6, .9)):
        p, a, kap = map(mp.mpf, (p, a, kap)); lam = -mp.log(a); X = lambda s: gamma_quantile(s, a*kap**s); x0 = X(p); dx = (X(p+h)-X(p-h))/(2*h)
        J = [mp.quad(lambda s: s**(p-1)*mp.log(s)**j*mp.exp(-s), [0, x0/1000, x0/50, x0/5, x0]) for j in (0, 1)]
        W = (mp.log(J[0]) - mp.loggamma(p))/p
        H = x0**(1-p)*mp.exp(x0)*((lam/p + W + mp.digamma(p))*J[0] - J[1]); err = max(err, abs(H/dx-1))
        M = lambda s: 1 + s*mp.nsum(lambda j: (-x0)**j/((s+j)*mp.factorial(j)), [1, mp.inf]); b = lam/p**2 + mp.digamma(1+p)/p - mp.loggamma(1+p)/p**2
        H2 = x0*mp.exp(x0)*(b*M(p) + M(p)*mp.log(M(p))/p**2 - mp.diff(M, p)/p); err = max(err, abs(H2/dx-1))
    print('4. derivative of the gamma quantile in the shape: largest relative error %.1e' % err)

if __name__ == '__main__': part1(); part2(); part3(); part4()
