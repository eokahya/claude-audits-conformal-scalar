"""check_pointwise_dS.py -- pointwise check of A (26) -> A (66) in explicit de Sitter conformal coordinates.

Paper A = arXiv:1409.7753v2.  Independent of derived.py: it differentiates actual functions of the coordinates.

Purpose and equations checked
    (a) For spacelike x != x' (where all contact terms vanish) and generic functions of y,
            i Delta_A -> fA = y^alA + k ln(a a'),   i Delta_B -> fB = y^alB,   i Delta_C -> fC = y^alC
        (non-integer exponents; A (47) structure, the log term included), build the graviton two-point function
        X^{mu nu rho sigma}(x;x') = sum_I T_I^{mu nu rho sigma} f_I(y(x;x')) with T^I from A (32), (44)-(46), and
        evaluate the bracket of A (26),  sum Pi_{mu nu}(d) X^{mu nu rho sigma} Pi_{rho sigma}(d'),  with true partial
        derivatives d = d/dx, d' = d/dx' (no use of A (61)).  Compare with the seven structures of A (66) evaluated as
        printed (nabla^2 = unprimed spatial Laplacian, d0' = d/deta'), with
          - the derived coefficients                (expected residual ~ 1e-25 relative)
          - the printed A (67)                       (expected O(1) residual)
        Also: the structure lemma Pi X Pi == the four printed-type terms is NOT assumed here; the four terms of (26)
        are evaluated directly as well.  D = 4 and D = 5, three random spacelike pairs each, 30 digits.
    (b) k ln(a a') contributes exactly zero to every term of (26) and to every structure of (66) (symbolic).
    (c) Side checks: A (62)  Box = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 nabla^2  (symbolic, D=4,5);
        A (63)  (a a')^(D/2-1) F(y) = Gamma(D/2-1)/(4 pi)^(D/2) (4/Dx^2)^(D/2-1)  (symbolic, general D).

Expected result   (a) derived: max relative residual < 1e-20 ; printed: relative residual of order 1e-1..1e0
                  (b) True ; (c) True, True.
Runtime  ~60-120 s.      Run: python3 check_pointwise_dS.py
"""
import itertools
import random
import sympy as sp
import mpmath as mp
import printed_inputs as PI

mp.mp.dps = 30
H = sp.Rational(7, 10)
kk = sp.Rational(3, 7)                       # the constant k of A (47) (value irrelevant)
alA, alB, alC = sp.Rational(-7, 5), sp.Rational(-9, 10), sp.Rational(-13, 10)

C_der = lambda d: {'C1a': -4 * (d - 1) / (d - 3), 'C2a': -2 * (d - 2) / (d - 3), 'C3a': 4 * (d - 2) / (d - 3),
                   'Cb': sp.Integer(4), 'C1c': 2 * (d - 1)**2 / ((d - 3) * (d - 2)),
                   'C2c': 2 / ((d - 3) * (d - 2)), 'C3c': -2 * (d - 1) / ((d - 3) * (d - 2))}


def setup(Dv):
    X = sp.symbols(f'x0:{Dv}', real=True)
    Y = sp.symbols(f'y0:{Dv}', real=True)          # x'
    a = -1 / (H * X[0]); ap = -1 / (H * Y[0])
    yy = a * ap * H**2 * (sum((X[i] - Y[i])**2 for i in range(1, Dv)) - (X[0] - Y[0])**2)
    f = {'A': yy**alA + kk * sp.log(a * ap), 'B': yy**alB, 'C': yy**alC}
    return X, Y, a, ap, yy, f


class Deriv:
    """memoized partial derivatives of a sympy expression w.r.t. a multiset of variables"""
    def __init__(self, expr):
        self.cache = {(): expr}

    def __call__(self, vars_):
        key = tuple(sorted(vars_, key=lambda v: v.name))
        if key not in self.cache:
            self.cache[key] = sp.diff(self(key[:-1]), key[-1])
        return self.cache[key]


def run(Dv, npts=3, seed=1):
    d = sp.Integer(Dv)
    X, Y, a, ap, yy, f = setup(Dv)
    R = range(Dv)
    sp_ = range(1, Dv)
    etad = [-1] + [1] * (Dv - 1)
    Tl = PI.T_components(Dv)
    Tup = {I: (lambda I_: (lambda m, n, r, s: etad[m] * etad[n] * etad[r] * etad[s] * Tl[I_](m, n, r, s)))(I)
           for I in 'ABC'}
    Ds = {I: Deriv(f[I]) for I in 'ABC'}
    rng = random.Random(seed)
    out = []
    for _ in range(npts):
        while True:
            pt = {X[0]: sp.Rational(-rng.randint(5, 30), 10), Y[0]: sp.Rational(-rng.randint(5, 30), 10)}
            for i in sp_:
                pt[X[i]] = sp.Rational(rng.randint(-20, 20), 10)
                pt[Y[i]] = sp.Rational(rng.randint(-20, 20), 10)
            if yy.subs(pt) > sp.Rational(1, 2):
                break
        num = lambda e: mp.mpf(sp.N(e.subs(pt), 40))
        val = {}
        for I in 'ABC':
            # mixed derivatives M[m,n,r,s] = d_m d_n d'_r d'_s f_I
            M = {}
            for m, n in itertools.combinations_with_replacement(R, 2):
                for r, s in itertools.combinations_with_replacement(R, 2):
                    M[(m, n, r, s)] = num(Ds[I]([X[m], X[n], Y[r], Y[s]]))
            Mf = lambda m, n, r, s: M[(min(m, n), max(m, n), min(r, s), max(r, s))]
            # the four terms of (26) directly
            boxx_boxxp = sum(etad[m] * etad[r] * Mf(m, m, r, r) for m in R for r in R)
            t1 = sum(Tup[I](m, n, r, s) * etad[m] * (1 if m == n else 0) * etad[r] * (1 if r == s else 0)
                     for m, n, r, s in itertools.product(R, R, R, R)) * boxx_boxxp
            t2 = -sum(Tup[I](m, n, r, r) * etad[r] * sum(etad[g] * Mf(m, n, g, g) for g in R)
                      for m, n, r in itertools.product(R, R, R))
            t3 = -sum(Tup[I](m, m, r, s) * etad[m] * sum(etad[g] * Mf(g, g, r, s) for g in R)
                      for m, r, s in itertools.product(R, R, R))
            t4 = sum(Tup[I](m, n, r, s) * Mf(m, n, r, s) for m, n, r, s in itertools.product(R, R, R, R))
            br = t1 + t2 + t3 + t4
            # seven-structure pieces, evaluated as printed in (66)
            S1 = Mf(0, 0, 0, 0)
            S2 = sum(num(Ds[I]([X[i], X[i], X[j], X[j]])) for i in sp_ for j in sp_)
            S3 = sum(num(Ds[I]([X[i], X[i], X[0], X[0]])) for i in sp_) + sum(Mf(i, i, 0, 0) for i in sp_)
            Sb = sum(num(Ds[I]([X[i], X[i], X[0], Y[0]])) for i in sp_)
            val[I] = dict(br=br, S1=S1, S2=S2, S3=S3, Sb=Sb)
        lhs = val['A']['br'] + val['B']['br'] + val['C']['br']

        def seven(C):
            C = {k: mp.mpf(sp.N(sp.sympify(v).subs(PI.D, d), 40)) for k, v in C.items()}
            return (C['C1a'] * val['A']['S1'] + C['C2a'] * val['A']['S2'] + C['C3a'] * val['A']['S3']
                    + C['Cb'] * val['B']['Sb']
                    + C['C1c'] * val['C']['S1'] + C['C2c'] * val['C']['S2'] + C['C3c'] * val['C']['S3'])
        rd = seven(C_der(d)); rp = seven(PI.P67)
        out.append((pt, lhs, abs(lhs - rd) / abs(lhs), abs(lhs - rp) / abs(lhs)))
    return out


def klog_check(Dv):
    X, Y, a, ap, yy, f = setup(Dv)
    g = sp.log(a * ap)
    R = range(Dv)
    mixed = all(sp.simplify(sp.diff(g, X[m], X[n], Y[r], Y[s])) == 0
                for m, n in itertools.combinations_with_replacement(R, 2)
                for r, s in itertools.combinations_with_replacement(R, 2))
    lap = lambda e: sum(sp.diff(e, X[i], 2) for i in range(1, Dv))
    s1 = sp.simplify(sp.diff(g, X[0], 2, Y[0], 2)) == 0
    s2 = sp.simplify(lap(lap(g))) == 0
    s3 = sp.simplify(lap(sp.diff(g, X[0], 2) + sp.diff(g, Y[0], 2))) == 0
    single = sp.simplify(sp.diff(g, X[0], 2))                     # nonzero: the nabla^2 matters in s3
    return mixed, s1 and s2 and s3, single


def side_checks():
    res = []
    Hs, eta0 = sp.symbols('H eta', positive=True)
    for Dv in (4, 5):
        Xc = sp.symbols(f'x0:{Dv}')
        a = -1 / (Hs * Xc[0])
        phi = sp.Function('phi')(*Xc)
        lhs = 1 / a**Dv * (sp.diff(a**(Dv - 2) * (-1) * sp.diff(phi, Xc[0]), Xc[0])
                           + sum(sp.diff(a**(Dv - 2) * sp.diff(phi, Xc[i]), Xc[i]) for i in range(1, Dv)))
        rhs = -a**-2 * sp.diff(phi, Xc[0], 2) - (Dv - 2) * Hs / a * sp.diff(phi, Xc[0]) \
            + a**-2 * sum(sp.diff(phi, Xc[i], 2) for i in range(1, Dv))
        res.append(sp.simplify(lhs - rhs) == 0)
    Dg, aa, ap, Dx2 = sp.symbols('D a ap Dx2', positive=True)
    F = Hs**(Dg - 2) / (4 * sp.pi)**(Dg / 2) * sp.gamma(Dg / 2 - 1) * (4 / (aa * ap * Hs**2 * Dx2))**(Dg / 2 - 1)
    flat = sp.gamma(Dg / 2 - 1) / (4 * sp.pi)**(Dg / 2) * (4 / Dx2)**(Dg / 2 - 1)
    res.append(sp.simplify(sp.powsimp(sp.expand_power_base((aa * ap)**(Dg / 2 - 1) * F, force=True), force=True)
                           - sp.powsimp(sp.expand_power_base(flat, force=True), force=True)) == 0)
    return res


if __name__ == '__main__':
    print('(a) pointwise test of (26) -> (66), spacelike points, fA = y^(-7/5) + k ln(aa\'), fB = y^(-9/10),'
          ' fC = y^(-13/10)')
    for Dv in (4, 5):
        for pt, lhs, rd, rp in run(Dv):
            print(f'  D={Dv}: bracket(26) = {mp.nstr(lhs, 12):>22}   rel.res. derived (67): {mp.nstr(rd, 3):>9}'
                  f'   rel.res. printed (67): {mp.nstr(rp, 6)}')
    print('(b) k ln(aa\'):')
    for Dv in (4, 5):
        mixed, seven0, single = klog_check(Dv)
        print(f'  D={Dv}: all d_m d_n d\'_r d\'_s ln(aa\') = 0: {mixed};  the three A-structures of (66) annihilate it:'
              f' {seven0};  but d0^2 ln(aa\') = {single} (nonzero)')
    r = side_checks()
    print('(c) A (62) Box formula, D=4:', r[0], ' D=5:', r[1], ';  A (63) (aa\')^(D/2-1) F(y) == flat propagator:', r[2])
