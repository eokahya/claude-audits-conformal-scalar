"""check_flat.py -- flat-space structure: A (134), the flat <R^1 R^1>, and the flat relations among the C's of A (67).

Paper A = arXiv:1409.7753v2.  Independent of derived.py.

Purpose and equations checked
    (a) A (134):  T^A + T^B + T^C = 2 eta_{mu(rho} eta_{sigma)nu} - 2/(D-2) eta_{mu nu} eta_{rho sigma}.
        Componentwise with exact rationals at D = 4..8, and at symbolic D on a 5-dimensional index set (which
        contains every index pattern of a rank-4 tensor built from u and etabar, so the check holds for all D).
    (b) Flat <R^1 R^1> in momentum space (symbolic components, D = 4..7):
        Pi_{mu nu}(k) T_flat^{mu nu rho sigma} Pi_{rho sigma}(-k) = -2(D-1)/(D-2) (k^2)^2,   Pi = k k - eta k^2,
        i.e. <R^1(x) R^1(x')>_flat = -2(D-1)/(D-2) kappa^2 d^4 i Delta = -2(D-1)/(D-2) kappa^2 i d^2 delta^D: local.
    (c) Position space, numerical (30 digits), D = 4, 5: for a generic smooth G(x-x') = (c + |dx|^2 - deta^2)^(-p),
        the four terms of (26) with the flat tensor equal -2(D-1)/(D-2) d^4 G (true partial derivatives in x, x').
    (d) For the massless propagator G0 = (dx^2)^(1-D/2): d^2 G0 = 0 pointwise (x != x'), so the flat 3-point
        bracket vanishes pointwise: its content is purely local (D = 4, 5, numerical).
    (e) The seven structures of A (66) with A = B = C = G (flat): derived coefficients reproduce -2(D-1)/(D-2) d^4 G;
        the printed (67) do not (numerical, D = 4, 5).
    (f) Flat relations at general D (symbolic): with d0' = -d0, the seven structures reduce to
        (C1a+C1c) t^2 + (C2a+C2c) s^2 + [2(C3a+C3c) - Cb] s t, which must equal -2(D-1)/(D-2)(t-s)^2:
        R1: C1a+C1c = -2(D-1)/(D-2),  R2: C2a+C2c = -2(D-1)/(D-2),  R3: 2(C3a+C3c) - Cb = 4(D-1)/(D-2).

Expected result   (a)-(d) True / residuals < 1e-25; (e) derived True, printed False; (f) derived 0,0,0; printed
                  R1, R3 nonzero.
Runtime  ~40 s.     Run: python3 check_flat.py
"""
import itertools
import random
import sympy as sp
import mpmath as mp
import printed_inputs as PI

mp.mp.dps = 30
Dsym = sp.Symbol('D')


def comps_symbolic(n_idx, dd):
    """T^A, T^B, T^C and the flat tensor (lower indices) on an index set of size n_idx, coefficient dimension dd."""
    u = [1 if m == 0 else 0 for m in range(n_idx)]
    eta = [[(-1 if m == 0 else 1) if m == n else 0 for n in range(n_idx)] for m in range(n_idx)]
    eb = [[eta[m][n] + u[m] * u[n] for n in range(n_idx)] for m in range(n_idx)]
    TA = lambda m, n, r, s: eb[m][r] * eb[s][n] + eb[m][s] * eb[r][n] - 2 / (dd - 3) * eb[m][n] * eb[r][s]
    TB = lambda m, n, r, s: -(u[m] * eb[n][r] * u[s] + u[m] * eb[n][s] * u[r] + u[n] * eb[m][r] * u[s] + u[n] * eb[m][s] * u[r])
    fT = lambda m, n: (dd - 3) * u[m] * u[n] + eb[m][n]
    TC = lambda m, n, r, s: 2 / ((dd - 3) * (dd - 2)) * fT(m, n) * fT(r, s)
    Tf = lambda m, n, r, s: eta[m][r] * eta[s][n] + eta[m][s] * eta[r][n] - 2 / (dd - 2) * eta[m][n] * eta[r][s]
    return TA, TB, TC, Tf, eta


def check_134():
    res = {}
    for Dv in range(4, 9):
        Tc = PI.T_components(Dv)                                # literal printed (44)-(46)
        _, _, _, Tf, _ = comps_symbolic(Dv, sp.Integer(Dv))
        res[Dv] = all(sp.simplify(Tc['A'](*ix) + Tc['B'](*ix) + Tc['C'](*ix) - Tf(*ix)) == 0
                      for ix in itertools.product(range(Dv), repeat=4))
    TA, TB, TC, Tf, _ = comps_symbolic(5, Dsym)
    res['general D (5-index patterns)'] = all(sp.simplify(TA(*ix) + TB(*ix) + TC(*ix) - Tf(*ix)) == 0
                                              for ix in itertools.product(range(5), repeat=4))
    return res


def check_momentum():
    res = {}
    for Dv in range(4, 8):
        d = sp.Integer(Dv)
        _, _, _, Tf, eta = comps_symbolic(Dv, d)
        k = sp.symbols(f'k0:{Dv}')
        kk = sum(eta[m][m] * k[m]**2 for m in range(Dv))       # k^2 (eta^{mm} = eta_{mm})
        ku = [eta[m][m] * k[m] for m in range(Dv)]             # Pi with upper indices contracts T with lower indices
        Piu = lambda kv, m, n: kv[m] * kv[n] - eta[m][n] * kk  # eta^{mn} numerically equal to eta_{mn}
        km = [-v for v in ku]
        tot = sum(Piu(ku, m, n) * Tf(m, n, r, s) * Piu(km, r, s) for m, n, r, s in itertools.product(range(Dv), repeat=4))
        res[Dv] = sp.expand(tot + 2 * (d - 1) / (d - 2) * kk**2) == 0
    return res


class Deriv:
    def __init__(self, expr):
        self.cache = {(): expr}

    def __call__(self, vars_):
        key = tuple(sorted(vars_, key=lambda v: v.name))
        if key not in self.cache:
            self.cache[key] = sp.diff(self(key[:-1]), key[-1])
        return self.cache[key]


def position_checks(Dv, npts=2, seed=7):
    d = sp.Integer(Dv)
    X = sp.symbols(f'x0:{Dv}', real=True)
    Y = sp.symbols(f'y0:{Dv}', real=True)
    dx2 = sum((X[i] - Y[i])**2 for i in range(1, Dv)) - (X[0] - Y[0])**2
    G = (sp.Rational(3, 2) + dx2)**sp.Rational(-7, 10)
    G0 = dx2**(1 - sp.Rational(Dv, 2))
    _, _, _, Tf, eta = comps_symbolic(Dv, d)
    etad = [eta[m][m] for m in range(Dv)]
    R = range(Dv)
    Tup = lambda m, n, r, s: etad[m] * etad[n] * etad[r] * etad[s] * Tf(m, n, r, s)
    rng = random.Random(seed)
    rows = []
    for fun, name in ((G, 'G'), (G0, 'G0')):
        Dd = Deriv(fun)
        for _ in range(npts):
            while True:
                pt = {X[m]: sp.Rational(rng.randint(-20, 20), 10) for m in R}
                pt.update({Y[m]: sp.Rational(rng.randint(-20, 20), 10) for m in R})
                if dx2.subs(pt) > sp.Rational(1, 2):
                    break
            num = lambda e: mp.mpf(sp.N(e.subs(pt), 40))
            M = {}
            for m, n in itertools.combinations_with_replacement(R, 2):
                for r, s in itertools.combinations_with_replacement(R, 2):
                    M[(m, n, r, s)] = num(Dd([X[m], X[n], Y[r], Y[s]]))
            Mf = lambda m, n, r, s: M[(min(m, n), max(m, n), min(r, s), max(r, s))]
            bb = sum(etad[m] * etad[r] * Mf(m, m, r, r) for m in R for r in R)
            t1 = sum(Tup(m, m, r, r) * etad[m] * etad[r] for m in R for r in R) * bb
            t2 = -sum(Tup(m, n, r, r) * etad[r] * sum(etad[g] * Mf(m, n, g, g) for g in R) for m, n, r in itertools.product(R, R, R))
            t3 = -sum(Tup(m, m, r, s) * etad[m] * sum(etad[g] * Mf(g, g, r, s) for g in R) for m, r, s in itertools.product(R, R, R))
            t4 = sum(Tup(m, n, r, s) * Mf(m, n, r, s) for m, n, r, s in itertools.product(R, R, R, R))
            br = t1 + t2 + t3 + t4
            box2 = sum(etad[m] * etad[n] * num(Dd([X[m], X[m], X[n], X[n]])) for m in R for n in R)   # d^4 G
            target = -2 * mp.mpf(Dv - 1) / (Dv - 2) * box2
            # seven structures with A = B = C = fun
            sp_ = range(1, Dv)
            S1 = Mf(0, 0, 0, 0)
            S2 = sum(num(Dd([X[i], X[i], X[j], X[j]])) for i in sp_ for j in sp_)
            S3 = sum(num(Dd([X[i], X[i], X[0], X[0]])) for i in sp_) + sum(Mf(i, i, 0, 0) for i in sp_)
            Sb = sum(num(Dd([X[i], X[i], X[0], Y[0]])) for i in sp_)

            def seven(C):
                C = {k_: mp.mpf(sp.N(sp.sympify(v).subs(PI.D, d), 40)) for k_, v in C.items()}
                return ((C['C1a'] + C['C1c']) * S1 + (C['C2a'] + C['C2c']) * S2 + (C['C3a'] + C['C3c']) * S3
                        + C['Cb'] * Sb)
            Cder = {'C1a': -4 * (d - 1) / (d - 3), 'C2a': -2 * (d - 2) / (d - 3), 'C3a': 4 * (d - 2) / (d - 3),
                    'Cb': 4, 'C1c': 2 * (d - 1)**2 / ((d - 3) * (d - 2)), 'C2c': 2 / ((d - 3) * (d - 2)),
                    'C3c': -2 * (d - 1) / ((d - 3) * (d - 2))}
            scale = max(abs(br), abs(t4), mp.mpf(1))
            rows.append((name, br, target, abs(br - target) / scale, abs(seven(Cder) - br) / scale,
                         abs(seven(PI.P67) - br) / scale, box2))
    return rows


def flat_relations():
    t, s = sp.symbols('t s')
    d = Dsym

    def red(C):
        expr = (C['C1a'] + C['C1c']) * t**2 + (C['C2a'] + C['C2c']) * s**2 + (2 * (C['C3a'] + C['C3c']) - C['Cb']) * s * t
        target = -2 * (d - 1) / (d - 2) * (t - s)**2
        P = sp.Poly(sp.expand(expr - target), t, s)
        nz = {str(m): sp.factor(c) for m, c in zip(P.monoms(), P.coeffs()) if sp.simplify(c) != 0}
        return nz or 'all zero (R1 = R2 = R3 = 0)'
    Cder = {'C1a': -4 * (d - 1) / (d - 3), 'C2a': -2 * (d - 2) / (d - 3), 'C3a': 4 * (d - 2) / (d - 3), 'Cb': 4,
            'C1c': 2 * (d - 1)**2 / ((d - 3) * (d - 2)), 'C2c': 2 / ((d - 3) * (d - 2)),
            'C3c': -2 * (d - 1) / ((d - 3) * (d - 2))}
    Cpr = {k_: v.subs(PI.D, d) for k_, v in PI.P67.items()}
    return red(Cder), red(Cpr)


if __name__ == '__main__':
    print('(a) A (134) componentwise:', check_134())
    print('(b) momentum space Pi(k) T_flat Pi(-k) == -2(D-1)/(D-2) (k^2)^2 :', check_momentum())
    print('(c)-(e) position space (30 digits): columns = function, bracket(26)_flat, -2(D-1)/(D-2) d^4G,'
          ' rel.res, rel.res seven(derived), rel.res seven(printed), d^4 G')
    for Dv in (4, 5):
        for name, br, tg, r1, r2, r3, b2 in position_checks(Dv):
            print(f'  D={Dv} {name:>2}: {mp.nstr(br, 10):>18} {mp.nstr(tg, 10):>18}  {mp.nstr(r1, 3):>9}'
                  f'  {mp.nstr(r2, 3):>9}  {mp.nstr(r3, 5):>9}   d^4G = {mp.nstr(b2, 5)}')
    rd, rp = flat_relations()
    print('(f) flat relations, residual polynomial coefficients (t = d0^2, s = nabla^2):')
    print('    derived (67):', rd)
    print('    printed (67):', rp)
