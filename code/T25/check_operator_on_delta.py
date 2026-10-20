"""
check_operator_on_delta.py -- T25: independent evaluation of every row (X acting on the localized delta terms).

Purpose
    Recompute every row of the (extended) Tables VII-IX WITHOUT t25lib's normal-ordered operator algebra and
    without its triangular decomposition, and compare with derived.assemble() for three input sets:
    the printed Totals (step check), the corrected R2 Totals and the R3 Totals (T22).

Method
    A local kernel  c a^p a'^r Dop[(sum_m P_m (Box/H^2)^m)(delta^D/a^D)]  acts on a test function as
        phi -> c a^p Dop[ (sum_m P_m (Box/H^2)^m)(a^(r-D) phi) ]       (kernel rule; a' constant for d_x).
    This is applied to phi = g(a) exp(i k.x) by plain sympy differentiation (Lap -> -k^2, d0 = H a^2 d/da,
    Box of (55), symbolic D, k^2, generic g), and the result is decomposed on the 16 structures
    S1..S9, Q1..Q3, R1..R4 by solving the linear system for the coefficients of g^(j) k^(2l) a^q
    (uniqueness is checked).  P_m are built here from the Totals with (145)-(147) and the (1/y)^(D+1) rule,
    re-entered by hand (not imported from t25lib).

Expected: every row agrees with derived.py (exact, general D).   Runtime: about 2-3 min.
Run:  python3 check_operator_on_delta.py
"""
import time
import sympy as sp

import printed_inputs as PI
import corrected_inputs as CI
import derived as DV

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
a, k2 = sp.symbols('a k2', positive=True)
g = sp.Function('g')
G = g(a)


def d0(e): return H * a**2 * sp.diff(e, a)
def lap(e): return -k2 * e
def box(e): return -a**-2 * d0(d0(e)) - (D - 2) * H / a * d0(e) + a**-2 * lap(e)
def boxn(e, m):
    for _ in range(m):
        e = box(e)
    return e


BASIS = {
    'S1': a**2 * boxn(G, 2), 'S2': H**2 * a**2 * box(G), 'S3': H**4 * a**2 * G, 'S4': H**2 * lap(G),
    'S5': H * a * d0(box(G)), 'S6': H**3 * a * d0(G), 'S7': lap(box(G)), 'S8': a**-2 * lap(lap(G)),
    'S9': H / a * lap(d0(G)),
    'Q1': a / H * d0(boxn(G, 2)), 'Q2': 1 / (H * a) * lap(d0(box(G))), 'Q3': a**-3 / H * lap(lap(d0(G))),
    'R1': a**2 / H**2 * boxn(G, 3), 'R2': lap(boxn(G, 2)) / H**2, 'R3': a**-2 / H**2 * lap(lap(box(G))),
    'R4': a**-4 / H**2 * lap(lap(lap(G))),
}
NDER = 6
DERIVS = [sp.Derivative(G, (a, m)) for m in range(NDER, 0, -1)] + [G]
GS = sp.symbols('G6 G5 G4 G3 G2 G1 G0')


def to_poly(expr):
    e = expr
    for dd, s in zip(DERIVS, GS):
        e = e.subs(dd, s)
    e = sp.powsimp(sp.expand(e * a**30), force=True)
    num, den = sp.fraction(sp.together(e))
    if den.has(a) or den.has(k2) or any(den.has(s) for s in GS):
        raise RuntimeError('non-polynomial denominator %s' % den)
    return sp.Poly(sp.expand(num), *GS, k2, H, a)




def decompose(expr):
    # subtract BEFORE converting: to_poly drops a constant overall denominator, which must be common to all terms
    ts = {k: sp.Symbol('t_' + k) for k in BASIS}
    poly = to_poly(expr - sum(ts[k] * BASIS[k] for k in BASIS))
    eqs = poly.coeffs()
    sol = sp.solve(eqs, list(ts.values()), dict=True)
    if len(sol) != 1 or any(sol[0].get(t) is None for t in ts.values()):
        raise RuntimeError('decomposition not unique: %s' % sol)
    return {k: sp.factor(sp.simplify(sol[0][ts[k]])) for k in BASIS}


# local parts (145)-(147), (1/y)^(D+1) rule; polynomials in B = Box/H^2 (re-entered by hand)
LOC = {2: {0: 16 * (D - 2)},
       1: {1: 8 / (D - 2), 0: -8},
       0: {2: 4 / ((D - 2) * (D - 1) * D), 1: -4 / ((D - 1) * D)},
       -1: {3: 4 / ((D - 2) * (D - 1) * D) / (2 * D * (D + 2)),
            2: 8 / ((D - 2) * (D - 1) * D) / (2 * D * (D + 2)),
            1: -4 / (D - 1) / (2 * D * (D + 2))}}
RHO = 4 / (D - 2)**2
h = D / 2
OPS = {'alpha': ('Box2', [(1, h + 1, h + 1)]), 'beta1': ('H2Box', [(1, h + 1, h + 1)]),
       'beta2': ('H2Box', [(1, h + 2, h), (1, h, h + 2)]), 'gamma1': ('H4', [(1, h + 1, h + 1)]),
       'gamma2': ('H4', [(1, h + 2, h), (1, h, h + 2)]),
       'gamma3': ('H4', [(1, h + 2, h), (2, h + 1, h + 1), (1, h, h + 2)]),
       'delta': ('LapBox', [(1, h + 1, h - 1), (1, h - 1, h + 1)]), 'eps1': ('H2Lap', [(1, h, h)]),
       'eps2': ('H2Lap', [(1, h + 1, h - 1), (1, h - 1, h + 1)]),
       'eps3': ('H2Lap', [(1, h + 1, h - 1), (2, h, h), (1, h - 1, h + 1)]), 'zeta': ('Lap2', [(1, h - 1, h - 1)])}


def dop(name, e):
    return {'Box2': lambda x: boxn(x, 2), 'H2Box': lambda x: H**2 * box(x), 'H4': lambda x: H**4 * x,
            'LapBox': lambda x: lap(box(x)), 'H2Lap': lambda x: H**2 * lap(x), 'Lap2': lambda x: lap(lap(x))}[name](e)


def row_independent(X, coeffs):
    Pm = {}
    for kk, c in coeffs.items():
        if c == 0:
            continue
        for m, l in LOC[kk].items():
            Pm[m] = Pm.get(m, 0) + RHO * c * l
    Pm = {m: sp.factor(v) for m, v in Pm.items() if sp.simplify(v) != 0}
    if not Pm:
        return {k: 0 for k in BASIS}
    name, terms = OPS[X]
    out = {k: 0 for k in BASIS}
    for m, P in Pm.items():
        E = 0
        for c, p, r in terms:
            inner = boxn(a**(r - D) * G, m) / H**(2 * m)
            E += c * a**p * dop(name, inner)
        dec = decompose(sp.powsimp(sp.expand(E), force=True))
        for k in BASIS:
            out[k] += P * dec[k]
    return {k: sp.factor(sp.simplify(v)) for k, v in out.items()}


def main():
    t0 = time.time()
    print('basis check: each structure decomposes onto itself only')
    for k, v in BASIS.items():
        dec = decompose(v)
        bad = {kk: vv for kk, vv in dec.items() if sp.simplify(vv - (1 if kk == k else 0)) != 0}
        print('   %-3s %s' % (k, 'OK' if not bad else 'FAIL %s' % bad))
    sets = {'printed': {X: {1: PI.TOTALS[X][0], 2: PI.TOTALS[X][1]} for X in PI.TOTALS},
            'corrected (R2)': CI.totals('R2'), 'R3': CI.totals('R3')}
    names = {'printed': 'printed', 'corrected (R2)': 'corrected', 'R3': 'R3'}
    allok = True
    for label, tots in sets.items():
        res = DV.assemble(DV.variant_inputs(names[label]))
        print('=== %s' % label)
        for X in OPS:
            ind = row_independent(X, tots[X])
            diffs = {k: sp.simplify(ind[k] - res['rows'][X][k]) for k in BASIS}
            ok = all(v == 0 for v in diffs.values())
            allok &= ok
            nz = {k: v for k, v in ind.items() if v != 0}
            print('   %-7s %s  %s' % (X, 'agrees with derived.py' if ok else 'DIFFERS %s' % diffs,
                                     '(row: %d nonzero structures)' % len(nz)))
    print('ALL ROWS AGREE' if allok else 'SOME ROWS DIFFER')
    print('runtime %.0f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
