"""inputs_variants.py -- T32 helper: candidate values of the Totals of Tables VIII-X.

Purpose
    Provide three variants of the input Totals (coefficients of a ln a and a, units u~(0,k) H^4/(4pi)^2):
      'P'  the printed Totals (the allowed input of T32);
      'R'  the sums of the printed rows 5-8 (rows 1-4 are printed as 0);
      'D'  rows 5-8 recomputed here from the printed f(x) (column 1 of Tables VIII-X = rows 5-8 of
           Tables I-III), the printed Table V and VII entries and the rule (55)/(E2):
               entry = c_w [ a^2 D^N S_2[f] + D^N S_4[f] ],   D = Box/H^2 = -(a^2 d_a^2 + 4 a d_a),
           keeping the a ln a and a terms; c_w = 1/144 for Table VIII (the printed entries contain it,
           see check_totals_inputs.py) and 1 for Tables IX, X.
    Variant D is NOT authoritative: Tables VIII-X are owned by T31 and Tables V, VII by T30.
    It only illustrates how assemble() propagates a corrected input.

Expected result
    P: VIII (-1/40, 9/80), IX (-2/3, 51/2), X (-352, 1834)
    R: VIII (-56/15, 9/80), IX (-2/3, 27/2), X (-480, 1834)
    D: VIII (-1/40, 9/80), IX (0, 11/2), X (0, 192)
    Runtime < 1 s (imported by other scripts; `python3 inputs_variants.py` prints the variants).
"""
import sympy as sp
from printed_inputs import INPUTS, CONSISTENCY_DATA, a

R = sp.Rational
L = sp.log(a)
TABLES = ('VIII', 'IX', 'X')


def Dop(f):
    """Box/H^2 at k = 0 acting on a function of a (C (47))."""
    return sp.expand(-(a**2*sp.diff(f, a, 2) + 4*a*sp.diff(f, a)))


def lead(expr):
    """Coefficients (of a ln a, of a) of an expression; lower terms are discarded."""
    e = sp.expand(expr)
    c_alna = sp.limit(e/(a*L), a, sp.oo)
    rest = sp.expand(e - c_alna*a*L)
    c_a = sp.limit(rest/a, a, sp.oo)
    return sp.sympify(c_alna), sp.sympify(c_a)


def totals_printed():
    return {T: tuple(INPUTS['Totals'][T]) for T in TABLES}


def totals_rowsum():
    out = {}
    for T in TABLES:
        rows = CONSISTENCY_DATA['rows'][T]
        out[T] = (sum(r[2][0] for r in rows), sum(r[2][1] for r in rows))
    return out


def rows_recomputed():
    S2 = CONSISTENCY_DATA['TableV']['S2']
    S4 = CONSISTENCY_DATA['TableVII']['S4']
    S2 = {kk: v.subs(sp.Symbol('L_a', positive=True), L) for kk, v in S2.items()}
    cw = {'VIII': R(1, 144), 'IX': 1, 'X': 1}
    out = {}
    for T in TABLES:
        lst = []
        for (N, (c1, c0), printed) in CONSISTENCY_DATA['rows'][T]:
            f2 = c1*S2['ln x/x'] + c0*S2['1/x']
            f4 = c1*S4['ln x/x'] + c0*S4['1/x']
            g2, g4 = f2, sp.sympify(f4)
            for _ in range(N):
                g2, g4 = Dop(g2), Dop(g4)
            entry = cw[T]*(a**2*g2 + g4)
            lst.append((N, lead(entry), printed))
        out[T] = lst
    return out


def totals_recomputed():
    rr = rows_recomputed()
    return {T: (sum(r[1][0] for r in rr[T]), sum(r[1][1] for r in rr[T])) for T in TABLES}


_CACHE = {}


def _cached(name, fn):
    def g():
        if name not in _CACHE:
            _CACHE[name] = fn()
        return dict(_CACHE[name])
    return g


VARIANTS = {'P': _cached('P', totals_printed), 'R': _cached('R', totals_rowsum),
            'D': _cached('D', totals_recomputed)}

if __name__ == '__main__':
    for kk, fn in VARIANTS.items():
        print(kk, fn())
