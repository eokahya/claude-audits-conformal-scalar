"""check_particular_symbolic.py -- symbolic substitution check of the late-time particular solutions,
Paper C (28)-(33), for the derived operator d_t^2 + H d_t (+k^2/a^2) and for the printed operator
d_t^2 + 3H d_t (+k^2/a^2) of C (27).

Method
  Independent of derived.particular(): every candidate u~1(a) (printed and derived) is substituted into
      O_c u = H^2 [a^2 u'' + (1 + c) a u']        (a = e^{Ht}: d_t = H a d/da, d_t^2 = H^2 (a^2 d^2/da^2 + a d/da))
  and the residual O_c u - source is printed.  A candidate is a particular solution (modulo homogeneous
  pieces, which O_c annihilates) iff the residual vanishes.  The k^2/a^2 term is then added and its residual
  shown to fall relative to the source.

Expected result
  printed (28),(29),(30),(32),(33) solve the PRINTED operator exactly; printed (31) leaves the residual H^2 a/4
  (so its subleading term must be -5a/(16H^2), not -a/(4H^2)).  With the DERIVED operator (c = 1) none of the
  printed forms is a solution; the derived forms are listed and pass.   Runtime: ~3 s.
"""
import sympy as sp

H, k = sp.symbols('H k', positive=True)
a = sp.Symbol('a', positive=True)
lna = sp.log(a)


def O(c, u, with_k=False):
    """physical-time operator d_t^2 + c H d_t (+ k^2/a^2) written with d/da."""
    res = H**2*(a**2*sp.diff(u, a, 2) + (1 + c)*a*sp.diff(u, a))
    if with_k:
        res += k**2/a**2*u
    return sp.simplify(res)


SOURCES = [('(28)', a), ('(29)', sp.Integer(1)), ('(30)', 1/a), ('(31)', a*lna), ('(32)', lna), ('(33)', lna/a)]

PRINTED = {   # C (28)-(33), "u~1 -> Constant + ..."
    '(28)': a/(4*H**2),
    '(29)': lna/(3*H**2),
    '(30)': -1/(2*H**2*a),
    '(31)': a*lna/(4*H**2) - a/(4*H**2),
    '(32)': lna**2/(6*H**2) - lna/(9*H**2),
    '(33)': -lna/(2*H**2*a) - 1/(4*H**2*a),
}

DERIVED_C1 = {   # hand derivation for d_t^2 + H d_t (theta^2 + theta, homogeneous solutions 1 and 1/a)
    '(28)': a/(2*H**2),
    '(29)': lna/H**2,
    '(30)': -lna/(H**2*a),
    '(31)': a*lna/(2*H**2) - 3*a/(4*H**2),
    '(32)': lna**2/(2*H**2) - lna/H**2,
    '(33)': -lna**2/(2*H**2*a) - lna/(H**2*a),
}

DERIVED_C3 = {   # hand derivation for d_t^2 + 3H d_t (theta^2 + 3 theta, homogeneous solutions 1 and a^-3)
    '(28)': a/(4*H**2),
    '(29)': lna/(3*H**2),
    '(30)': -1/(2*H**2*a),
    '(31)': a*lna/(4*H**2) - 5*a/(16*H**2),
    '(32)': lna**2/(6*H**2) - lna/(9*H**2),
    '(33)': -lna/(2*H**2*a) - 1/(4*H**2*a),
}


def table(c, cands, label):
    print('operator d_t^2 + %d H d_t, candidates: %s' % (c, label))
    allok = True
    for eq, src in SOURCES:
        res = sp.simplify(sp.expand(O(c, cands[eq]) - src))
        allok &= (res == 0)
        print('   %s  source %-10s  u~1 = %-36s residual = %s' % (eq, str(src), str(cands[eq]), res))
    return allok


if __name__ == '__main__':
    import time
    t0 = time.time()
    r1 = table(3, PRINTED, 'PRINTED (28)-(33)')
    r2 = table(1, PRINTED, 'PRINTED (28)-(33)')
    r3 = table(1, DERIVED_C1, 'derived, c = 1')
    r4 = table(3, DERIVED_C3, 'derived, c = 3')
    print('printed solve printed operator:', r1, '(expected False: only (31) fails)')
    print('printed solve derived operator:', r2, '(expected False)')
    print('derived c=1 pass:', r3, '; derived c=3 pass:', r4)
    # the k^2/a^2 term: residual relative to the source falls
    print('k^2/a^2 term (derived operator, derived solutions): residual / source at large a')
    for eq, src in SOURCES:
        res = sp.simplify(O(1, DERIVED_C1[eq], with_k=True) - src)
        print('   %s  residual = %-36s  residual/source -> %s' % (eq, str(res), sp.limit(res/src, a, sp.oo)))
    print('runtime %.1f s' % (time.time() - t0))
