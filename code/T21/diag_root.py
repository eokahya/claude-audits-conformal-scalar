"""diag_root.py -- T21 (sequential pass): can a simple slip explain the printed (3A)/(4A) sets?

Purpose
    The printed row sets (3A) and (4A) fail the pointwise test (check_printed.py) even after the
    header/label typos are corrected.  Earlier tasks identified one recurring root in Paper B:
    derivatives of the conformal factor (aa')^(D/2-1) of i Delta_cf are dropped (T16-10..12,
    kinetic normal parts).  This script tests whether that root (or a variant of it) reproduces
    the printed (3A)/(4A) sets exactly.
Hypotheses (G = (aa')^m F, m = D/2 - 1, X = A):
    H0  exact                                  T = d0[ d0 G  W'] + d0'[ d0' G W ]
    H1  outer d0 does not act on (aa')^m       T = (aa')^m d0[ (d0 G/(aa')^m) W' ] + mirror
    H2  inner d0 does not act on (aa')^m       T = d0[ (aa')^m d0F W' ] + mirror
    H3  neither acts (flat computation x (aa')^m)
    with W' = Lap' X (label 3) or d0'^2 X (label 4).
Printed sets used: corrected headers (-C2 f_eps1(3A), +C4 f_eps3(4A)), I^3[FA^(3)] in f_zeta(4A).
Method
    Exact: F = y^p, X = y^q with p, q, D symbolic; structure functions (P, Q, R) via the AB engine.
    For each hypothesis the residual printed - H is reported by power offset.
Expected result (sequential pass): no hypothesis reproduces either printed set (see the notes).
Runtime: about 20 s.
"""
import sympy as sp
from t21lib import D, AB, PS, gen_FX, struct_sum, evaluate
import printed_targets as PT

p, q = sp.symbols('p q')
F, X = gen_FX(p, q)
m = D / 2 - 1


def d0_frozen(o):
    """d0 acting on an AB object as if its conformal exponent e were absent (factor frozen)."""
    return AB(o.e, AB(0, o.t).d0().t)


def d0p_frozen(o):
    return AB(o.e, AB(0, o.t).d0p().t)


def build(label, outer_full, inner_full):
    Gf = AB(m, {(0, 0): F})
    Xa = AB(0, {(0, 0): X})
    if label == '3':
        Wp, W = Xa.lap(D), Xa.lap(D)
    else:
        Wp, W = Xa.d0p().d0p(), Xa.d0().d0()
    gi = (Gf.d0(), Gf.d0p()) if inner_full else (d0_frozen(Gf), d0p_frozen(Gf))
    t1, t2 = gi[0] * Wp, gi[1] * W
    if outer_full:
        T = t1.d0() + t2.d0p()
    else:
        T = d0_frozen(t1) + d0p_frozen(t2)
    return T.structure()


def printed_struct(label):
    if label == '3':
        sig = {t: 1 for t in PT.ROWS_A if '3A' in PT.ROWS_A[t]}
        rows = {t: PT.ROWS_A[t]['3A'] for t in sig}
    else:
        sig = {t: 1 for t in PT.ROWS_A if '4A' in PT.ROWS_A[t]}
        rows = {t: PT.ROWS_A[t]['4A'] for t in sig}
        rows['zeta'] = PT.VARIANTS[('zeta', '4A', 'I3[FA(3)]')]
    ev = {t: evaluate(rows[t], F, X, D) for t in rows}
    return struct_sum(ev, sig, D)


HYP = {'H0 exact': (True, True), 'H1 outer frozen': (False, True),
       'H2 inner frozen': (True, False), 'H3 both frozen': (False, False)}

for label in ('3', '4'):
    print('=== label %s%s (printed set, typo-corrected headers) ===' % (label, 'A'))
    Pp = printed_struct(label)
    for name, (of, inf) in HYP.items():
        Hs = build(label, of, inf)
        res = [(Pp[i] - Hs[i]).simplify() for i in range(3)]
        offs = sorted({sp.nsimplify(k - p - q) for r in res for k in r.t}, key=float)
        print('  %-18s residual %s   offsets %s' % (name, 'ZERO' if not offs else 'nonzero', offs))
    # does the frozen-factor difference (H0 - H3) have the same offset pattern as the residual?
    H0 = build(label, True, True)
    H3 = build(label, False, False)
    dif = [(H0[i] - H3[i]).simplify() for i in range(3)]
    print('  (H0 - H3) offsets:', sorted({sp.nsimplify(k - p - q) for r in dif for k in r.t}, key=float))
