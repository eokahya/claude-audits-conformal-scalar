"""check_printed_polynomial.py -- T33 sequential pass: why the printed tables give k-dependent growth beyond (54).

Purpose
    The structural fact behind the sequential-pass result is that the corrected nonlocal kernel is, in conformal
    coordinates, a polynomial in (eta, eta') times flat functions of Dx^2.  In canonical form
        -iM~^2 = (coupling) H^8/(4pi)^4 [ p^3 Phi_pp + p^2 s Phi_ps + p s^2 Phi_ss ],   p = aa', s = a^2 + a'^2,
    this holds iff Phi_pp, Phi_ps, Phi_ss contain only y^-n with n >= 3, 4, 5 respectively, and no ln y, ln p
    (check_corrected_inputs.py (C)).  Here the canonical forms of the PRINTED Tables I-III of Paper C (v3, all rows,
    incl. the explicit ln(aa') pieces of Table II) are computed and tested against this criterion.  Every violating
    term is an inherited input error (owners T12, T24, T26, T28 (8)); the a ln a, a growth of the first draft and its
    O(k/H) dependence come from such terms (the ln y/y and 1/y tails of the (aa')^2 s part, cf. T31 (1)).

Method
    As check_corrected_inputs.py (Box and Lap formulas verified there); ln(aa') = ln p stands to the left.

Expected result
    printed Tables I, II, III and their weighted sum violate the criterion (terms y^-1, y^-2, ln y/y, ln p ...);
    the corrected tables satisfy it (check_corrected_inputs.py).
Runtime: < 5 s.
"""
import sympy as sp
import printed_inputs as PI
from check_corrected_inputs import canon_row, phis, y, p, s

MONO2STRUCT = {((3, 3),): '33', ((4, 2), (2, 4)): '22', ((2, 2),): '2', ((3, 1), (1, 3)): '1s', ((1, 1),): '1'}
FK = {'lnx/x': 'L', '1/x': 'W', 'lnx': 'l'}


def canon_printed(row):
    lab, mono, nb, nl, cf, cl = row
    st = MONO2STRUCT[tuple(mono)]
    out = canon_row((lab, st, nb, nl, {FK[f]: c for f, c in cf.items()}))
    if cl:
        out += sp.log(p)*canon_row((lab, st, nb, nl, {FK[f]: c for f, c in cl.items()}))
    return sp.expand(out)


def violations(ph):
    bad = []
    nmin = {'pp': 3, 'ps': 4, 'ss': 5}
    for key, e in ph.items():
        e = sp.expand(e)
        for t in sp.Add.make_args(e):
            if t == 0:
                continue
            if t.has(sp.log):
                bad.append((key, t))
                continue
            ey = sp.Poly(t*y**12, y).degree() - 12 if t.has(y) else 0
            if -ey < nmin[key]:
                bad.append((key, t))
    return bad


def phis_log(expr):
    """phis() allowing ln p and ln y in the coefficients"""
    e = sp.expand(expr)
    out = {'pp': 0, 'ps': 0, 'ss': 0}
    for t in sp.Add.make_args(e):
        c, mono = t.as_independent(p, s)
        # strip log(p) from the monomial part
        mono_nolog = mono.subs(sp.log(p), 1)
        logpart = sp.simplify(mono/mono_nolog)
        dp = sp.degree(mono_nolog, p)
        ds = sp.degree(mono_nolog, s)
        key = {(3, 0): 'pp', (2, 1): 'ps', (1, 2): 'ss'}[(dp, ds)]
        out[key] += c*logpart
    return {kk: sp.expand(v) for kk, v in out.items()}


if __name__ == '__main__':
    tot = 0
    for T, rows in PI.TABLES.items():
        wT = sp.simplify(PI.WEIGHTS[T].subs(PI.D, 4)) if hasattr(PI.WEIGHTS[T], 'subs') else PI.WEIGHTS[T]
        e = sum(canon_printed(r) for r in rows)
        tot += wT*e
        ph = phis_log(e)
        bad = violations(ph)
        print(f"printed Table {T}: Phi_pp = {sp.collect(ph['pp'], [sp.log(p), sp.log(y)])}")
        print(f"                  Phi_ps = {sp.collect(ph['ps'], [sp.log(p), sp.log(y)])}")
        print(f"                  Phi_ss = {sp.collect(ph['ss'], [sp.log(p), sp.log(y)])}")
        print(f"   terms violating the polynomial criterion: {len(bad)}, e.g. {bad[:4]}")
    ph = phis_log(tot)
    bad = violations(ph)
    print(f"printed weighted sum (1/144, 1, 1/12): {len(bad)} violating terms, e.g. {bad[:6]}")
