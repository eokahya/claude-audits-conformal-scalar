"""correction.py -- T21 (sequential pass): a localizable completion of the PRINTED (3A)/(4A) rows.

Purpose
    The printed (3A) and (4A) row sets fail (check_printed.py), also after the header/label typos
    are corrected.  Our derived rows (derived.py) are exact but put (1/y)^(D+1) pieces into
    f_gamma1, f_gamma2 at the physical powers, beyond the localization formulas (B 145)-(B 147).
    This script gives an exact completion that keeps the printed decomposition and stays within
    (1/y)^D for the multiplicative operators:
        f_eps2(L)   += g      with 4 g'' = -Delta_R          (removes the R residual)
        f_gamma2(L) += -(Delta_Q + Q_eps2[g])
        f_gamma1(L) += -Delta_P
    where (Delta_P, Delta_Q, Delta_R) = printed (typo-corrected) - exact, in the structure
    functions of t21lib, for F = y^p, X = y^q.  The corrections are given power by power as
    rational functions of (p, q, D): coefficient of y^(p+q+k).  For a power-sum A (or C) they
    are applied term by term (the identity is linear in X); C rows: the same with A -> C.
Typo corrections included in "printed": headers -C2 f_eps1(3A) (XXVIII), +C4 f_eps3(4A) (XXX);
    I^3[FA^(3)] in f_zeta(4A) (XXXI); A'' -> C'' in f_eps1(4C) (XXVIII).
Method
    Exact symbolic (p, q, D symbolic), then re-verification: printed + completion = exact (P, Q, R)
    identically.  Physical values at p = 1 - D/2 for q = 1 - D/2 (leading power of A, C),
    q = 2 - D/2 and q = 1 (the linear analytic term), with their D = 4 limits.
Expected result: completion verified exactly; tables printed.
Runtime: about 30 s.
"""
import sympy as sp
from t21lib import D, PS, gen_FX, struct_sum, struct, brute_T34_T56, evaluate
import printed_targets as PT

p, q = sp.symbols('p q')
F, A = gen_FX(p, q)
b34, b56 = brute_T34_T56(F, A, D)


def printed_rows(key):
    rows = {}
    for op in PT.ROWS_A:
        s = PT.ROWS_A[op].get(key)
        if s is None:
            continue
        if op == 'zeta' and key == '4A':
            s = PT.VARIANTS[('zeta', '4A', 'I3[FA(3)]')]
        rows[op] = evaluate(s, F, A, D)
    return rows


def completion(key):
    brute = b34 if key == '3A' else b56
    pr = printed_rows(key)
    S = struct_sum(pr, {op: 1 for op in pr}, D)
    dP, dQ, dR = [(S[i] - brute[i]).simplify() for i in range(3)]
    g = (dR * sp.Rational(-1, 4)).I(2).simplify() if not dR.is_zero() else PS()
    _, qE, rE = struct('eps2', g, D)
    corr = {'eps2': g, 'gamma2': ((dQ + qE) * (-1)).simplify(), 'gamma1': (dP * (-1)).simplify()}
    tot = dict(pr)
    for op, c in corr.items():
        tot[op] = tot.get(op, PS()) + c
    S2 = struct_sum(tot, {op: 1 for op in tot}, D)
    ok = all((S2[i] - brute[i]).is_zero() for i in range(3))
    return corr, ok


def table(ps):
    return {sp.simplify(k - p - q): sp.factor(c) for k, c in ps.t.items()}


OUT = {}
for key in ('3A', '4A'):
    corr, ok = completion(key)
    OUT[key] = corr
    print('=== completion of the printed (%s) rows (C rows: A -> C) ===' % key)
    for op, c in corr.items():
        tb = table(c)
        print('  d f_%s(%s): coefficient of y^(p+q+k):' % (op, key))
        if not tb:
            print('      0')
        for k in sorted(tb, key=float):
            print('      k = %3s : %s' % (k, tb[k]))
    print('  exact re-verification printed + completion = exact (generic p, q, D):', ok)
    for qv, lbl in ((1 - D / 2, 'q = 1-D/2'), (2 - D / 2, 'q = 2-D/2'), (sp.Integer(1), 'q = 1')):
        print('  physical p = 1-D/2, %s : powers y^(2-D+j) or y^(p+q+k)' % lbl)
        for op, c in corr.items():
            cc = c.subs({p: 1 - D / 2, q: qv}).simplify()
            items = []
            for kk, v in sorted(cc.t.items(), key=lambda t: str(t[0])):
                v4 = sp.nsimplify(sp.limit(v, D, 4))
                items.append('y^(%s): %s [D=4: %s]' % (sp.simplify(kk), sp.factor(v), v4))
            print('      %-7s %s' % (op, '; '.join(items) if items else '0'))
