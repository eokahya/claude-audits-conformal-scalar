"""check_G09_tables.py -- G09 (b): pointwise check of the tables used by G09 (transcription and nullness).

Purpose
    G09 uses the corrected tables of the ledger (T12, T24, T26) and the printed tables (A Table IV, B Tables VI, X)
    as data (g09_tables.py).  Away from coincidence every table equals its pointwise kernel.  This script
    evaluates each table pointwise with the G09 engine (g09lib.pointwise, Lap/Box acting on x^-nu, then nu -> 1, 0)
    and compares with the closed forms of the ledger:
      A Table IV corrected, bookings V5 and V5b (T12 (4)):  0                          (null tables)
      B Table VI corrected, rep. R and canonical (T24 (1)): -H^4 [384 (aa')^3/y^3 + 1920 (aa')^2 (a-a')^2/y^4]
      B Table X corrected, canonical, R3, R2 (T26 (1)):     -1536 H^4 (aa')^3 (y+4)/y^4
    (units: the table units, i.e. the factor W H^4/(4pi)^4 of each table is left out; y = 4x).
    The printed tables are evaluated as well; they are not null and differ from the closed forms (T12, T24, T26),
    so their contact content is not canonical (see check_G09_rows.py).
Method: exact sympy; results as monomials a^alpha a'^beta x^-s (ln x)^l.
Expected: residual 0 for every corrected table; nonzero for the printed ones.  Runtime: about 5 s.
Run: cd code/G09 && python3 check_G09_tables.py
"""
import sympy as sp

from g09lib import a, ap, H, pointwise_sum
import g09_tables as T

ALL = True


def expand_closed(expr_x):
    """closed form in x -> {(alpha, beta, s, 0): coefficient} (no logs)."""
    x = sp.Symbol('x', positive=True)
    e = sp.expand(expr_x(x))
    out = {}
    for term in sp.Add.make_args(e):
        c, rest = term.as_independent(a, ap, x)
        pa = sp.degree(rest, a) if rest.has(a) else 0
        pb = sp.degree(rest, ap) if rest.has(ap) else 0
        px = -sp.Poly(rest.subs({a: 1, ap: 1})*x**10, x).degree() + 10
        key = (pa, pb, px, 0)
        out[key] = out.get(key, 0) + c*H**4
    return out


def compare(name, rows, closed):
    global ALL
    pw = pointwise_sum(rows)
    keys = set(pw) | set(closed)
    diff = {k: sp.simplify(pw.get(k, 0) - closed.get(k, 0)) for k in keys}
    diff = {k: v for k, v in diff.items() if v != 0}
    ok = diff == {}
    ALL &= ok
    print('   %-34s residual terms: %3d   %s' % (name, len(diff), 'OK' if ok else 'FAIL'))
    return diff


print('Corrected tables (ledger baseline):')
compare('A Table IV, V5 (null)', T.A_IV_V5, {})
compare('A Table IV, V5b (null)', T.A_IV_V5B, {})
kin = expand_closed(lambda x: -(6*(a*ap)**3/x**3 + sp.Rational(15, 2)*(a*ap)**2*(a - ap)**2/x**4))
compare('B Table VI, representation R', T.B_VI_R, kin)
compare('B Table VI, canonical', T.B_VI_CAN, kin)
crs = expand_closed(lambda x: -24*(a*ap)**3*(1/x**3 + 1/x**4))
compare('B Table X, canonical', T.B_X_CAN, crs)
compare('B Table X, R3', T.B_X_R3, crs)
compare('B Table X, R2', T.B_X_R2, crs)
print('Printed tables (expected to fail):')
for name, rows, ref in (('A Table IV printed vs 0', T.A_IV_PRINTED, {}),
                        ('B Table VI printed (no ln(aa\')) vs kin', T.B_VI_PRINTED, kin),
                        ('B Table X printed vs cross', T.B_X_PRINTED, crs)):
    pw = pointwise_sum(rows)
    keys = set(pw) | set(ref)
    d = {k: sp.simplify(pw.get(k, 0) - ref.get(k, 0)) for k in keys}
    d = {k: v for k, v in d.items() if v != 0}
    print('   %-38s residual terms: %3d   (nonzero, as expected: %s)' % (name, len(d), len(d) > 0))
    ALL &= len(d) > 0
print('\nALL TABLE CHECKS AS EXPECTED:', ALL)
