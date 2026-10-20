"""
check_symbolic.py -- exact symbolic test of Tables VII and VIII of Paper A
(arXiv:1409.7753v2), printed and derived.

Equations checked
    Table VII :  F nabla^2 (d0^2 + d0'^2) A  = sum_X X[f_X]
    Table VIII:  F nabla^2 d0 d0' B          = sum_X X[f_X]
    with X in {gamma1, gamma2, delta, eps1, eps2, eps3, zeta} of (A.83)-(A.90).
Method
    Generic powers F = y^p, A = y^q (p, q symbols, D symbol): every I^n is a pure
    power and the integration-by-parts relations hold exactly.  The left-hand side
    is computed by brute force in the (a, a', y) calculus of common.py (chain rule,
    from (A.33), (A.62), (A.76)); it does NOT use (A.74) or (A.79).  The external
    operators are applied in the same calculus.  The difference LHS - RHS is written
    as y^{p+q} sum_k c_k(a, a', p, q, D) y^k and every c_k is simplified to zero.
    This is an exact identity test in all variables (a, a', y, p, q, D).
    Also: row-by-row comparison printed vs derived; minimal-change diagnosis.
Expected result
    derived VII: residual 0;  derived VIII: residual 0;  printed VIII: residual 0;
    printed VII: residual != 0, equal to eps1[ 8(D-1) I^2[K2] ], K2 = I[F'A''] + I^2[F'A'''];
    printed VII with the eps1 term +4(D-1)(I^3[F'A''] + I^4[F'A''']) -> -4(D-1)(...): residual 0.
    Row comparison: all rows equal except VII eps1 (difference 8(D-1) I^2[K2]).
Runtime
    about 5 s.
"""
import sympy as sp
from common import a, b, y, D, p, q, I, d, Ctx, d0, d0p, lap, op_apply, is_zero_generic, GP
from printed_inputs import PRINTED_INPUTS, PRINTED_TABLES
from derived import assemble, OPS

F, A = GP.power(p), GP.power(q)      # y^p, y^q in the fast generic-power representation
S = p + q
ctx = Ctx(F, A)

lhs = {
    'VII': F*lap(d0(d0(A)) + d0p(d0p(A))),
    'VIII': F*lap(d0(d0p(A))),
}


def rhs(rows):
    return sum(op_apply(op, rows[op](ctx)) for op in rows)


def report(label, expr):
    ok, c = is_zero_generic(expr, S)
    print('%-58s %s' % (label, 'ZERO' if ok else 'NONZERO'))
    return ok, c


der = assemble(PRINTED_INPUTS)
print('Exact test with F = y^p, A = y^q (p, q, D symbolic).')
for tab in ['VII', 'VIII']:
    report('derived Table %s : LHS - sum_X X[f_X]' % tab, lhs[tab] - rhs(der[tab]))
    ok, c = report('printed Table %s : LHS - sum_X X[f_X]' % tab, lhs[tab] - rhs(PRINTED_TABLES[tab]))
    if not ok:
        print('     nonzero coefficients of y^(p+q+k):')
        for k, v in sorted(c.items()):
            print('       k=%d: %s' % (k, v))

# minimal-change diagnosis for Table VII
K2 = I(d(F)*d(A, 2)) + I(d(F)*d(A, 3), 2)
resid = rhs(PRINTED_TABLES['VII']) - lhs['VII']
report('printed VII residual - eps1[8(D-1) I^2[K2]]', resid - op_apply('eps1', 8*(D-1)*I(K2, 2)))
fixed = dict(PRINTED_TABLES['VII'])
fixed['eps1'] = lambda c: PRINTED_TABLES['VII']['eps1'](c) - 8*(D-1)*I(K2, 2)
report('printed VII with eps1: +4(D-1)I^2[K2] -> -4(D-1)I^2[K2]', lhs['VII'] - rhs(fixed))

print('\nRow-by-row comparison (printed - derived), exact:')
for tab in ['VII', 'VIII']:
    for op in OPS:
        diff = PRINTED_TABLES[tab][op](ctx) - der[tab][op](ctx)
        ok, c = is_zero_generic(diff, S)
        if ok:
            print('  %-5s %-7s equal' % (tab, op))
        else:
            ok2, _ = is_zero_generic(diff - 8*(D-1)*I(K2, 2), S)
            print('  %-5s %-7s DIFFERENT%s' % (tab, op, '  (printed - derived = 8(D-1) I^2[K2] exactly)' if ok2 else ''))

# The decomposition is not unique: show that the 'keep' convention does not change the sum
for rule in ['none', 'all']:
    inp = dict(PRINTED_INPUTS)
    inp['keep'] = {'VII': rule, 'VIII': rule}
    alt = assemble(inp)
    for tab in ['VII', 'VIII']:
        report('derived %s with keep=%s : LHS - sum' % (tab, rule), lhs[tab] - rhs(alt[tab]))
