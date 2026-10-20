"""compare_rows.py -- T21: row-by-row comparison of our derived rows with the printed rows.

Purpose
  For every table XXI-XXXI and label 3A, 4A (the C rows are the same functionals with A -> C):
  is the printed row identical, as a function of y, to our derived row (generic powers
  F = y^p, A = y^q, symbolic D)?  Because the eleven operators are not independent on functions
  of y (e.g. alpha f = beta1[Box f], gamma3 = 2 gamma1 + gamma2, and the Laplacians act on
  functions of y through only three structures), different correct reductions give different
  rows; a row-by-row difference is therefore NOT by itself an error.  The decisive test is the
  per-label sum in check_printed.py.  This script records where the two decompositions coincide.
Method: exact power-sum arithmetic (t21lib.PS), symbolic D, p, q.
Expected result: identical for beta2(3A), delta(3A); different elsewhere (see notes).
Runtime: a few seconds.
"""
import sympy as sp
from t21lib import D, gen_FX, evaluate, OPNAMES
import printed_targets as PT
import derived as DV

p, q = sp.symbols('p q')
F, A = gen_FX(p, q)
der = {'3A': DV.rows_T34(F, A, D), '4A': DV.rows_T56(F, A, D)}
print('%-8s %-6s %-12s %s' % ('table', 'label', 'derived=0?', 'printed vs derived'))
for op in OPNAMES:
    for lab in ('3A', '4A'):
        d = der[lab][op].simplify()
        if lab in PT.ROWS_A[op]:
            pr = evaluate(PT.ROWS_A[op][lab], F, A, D).simplify()
            same = (pr - d).is_zero()
            opp = (pr + d).is_zero() and not d.is_zero()
            status = 'IDENTICAL' if same else ('OPPOSITE SIGN' if opp else 'different')
        else:
            status = 'no printed row' + ('' if d.is_zero() else ' (derived row nonzero)')
        print('%-8s %-6s %-12s %s' % (PT.TABLE_OF[op], lab, d.is_zero(), status))

# show the simplest derived rows in closed form (zero-constant convention)
print('\nderived f_alpha(4A) =', der['4A']['alpha'].expr())
