"""
check_01_laurent_inputs.py  --  T28 input diagnostics: Laurent expansions of every printed d_i

Purpose
    T28 builds Paper C's d1-d5 from the printed d_i of Paper A ((124)-(127)) and Paper B
    ((153)-(157) kinetic, (160)-(164) cross, (166)-(170) totals).  Each B coefficient is printed twice:
    a closed form (Gamma functions, exact in D) and an expansion "rational(D) + const + c gamma".
    This script checks whether the two printed forms agree, and whether B's totals equal kinetic + cross.

Equations checked
    A (126), (127); B (154)-(156), (160)-(164), (167)-(169); also C (35)-(39) (targets, expansion only).

Method
    (a) SymPy series in eps = D-4 (pole, finite rational part, gamma coefficient);
    (b) independent numerical check with mpmath (60 digits): for each closed form f,
        pole ~ h (f(4+h) - f(4-h))/2 and finite ~ (f(4+h) + f(4-h))/2 with h = 1e-15,
        compared with the SymPy values (finite = rational + gamma_coeff * EulerGamma).

Expected result
    A: both printed forms agree.  B cross d1, d2, d5: agree.  B cross d3, d4: the gamma coefficients of the
    expansions (-17/9, 55/108) differ from those of the closed forms (-17/36, 55/36).  B kinetic d2, d3, d4:
    finite parts and gamma coefficients differ (d3 also the pole: -248/3 printed vs -76/3; the sign change
    -1376 -> +1376 in the numerator of the expansion restores -76/3).  B totals: the expansions of d2, d3, d4
    differ from the closed forms (also in the poles).  mpmath agrees with SymPy to better than 1e-20.

Runtime  ~ 8 s.
"""
import sympy as sp
import mpmath as mp
import printed_inputs as P
from derived import laurent, D

mp.mp.dps = 60


def numeric_laurent(f):
    fl = sp.lambdify(D, f, modules='mpmath')
    h = mp.mpf('1e-15')
    fp, fm = fl(mp.mpf(4) + h), fl(mp.mpf(4) - h)
    return h * (fp - fm) / 2, (fp + fm) / 2


def show(name, tab, numeric=True):
    print('=== %s ===' % name)
    rows = {}
    for i, rec in tab.items():
        l1 = laurent(rec['first']) if rec['first'] is not None else None
        l2 = laurent(rec['second'])
        same = (l1 is not None) and all(sp.simplify(a - b) == 0 for a, b in zip(l1, l2))
        line = '  d%d  %-14s closed: %-38s expansion: %-38s %s' % (
            i, rec['src'], str(l1), str(l2), 'agree' if same else ('DIFFER' if l1 is not None else '(only expansion printed)'))
        print(line)
        if numeric and rec['first'] is not None and rec['first'] != 0:
            pn, fn = numeric_laurent(rec['first'])
            fs = l1[1] + l1[2] * sp.EulerGamma
            print('        mpmath: |pole - sympy| = %.2e, |finite - sympy| = %.2e' % (
                abs(pn - mp.mpf(sp.N(l1[0], 60))), abs(fn - mp.mpf(sp.N(fs, 60)))))
        rows[i] = (l1, l2)
    return rows


A = show('Paper A (124)-(127)', P.A_d)
K = show('Paper B kinetic (153)-(157)', P.B_K)
X = show('Paper B cross (160)-(164)', P.B_X)
T = show('Paper B totals (166)-(170)', P.B_T)

print('=== B totals versus kinetic + cross, form by form ===')
for i in range(1, 6):
    for k, form in enumerate(('closed', 'expansion')):
        kk = P.B_K[i]['first' if k == 0 else 'second']
        xx = P.B_X[i]['first' if k == 0 else 'second']
        tt = P.B_T[i]['first' if k == 0 else 'second']
        lt, ls = laurent(tt), laurent(kk + xx)
        ok = all(sp.simplify(a - b) == 0 for a, b in zip(lt, ls))
        print('  d%d %-9s  total %-36s  K+X %-36s %s' % (i, form, str(lt), str(ls), 'agree' if ok else 'DIFFER'))

print('=== B (155) expansion with -1376 -> +1376 ===')
K3p = (9*D**6 - 150*D**5 + 914*D**4 - 2774*D**3 + 4596*D**2 - 3960*D + 1376) / (2**4*(D-4)*(D-3)*(D-1)) - 9 + sp.Rational(98, 3)*sp.EulerGamma
print('  Laurent:', laurent(K3p), ' (closed form:', K[3][0], ')')

print('=== Paper C (35)-(39) (targets; expansion form only) ===')
for i in range(1, 6):
    print('  d%d' % i, laurent(P.TARGETS_C_d[i]))
