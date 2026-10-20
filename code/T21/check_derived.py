"""check_derived.py -- T21: our derived rows reproduce the 3rd-6th terms of (B 104) exactly.

Purpose / equations checked
  T34[X] = d0[d0 G Lap' X] + d0'[d0' G Lap X]  and  T56[X] = d0[d0 G d0'^2 X] + d0'[d0' G d0^2 X]
  (G = (aa')^(D/2-1) F) against Sum_op op[f_op] with f_op from derived.rows_T34 / rows_T56.
Method
  1. EXACT: generic powers F = y^p, X = y^q with p, q, D all symbolic.  Both sides are reduced to
     the three structure functions (P, Q, R) of t21lib (brute side by the AB engine, table side by
     struct()), and compared coefficient by coefficient (rational functions of D, p, q).
  2. NUMERIC (independent representation): sympy derivatives of the coordinate-free (a, a', y)
     form at D = 4 and 5, p = 1 - D/2 (the physical F) and generic q, 30 digits, 3 points.
  1b. The simplified closed forms written in the notes (derived.rows_closed) equal the rows above.
  3. assemble(): derived header coefficients for every table.
Expected result: all True / OK.   Runtime: about 10 s.
"""
import sympy as sp
from t21lib import a, b, y, D, d0, d0p, lap, OPS, PS, brute_T34_T56, struct_sum, gen_FX, OPNAMES
import derived as DV

p, q = sp.symbols('p q')
F, X = gen_FX(p, q)
b34, b56 = brute_T34_T56(F, X, D)
d34 = struct_sum(DV.rows_T34(F, X, D), None, D)
d56 = struct_sum(DV.rows_T56(F, X, D), None, D)
ok_exact = all((b34[i] - d34[i]).is_zero() and (b56[i] - d56[i]).is_zero() for i in range(3))
print('1. exact (symbolic D, p, q) structure-function identity T34 and T56 :', ok_exact)

c34, c56 = DV.rows_closed(F, X, D)
r34, r56 = DV.rows_T34(F, X, D), DV.rows_T56(F, X, D)
ok_closed = all((c34[k] - r34[k]).is_zero() and (c56[k] - r56[k]).is_zero() for k in OPNAMES)
print('1b. closed forms of the notes (rows_closed) = rows_T34 / rows_T56 identically :', ok_closed)

ok_num = True
R = sp.Rational
pts = [{a: R(3, 2), b: R(5, 7), y: R(13, 10)}, {a: R(2, 3), b: R(11, 5), y: R(7, 3)},
       {a: R(1, 3), b: R(1, 2), y: R(1, 5)}]
for DD in (sp.Integer(4), sp.Integer(5)):
    p0, q0 = 1 - DD / 2, R(3, 7)
    Fp, Xp = gen_FX(p0, q0)
    m = DD / 2 - 1
    G = (a * b)**m * Fp.expr()
    Xe = Xp.expr()
    T34 = d0(d0(G) * lap(Xe, DD)) + d0p(d0p(G) * lap(Xe, DD))
    T56 = d0(d0(G) * d0p(d0p(Xe))) + d0p(d0p(G) * d0(d0(Xe)))
    O = OPS(DD)
    S34 = sum(O[k](v.expr()) for k, v in DV.rows_T34(Fp, Xp, DD).items())
    S56 = sum(O[k](v.expr()) for k, v in DV.rows_T56(Fp, Xp, DD).items())
    for pt in pts:
        for T, S, nm in ((T34, S34, 'T34'), (T56, S56, 'T56')):
            v1, v2 = sp.N(T.subs(pt), 30), sp.N(S.subs(pt), 30)
            good = abs(v1 - v2) < 1e-25 * (1 + abs(v1))
            ok_num &= good
            print('2. D=%s p=1-D/2 q=3/7 %s  brute %s  derived rows %s  %s' % (DD, nm, v1, v2, 'OK' if good else 'FAIL'))
print('2. numeric check:', ok_num)

out = DV.assemble()
print('3. derived header coefficients (convention -iM^2 = +kappa~^2 Sum op f):')
for op in OPNAMES:
    print('   %-7s %s' % (op, out['headers'][op]))
print('\nALL OK' if (ok_exact and ok_closed and ok_num) else '\nFAILED')
