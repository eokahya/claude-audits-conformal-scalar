"""check_02_family_identity.py -- T26 exact pointwise test of Table X at x != x', family by family.

Planned check of T26: at D = 4 and x != x' the localization is pointwise exact, so
      cN * sum_X X[f_X(D=4)] + Table II  =  sum_rows (operator of the row)[coefficient function of the row].
The left side is built DIRECTLY from the printed Totals at D = 4 (powers 1/y^3, 1/y^2, 1/y), with no localization
formula; the right side uses the rows being tested.  Both sides are grouped into families (a-structure, power of
Lap): within a family the Lap^m and the a-dependent prefactor are common, Lap commutes with Box, so the family
identity follows from a one-variable identity in y, with Box/H^2 = Bx, Bx f = (4y - y^2) f'' + 4(2 - y) f' (the
y-form of (55) at D = 4, verified in check_01 (A)).  Residuals in the kernel of Lap^m acting on functions of y
(constants for m = 1; c0 + c1 y for m = 2) are allowed.

Rows tested: the derived Table X (V0 of derived.py), the printed Table X of Paper B, C's Table III, and two
variants (V1: cN = -1; V7: delta and zeta Totals with cN = -1).
Inputs: printed_inputs (Totals, operators (90)-(100) split by (95), (99), Table II).
Method: exact sympy.  Expected: derived V0 (and V1, V7 with their own cN) pass in all five families; the printed
Table X and C's Table III fail in all five families with cN = +1 (with cN = -1 only the aa' Lap^2 family passes).
Runtime ~1 s.
"""
import sympy as sp
import printed_inputs as PI
import printed_targets as PT
import derived as DV

y = sp.Symbol('y', positive=True)
x = PI.x


def Bx(f):
    return sp.expand((4*y - y**2)*sp.diff(f, y, 2) + 4*(2 - y)*sp.diff(f, y))


def Bn(f, n):
    for _ in range(n):
        f = Bx(f)
    return f


def lhs_by_family(cN=1, totals=PI.TOTALS, tableII=PI.TABLE_II):
    fam = {}
    for X in PI.ORDER_X:
        t = totals[X]
        sgn = cN.get(X, 1) if isinstance(cN, dict) else cN
        f4 = 256*(PI.at4(t['c1'])/y**3 + PI.at4(t['c2'])/y**2 + sp.sympify(t['e'])/y)   # f_X(D=4) in units U
        for (astr, nb, nl, w) in PI.OPERATORS_D4[X]:
            fam[(astr, nl)] = fam.get((astr, nl), 0) + sgn*w*Bn(f4, nb)
    for (astr, nb, nl), g in tableII.items():
        fam[(astr, nl)] = fam.get((astr, nl), 0) + Bn(sp.sympify(g).subs(x, y/4), nb)
    return fam


def rhs_by_family(rows):
    fam = {}
    for (astr, nb, nl), g in rows.items():
        fam[(astr, nl)] = fam.get((astr, nl), 0) + Bn(sp.expand(sp.sympify(g).subs(x, y/4)), nb)
    return fam


def residual_ok(res, nl):
    res = sp.simplify(sp.expand(sp.expand_log(res, force=True)))
    if nl == 0:
        return res == 0, res
    if nl == 1:
        return sp.diff(res, y) == 0, res
    return sp.simplify(sp.diff(res, y, 2)) == 0, res


def run(name, rows, cN=1):
    L, Rr = lhs_by_family(cN), rhs_by_family(rows)
    print('-- %s --' % name)
    allok = True
    for key in sorted(set(L) | set(Rr), key=str):
        ok, res = residual_ok(Rr.get(key, 0) - L.get(key, 0), key[1])
        allok = allok and ok
        txt = 'pass' if ok else 'FAIL, residual = %s' % sp.factor(res)
        print('   family %-20s Lap^%d : %s' % (PI.ASTRUCT_TEXT[key[0]], key[1], txt))
    print('   all families pass:', allok)
    return allok


V0 = DV.assemble()['rows']
print('== exact family test: cN sum_X X f_X(D=4) + Table II  vs  sum of rows (x = y/4) ==')
run('derived Table X (V0, cN = +1)', V0, cN=1)
run('printed Table X of Paper B (cN = +1)', PT.TABLE_X, cN=1)
run('C Table III (row 1 = 0) (cN = +1)', PT.C_TABLE_III, cN=1)
run('printed Table X of Paper B tested with cN = -1', PT.TABLE_X, cN=-1)
V1 = DV.assemble({'cN': -1})['rows']
run('derived V1 (cN = -1)', V1, cN=-1)
V7 = DV.assemble({'cN': {'delta': -1, 'zeta': -1}})['rows']
run('derived V7 (delta, zeta with cN = -1)', V7, cN={'delta': -1, 'zeta': -1})
