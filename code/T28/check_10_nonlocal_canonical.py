"""
check_10_nonlocal_canonical.py  --  T28 (sequential pass): the nonlocal part of C (34) = (43) = (11), as printed (Tables
I-III with Paper C's own weights) and as corrected, compared through the canonical form at D = 4, x != x'
(representation independent; row-by-row comparisons are meaningless because the external operators are linearly
dependent, T22-1, T24 (5), T26-1).

Canonical form (canon.py, copied from code/T27, validated in T24/T26):  every symmetric kernel of this sector is
uniquely  (aa') H^8 [ p^2 Phi_pp(y) + p s Phi_ps(y) + s^2 Phi_ss(y) ],  p = aa', s = a^2 + a'^2.  Units: kappa^2 H^8/(4pi)^4.

Checked
  (0) self-tests of canon.py (Box on f(y) = Bop f;  Lap f(y) = aa'(P + u Q) f);
  (1) the corrected tables reproduce the closed forms of corrected_inputs.py: Table II' (T24, R) -> kinetic kernel;
      Table III' (T26 canonical, R3, R2) -> cross kernel; Table I' = 0;
  (2) Paper C's printed nonlocal input in kappa^2 units, with C's weights: (1/144) Table I + Table II + (1/12) Table III
      (row 1 of Table III = 0, C v3 = Erratum item 3); and, for comparison, the 2017 reading (Table III weight 1/144,
      row 1 = 2 ln x/x);
  (3) printed - corrected, per table and in total;  the corrected total is
      -(kappa^2 H^8/(4pi)^4)[512 (aa')^3/y^3 + 512 (aa')^3/y^4 + 1920 (aa')^2 (a-a')^2/y^4]  (T27 (5)).
Expected result: (0), (1) True; the printed input differs from the corrected one (ln(aa') terms, ln y terms and
rational terms); the numbers are recorded in expected_output/check_10_nonlocal_canonical.txt.
Runtime ~ 1-2 min.
"""
import sympy as sp
import canon as CN
import printed_inputs as P
import corrected_inputs as CI

Y = CN.Y
xp, lnxp, Lp = P.x, P.lnx, P.L          # symbols of the printed tables
xs = CI.x                               # symbol of the corrected tables


def printed_rows(table, keys, row1=None):
    """printed table (list of entries in x, lnx, L) -> {key: coefficient as a function of x (with log) and lnaa}."""
    rows = {}
    for k, e in zip(keys, table['rows']):
        rows[k] = sp.sympify(e).subs(lnxp, sp.log(xp))
    if row1 is not None:
        rows[keys[0]] = row1
    return rows


def canon_rows(rows, xsym, lnaa=None):
    if not rows:
        return {'pp': sp.Integer(0), 'ps': sp.Integer(0), 'ss': sp.Integer(0), 'anti': (0, 0)}
    return CN.canonical(CN.rows_expr(rows, xsym, lnaa))


def show(tag, c):
    print('  %-44s Phi_pp = %s' % (tag, sp.factor(c['pp'])))
    print('  %-44s Phi_ps = %s' % ('', sp.factor(c['ps'])))
    print('  %-44s Phi_ss = %s' % ('', sp.factor(c['ss'])))
    if any(sp.simplify(a) != 0 for a in c.get('anti', (0, 0))):
        print('  %-44s ANTISYMMETRIC REMAINDER %s' % ('', c['anti']))


ok = True
print('(0) canon.py self-tests: Box f(y) = Bop f:', CN.box_matches_Bop(), '; Lap f(y) = aa\'(P + uQ) f:', CN.lap_matches_PQ())
ok &= CN.box_matches_Bop() and CN.lap_matches_PQ()

print('(1) corrected tables -> closed forms')
cII = canon_rows(CI.TABLE_II_CORR, xs)
k_kin = {k: CI.CLOSED_KIN[k].subs(CI.Yc, Y) for k in ('pp', 'ps', 'ss')}
k_cross = {k: CI.CLOSED_CROSS[k].subs(CI.Yc, Y) for k in ('pp', 'ps', 'ss')}
r = CN.is_zero_canon(CN.canon_diff(cII, k_kin))
print('  Table II\' (T24, R) = kinetic closed form:', r)
ok &= r
for rep in ('canonical', 'R3', 'R2'):
    c3 = canon_rows(CI.TABLE_III_CORR[rep], xs)
    r = CN.is_zero_canon(CN.canon_diff(c3, k_cross))
    print('  Table III\' (T26, %s) = cross closed form (per kappa kappa~):' % rep, r)
    ok &= r
k_corr = CN.canon_add(k_kin, k_cross, CI.W_TABLE_III.subs(CI.D, 4))
show('corrected total (A: 0, kinetic + cross/12):', k_corr)

print('(2) Paper C\'s printed nonlocal input, kappa^2 units')
cI = canon_rows(printed_rows(P.TARGETS_C_TableI, CI.C_ROWS13), xp)
cIIp = canon_rows(printed_rows(P.TARGETS_C_TableII, CI.C_ROWS14), xp, Lp)
cIIIp = canon_rows(printed_rows(P.TARGETS_C_TableIII, CI.C_ROWS13), xp)
cIII17 = canon_rows(printed_rows(P.TARGETS_C_TableIII, CI.C_ROWS13, row1=2 * sp.log(xp) / xp), xp)
show('Table I (= A Table IV), per kappa~^2:', cI)
show('Table II (= B Table VI), per kappa^2:', cIIp)
show('Table III (v3, row 1 = 0), per kappa~~^2:', cIIIp)
w1, w3 = sp.Rational(1, 144), sp.Rational(1, 12)
c_print = CN.canon_add(CN.canon_add(cIIp, cI, w1), cIIIp, w3)
c_2017 = CN.canon_add(CN.canon_add(cIIp, cI, w1), cIII17, w1)
show('printed total, C v3 weights (1/144, 1, 1/12):', c_print)
show('2017 reading (III weight 1/144, row 1 = 2L):', c_2017)

print('(3) printed - corrected')
show('Table I: printed - 0 (x 1/144):', {k: w1 * cI[k] for k in ('pp', 'ps', 'ss')})
show('Table II: printed - corrected:', CN.canon_diff(cIIp, k_kin))
show('Table III: printed - corrected (x 1/12):', {k: w3 * (cIIIp[k] - k_cross[k]) for k in ('pp', 'ps', 'ss')})
d_tot = CN.canon_diff(c_print, k_corr)
show('TOTAL printed (v3) - corrected:', d_tot)
print('  total printed differs from corrected:', not CN.is_zero_canon(d_tot))
print('  printed total contains ln(aa\') (Lu, Lv):', any(c_print[k].has(CN.Lu) or c_print[k].has(CN.Lv)
                                                       for k in ('pp', 'ps', 'ss')),
      '; contains ln y:', any(c_print[k].has(CN.LYs) for k in ('pp', 'ps', 'ss')))
print('ALL CONSISTENCY CHECKS (0), (1) PASSED:', ok)
