"""check_totals_inputs.py -- T32: consistency of the input Totals of Tables VIII-X.

Purpose
    The Totals of Tables VIII-X are the inputs of (56).  Before using them we test them against the
    other printed numbers of the same tables, and we determine which coupling weights the printed
    entries already contain (needed for 'the weights' target of (56)).

Checks
    (i)   printed rows 5-8 summed versus the printed Total (rows 1-4 are printed as 0);
    (ii)  linearity test of the weights: rows 5 of Tables VIII, IX, X have the same operator
          (aa')^2(a^2+a'^2) Box^3/H^2 and f = c ln x/x, so their entries must be proportional to c
          times the weight contained in the entry;
    (iii) rows 5-8 recomputed from the printed f(x), the printed Tables V/VII and the rule of (55)/(E2)
          (variant D of inputs_variants.py; non-authoritative, owners T31/T30).

Expected result
    (i)   VIII: ln-part rows -56/15 vs Total -1/40 (constants agree, 9/80);  IX: constants rows 27/2 vs
          Total 51/2 (ln-parts agree, -2/3);  X: ln-part rows -480 vs Total -352 (constants agree, 1834).
    (ii)  VIII row 5 / IX row 5 = (27/5)(1/144): Table VIII entries contain 1/144;
          X row 5 / IX row 5 = -6 = 1/(-1/6): Table X entries do not contain 1/12.
    (iii) recomputed rows agree with the printed rows except VIII row 7 (ln part), IX row 7,
          X row 7 and X row 8; recomputed Totals VIII (-1/40, 9/80), IX (0, 11/2), X (0, 192).
    Runtime ~2 s.
"""
import sympy as sp
from printed_inputs import CONSISTENCY_DATA, INPUTS, D
from inputs_variants import rows_recomputed, totals_rowsum, totals_printed

R = sp.Rational
rows = CONSISTENCY_DATA['rows']

print('(i) printed rows 5-8 summed vs printed Total   [ (coef of a ln a, coef of a) ]')
rs, tp = totals_rowsum(), totals_printed()
for T in ('VIII', 'IX', 'X'):
    ok = tuple(sp.simplify(x - y) == 0 for x, y in zip(rs[T], tp[T]))
    print(f'    {T:4s}: row sum = {rs[T]}   Total = {tp[T]}   agree (ln a, a) = {ok}')

print('(ii) weights contained in the printed entries (rows 5: same operator, f = c ln x/x)')
c = {T: sp.sympify(rows[T][0][1][0]) for T in ('VIII', 'IX', 'X')}
e = {T: tuple(sp.sympify(x) for x in rows[T][0][2]) for T in ('VIII', 'IX', 'X')}
for T in ('VIII', 'X'):
    ratio = [sp.simplify(e[T][j]/e['IX'][j]) for j in (0, 1)]
    print(f'    {T} row 5 / IX row 5 = {ratio}  ;  ratio of f coefficients = {sp.simplify(c[T]/c["IX"])}'
          f'  ;  implied weight inside the {T} entries = {[sp.simplify(r/(c[T]/c["IX"])) for r in ratio]}')
print('    D = 4 weights from the Appendix-A sentence: Table I', INPUTS['AppA_sentence']['w_I'].subs(D, 4),
      ', Table III', INPUTS['AppA_sentence']['w_III'].subs(D, 4))

print('(iii) rows 5-8 recomputed (variant D) versus printed')
rr = rows_recomputed()
for T in ('VIII', 'IX', 'X'):
    for j, (N, der, pr) in enumerate(rr[T]):
        flag = 'ok' if (sp.simplify(der[0] - pr[0]) == 0 and sp.simplify(der[1] - pr[1]) == 0) else 'DIFFERS'
        print(f'    {T:4s} row {j+5} (N={N}): recomputed {der}   printed {pr}   {flag}')
    tot = (sum(r[1][0] for r in rr[T]), sum(r[1][1] for r in rr[T]))
    print(f'    {T:4s} recomputed Total = {tot}   printed Total = {tp[T]}')
# a diagnostic: the printed row 7 of X equals the recomputation with D^2 instead of D^1
from inputs_variants import Dop, lead, a, L
S2 = {'1/x': -1/a, 'ln x/x': -L/a + 3/a}
for T, cw in (('IX', 1), ('X', 1), ('VIII', R(1, 144))):
    N, (c1, c0), pr = rows[T][2]
    g = c1*S2['ln x/x'] + c0*S2['1/x']
    print(f'    diagnostic {T} row 7 with D^2 instead of D^1: {lead(cw*a**2*Dop(Dop(g)))}   printed {pr}')
