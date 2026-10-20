"""check_rows.py -- Tables VIII-X: derived rows and Totals versus the printed values.

Purpose
    Main comparison of T31.  For every row of Tables I-III without nabla^2 the a ln a and a terms of
        w a^(p-2) Dop^N S_K[f]     (units u0(0,k) H^4/(4 pi)^2; Dop = Box/H^2 at k = 0)
    are computed three ways and compared with the printed Tables VIII-X (printed_targets.py):
      [P] from the printed key integrals of Tables IV-VII (derived.assemble with default inputs);
      [E] from the exact engine engine_T31.py, i.e. WITHOUT the printed Tables IV-VII;
      [F] from the closed formula  w 2^N a[-alpha ln a + (3 + N/2) alpha - beta].
    The printed tables are compared in their own normalization: Table VIII includes the coupling
    ratio kt^2/kappa^2 = 1/144, Table X does not include ktt^2/kappa^2 = 1/12 (shown by the
    comparison itself, see the 'ratio' lines); both normalizations are printed.
    It also checks the internal consistency of the printed tables (sum of the printed rows versus the
    printed Total).
Equations / tables checked: Paper C v3 Tables VIII, IX, X (rows 1-8 and Totals).
Expected result: [P] = [E] = [F] for every row; differences with the print in
    VIII row 7 (ln a coefficient), IX row 7, IX Total, X row 7, X row 8, X Total (see output).
Runtime: about 3 s.
"""
import sympy as sp
import derived as DV
import printed_targets as PT
import printed_inputs as PI

La = DV.La
inpP = DV.default_inputs()
outP = DV.assemble(inpP)                     # kappa^2 units, printed key integrals
outE = DV.derived_targets('engine')          # kappa^2 units, engine key integrals
inp_raw = DV.default_inputs()
inp_raw['weight_in_entry'] = {'VIII': False, 'IX': False, 'X': False}
outRaw = DV.assemble(inp_raw)

W = {'VIII': sp.Rational(1, 144), 'IX': 1, 'X': sp.Rational(1, 12)}
PRINTED_CONVENTION = {'VIII': 'kappa2', 'IX': 'kappa2', 'X': 'raw'}   # established below by 'ratio'


def f(p):
    return f"a[{p[0]} ln a + {p[1]}]" if p != (0, 0) else "0 (no a ln a, a term)"


all_same = True
summary = []
print("Entries: (coefficient of a ln a, coefficient of a) in units u0(0,k) H^4/(4 pi)^2\n")
for T in ('VIII', 'IX', 'X'):
    conv = PRINTED_CONVENTION[T]
    print(f"===== Table {T}  (printed normalization: {conv}; weight w = {W[T]}) =====")
    sumP = [0, 0]
    for n in list(range(1, 9)):
        dP = outP['rows'][T][n]['lead']
        dE = outE['rows'][T][n]['lead']
        dF = outP['closed_form'][T][n]
        same = (sp.simplify(dP[0] - dE[0]) == 0 and sp.simplify(dP[1] - dE[1]) == 0)
        if n >= 5:
            same &= (sp.simplify(dP[0] - dF[0]) == 0 and sp.simplify(dP[1] - dF[1]) == 0)
        all_same &= same
        mine = dP if conv == 'kappa2' else outRaw['rows'][T][n]['lead']
        pr = PT.PRINTED[T][n]
        sumP[0] += pr[0]
        sumP[1] += pr[1]
        diff = (sp.nsimplify(pr[0] - mine[0]), sp.nsimplify(pr[1] - mine[1]))
        status = 'agree' if diff == (0, 0) else 'DIFFER'
        print(f" row {n}: derived {f(mine):28s} printed {f(pr):28s} -> {status}"
              f"{'' if status == 'agree' else f'  (printed - derived = {diff})'}   [P=E=F: {same}]")
        if n >= 5:
            raw = outRaw['rows'][T][n]['lead']
            rat = [sp.nsimplify(pr[i]/raw[i]) if raw[i] != 0 else None for i in (0, 1)]
            print(f"        ratio printed/raw = {rat}   (raw = {f(raw)}, kappa^2 = {f(dP)})")
        summary.append((T, n, mine, pr, status))
    totM = outP['totals'][T] if conv == 'kappa2' else outRaw['totals'][T]
    totP = PT.PRINTED[T]['Total']
    diffT = (sp.nsimplify(totP[0] - totM[0]), sp.nsimplify(totP[1] - totM[1]))
    stT = 'agree' if diffT == (0, 0) else 'DIFFER'
    print(f" Total: derived {f(totM):26s} printed {f(totP):26s} -> {stT}"
          f"{'' if stT == 'agree' else f'  (printed - derived = {diffT})'}")
    print(f" internal check: sum of PRINTED rows = a[{sp.nsimplify(sumP[0])} ln a + {sp.nsimplify(sumP[1])}]"
          f"  vs printed Total a[{totP[0]} ln a + {totP[1]}]"
          f"  -> {'consistent' if (sp.nsimplify(sumP[0]-totP[0]) == 0 and sp.nsimplify(sumP[1]-totP[1]) == 0) else 'INCONSISTENT'}")
    print(f" derived Total in kappa^2 units: {f(outP['totals'][T])};  raw: {f(outRaw['totals'][T])}\n")
    summary.append((T, 'Total', totM, totP, stT))

print("[P] (printed key integrals) = [E] (exact engine) = [F] (closed formula) for all rows:", all_same)
print("\nSummary of differences with the print:")
for (T, n, mine, pr, st) in summary:
    if st != 'agree':
        print(f"   Table {T} {('row ' + str(n)) if n != 'Total' else 'Total'}: printed {f(pr)}, derived {f(mine)}")

S = [sum(outP['totals'][T][i] for T in ('VIII', 'IX', 'X')) for i in (0, 1)]
print(f"\nSum of the derived Totals in kappa^2 units (VIII + IX + X/12): a[{sp.nsimplify(S[0])} ln a + {sp.nsimplify(S[1])}]")
Sp = [PT.PRINTED['VIII']['Total'][i] + PT.PRINTED['IX']['Total'][i] + sp.Rational(1, 12)*PT.PRINTED['X']['Total'][i]
      for i in (0, 1)]
print(f"Sum of the printed Totals with the same weights (VIII + IX + X/12): a[{sp.nsimplify(Sp[0])} ln a + {sp.nsimplify(Sp[1])}]")
