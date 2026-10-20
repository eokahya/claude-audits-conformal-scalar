"""compare_seq.py -- T23 sequential comparison: printed  vs  step (printed inputs)  vs  corrected inputs.

Purpose
    For every T23 target this script lists three values:
      P  the printed value (printed_targets.py),
      S  the value derived from the PRINTED inputs (derived.assemble(PRINTED_INPUTS)): the step check,
      C  the value derived from the CORRECTED inputs (derived.assemble(CORRECTED_INPUTS)): the sequential result,
    and classifies each discrepancy:
      NEW        P != S : an error made in this step (independent of upstream errors);
      INHERITED  S != C : caused only by upstream errors already in the ledger (T10, T13-T17 entries).
    It also re-runs the diagnostics that explain the NEW errors (row sums, Table III Total, eps1 entry,
    (154) bracket, (155) constant, second forms of (154)-(156), gamma coefficients, (152) prefactor).
Method: exact sympy comparisons; D = 4 values by limits; Laurent expansions with sympy series.
Expected output: expected_output/compare_seq.txt.   Runtime: about 1 min.
"""
import sympy as sp
from printed_inputs import D, STRUCTS, EQ57, EQ67
import printed_targets as PT
from derived import assemble, laurent, PRINTED_INPUTS, CORRECTED_INPUTS, Pc

g = sp.EulerGamma


def same(a, b):
    return sp.simplify(sp.sympify(a) - sp.sympify(b)) == 0


def at4(x):
    x = sp.sympify(x)
    return sp.nsimplify(sp.limit(x, D, 4)) if x.has(D) else x


def tag(P, S, C):
    t = []
    t.append('NEW' if not same(P, S) else 'step-ok')
    t.append('INHERITED' if not same(S, C) else 'no-upstream-change')
    return ' / '.join(t)


Rs = assemble(PRINTED_INPUTS)
Rc = assemble(CORRECTED_INPUTS)

print('=== (a) (151): local part of alpha f_alpha (units U); the Table XI Total is unchanged by the ledger ===')
for k in ['B2', 'HB', 'dB', 'L', 'H3d', 'H4']:
    P = PT.EQ151_LOCAL[k]; S = Rs['eq151'].get(k, 0); C = Rc['eq151'].get(k, 0)
    print(f'  {k:4s} P {str(sp.factor(P)):24s} S {str(sp.factor(S)):26s} C = S: {same(S, C)} | D=4: {at4(P)} / {at4(S)} | {tag(P, S, C)}')
print('  printed B2 term written "H^2 a^2 Box^2": one H^2 too many (dimension) -> typo; its coefficient is right')

print('\n=== (b) Tables III-V in the printed layout (gamma3 folded into gamma1, gamma2; eps3 separate) ===')
nP = nS = 0
for k, rows in PT.TABLES.items():
    for X, P in rows.items():
        S = Rs['rows_folded'][X].get(k, 0)
        C = Rc['rows_folded'][X].get(k, 0)
        neg = (not same(P, S)) and same(P, -S)
        nP += 1; nS += same(P, S)
        print(f'  Table {PT.TABLE_OF[k]:3s} {k:4s} {X:7s} {tag(P, S, C):34s}{" (sign)" if neg else "":8s} '
              f'D=4: P {at4(P)} | S {at4(S)} | C {at4(C)}')
        print(f'       S = {sp.factor(S)} ;  C = {sp.factor(C)}')
print(f'  printed entries equal to the step values: {nS} of {nP}')
print('  entries absent from the printed tables (S ; C), incl. the H^3 a d0 column and the eps3 row:')
for X in ['alpha', 'beta2', 'gamma1', 'gamma2', 'delta', 'eps1', 'eps2', 'eps3']:
    keys = set(Rs['rows_folded'][X]) | set(Rc['rows_folded'][X])
    for k in sorted(keys):
        if X not in PT.TABLES.get(k, {}):
            S = Rs['rows_folded'][X].get(k, 0); C = Rc['rows_folded'][X].get(k, 0)
            print(f'     {X:7s} {k:4s} S {sp.factor(S)} (D=4 {at4(S)}) ; C {sp.factor(C)} (D=4 {at4(C)})')

print('\n  Column Totals (sum over all ten operators):')
for k in ['H4', 'B2', 'HB', 'L', 'dB', 'LB', 'Ld', 'H3d']:
    P = PT.TABLE_TOTALS.get(k, None)
    S = Rs['totals'].get(k, 0); C = Rc['totals'].get(k, 0)
    rs = sp.factor(sp.simplify(sum(PT.TABLES[k].values()))) if k in PT.TABLES else None
    if P is None:
        print(f'   {k:4s} printed: (column absent) | S {sp.factor(S)} (D=4 {at4(S)}) | C {sp.factor(C)} (D=4 {at4(C)}) | INHERITED from T10-4 (omission)')
        continue
    print(f'   {k:4s} printed Total = printed row sum: {same(P, rs)} | {tag(P, S, C)} | D=4: P {at4(P)} | S {at4(S)} | C {at4(C)}')
    print(f'        S = {sp.factor(S)} ;  C = {sp.factor(C)}')

print('\n  Diagnostics of the NEW errors in the tables:')
T3 = PT.TABLES['H4']
print('   Table III Total == alpha + beta2 - gamma1 + gamma2 of the printed entries:',
      same(PT.TABLE_TOTALS['H4'], T3['alpha'] + T3['beta2'] - T3['gamma1'] + T3['gamma2']))
T5 = PT.TABLES['L']
alt = -D*(D**2 - 7*D + 4)/(4*(D - 1))
print('   Table V H^2 Lap Total == row sum with eps1 entry -D(D^2-7D+4)/(4(D-1)) (4 -> D):',
      same(PT.TABLE_TOTALS['L'], T5['alpha'] + T5['beta2'] + T5['delta'] + alt + T5['eps2']))
print('   Table V Lap Box: printed delta, eps1 = -1 x step values (both): ',
      same(PT.TABLES['LB']['delta'], -Rs['rows']['delta']['LB']), same(PT.TABLES['LB']['eps1'], -Rs['rows']['eps1']['LB']))
n = 1 - D/2
Palpha = -D/((D - 1)*(D - 2))
print('   alpha H^2 Lap: printed D/(D-1) = P_alpha*2n:', same(PT.TABLES['L']['alpha'], Palpha*2*n),
      '; correct P_alpha*4n(n-1) =', sp.factor(Palpha*4*n*(n - 1)))
print('   alpha H^3 a d0 in (151): printed -D(D-2)/(D-1) = P_alpha*4n^2:', same(PT.EQ151_LOCAL['H3d'], Palpha*4*n**2),
      '; correct P_alpha*4n^3 =', sp.factor(Palpha*4*n**3))
# gamma1: which (1/y)^{D-1} coefficient reproduces the printed folded gamma1 row?
from kinlib import localize, fold_gamma3_eps3
import printed_inputs as PI
tt = dict(PI.DEFAULT_INPUTS['totals'])
t1x = (D - 4)*D**2*(D - 2)**2/(128*(D - 1))
tt['gamma1'] = (t1x, tt['gamma1'][1])
rowg = localize('gamma1', *fold_gamma3_eps3(tt)['gamma1'])
print('   gamma1 folded row with t1(XIII) = (D-4)D^2(D-2)^2/(128(D-1)): HB equals printed:',
      same(rowg.get('HB', 0), PT.TABLES['HB']['gamma1']), '; H4 equals -printed:', same(rowg.get('H4', 0), -PT.TABLES['H4']['gamma1']))
t2s = sp.Symbol('t2s')
rb = localize('beta2', PI.TOTALS['beta2'][0], t2s)
sol_HB = sp.solve(sp.Eq(rb['HB'], PT.TABLES['HB']['beta2']), t2s)
sol_H4 = sp.solve(sp.Eq(rb['H4'], PT.TABLES['H4']['beta2']), t2s)
print('   beta2: t2(XII) reproducing the printed HB entry:', [sp.factor(s) for s in sol_HB],
      '; the printed H4 entry:', [sp.factor(s) for s in sol_H4], '; one common value:',
      any(same(s1, s2) for s1 in sol_HB for s2 in sol_H4))
rbn = localize('beta2', PI.TOTALS['beta2'][0], -PI.TOTALS['beta2'][1])
print('   beta2 with t2 -> -t2: HB, H4 equal printed:', same(rbn['HB'], PT.TABLES['HB']['beta2']),
      same(rbn['H4'], PT.TABLES['H4']['beta2']))
print('   eps2 entry -D/(D-1) corresponds to t2(XVIII) = -D(D-2)/(128(D-1)):',
      same(localize('eps2', 0, -D*(D - 2)/(128*(D - 1))).get('L', 0), PT.TABLES['L']['eps2']))
print('   eps3: printed Table XIX Total has t1 = -(D-2)^2/64, t2 = 0 -> step row', Rs['rows']['eps3'],
      '; printed Table V has no eps3 row; corrected row (t1 = 0, T17-4):', Rc['rows']['eps3'])

print('\n=== (c) d1-d6: printed first form (P1), Laurent of P1, printed second form (P2); step (S); corrected (C) ===')
for k in ['B2', 'HB', 'H4', 'L', 'dB', 'H3d']:
    rS, fS = Rs['laurent'][k]; rC, fC = Rc['laurent'][k]
    if k in PT.D_FIRST:
        Bp, ap, cp = PT.D_FIRST[k]
        TS, sS = Rs['parts'][k]; TC, sC = Rc['parts'][k]
        print(f'  {k}: Tables bracket  P {sp.factor(Bp)} | S {sp.factor(TS)} | C {sp.factor(TC)}')
        print(f'      bracket {tag(Bp, TS, TC)} ; D=4: P {at4(Bp)} | S {at4(TS)} | C {at4(TC)}')
        sP = ap + cp*Pc
        print(f'      local share (units k\') P {sp.factor(sP)} | S {sp.factor(sS)} | C {sp.factor(sC)} | {tag(sP, sS, sC)}')
        if k in ('B2', 'dB'):
            print(f'      Laurent: printed 0 ; S ({rS}, {fS}) ; C ({rC}, {fC})')
            continue
        r1, f1 = laurent(PT.first_form(k)); r2, f2 = laurent(PT.D_SECOND[k])
        print(f'      Laurent P1: pole {r1}  finite {f1}  gamma {sp.expand(f1).coeff(g)}')
        print(f'      Laurent P2: pole {r2}  finite {f2}  gamma {sp.expand(f2).coeff(g)}   (P1 - P2: pole {sp.simplify(r1 - r2)}, finite {sp.simplify(f1 - f2)})')
        print(f'      Laurent S : pole {rS}  finite {fS}  gamma {sp.expand(fS).coeff(g)}')
        print(f'      Laurent C : pole {rC}  finite {fC}  gamma {sp.expand(fC).coeff(g)}')
        wrong = sp.gamma(D/2)/((D - 4)*(D - 3))*Bp + sp.gamma(D - 1)*(ap + cp*Pc)
        rw, fw = laurent(wrong)
        print(f'      P1 with Gamma(D-1)/Gamma(D/2) -> Gamma(D-1): pole {rw}, finite {fw}; equals P2: '
              f'{sp.simplify(rw - r2) == 0 and sp.simplify(fw - f2) == 0}')
    else:
        print(f'  {k} (d6, not in (152)): S ({rS}, {fS}) ; C ({rC}, {fC})   [omission: T10-4]')
print('  (154) bracket = printed Table IV Total:', same(PT.D_FIRST['HB'][0], PT.TABLE_TOTALS['HB']),
      '| with -3D^4 and (D-1)^2 it would be:', same((D**5 - 3*D**4 - 14*D**3 + 82*D**2 - 60*D + 24)/(4*(D - 2)*(D - 1)**2),
                                                   PT.TABLE_TOTALS['HB']))
print('  (155) bracket = printed Table III Total:', same(PT.D_FIRST['H4'][0], PT.TABLE_TOTALS['H4']),
      '| (156) bracket = printed Table V Total:', same(PT.D_FIRST['L'][0], PT.TABLE_TOTALS['L']))
cH3 = EQ57['H3d'][1] + EQ67['H3d'][1]
print(f'  (155) constant -9/2 = sum of the H^3 a d0 constants of (57), (67) ({EQ57["H3d"][1]} + {EQ67["H3d"][1]} = {cH3}):',
      cH3 == sp.Rational(-9, 2), '; the H^4 a^2 constant of (67) is +4')
r2, _ = laurent(PT.D_SECOND['H4'])
print(f'  (155) second form pole {r2} vs first form pole {laurent(PT.first_form("H4"))[0]}; bracket needed at D=4:',
      r2 - 4*at4(PT.D_FIRST['H4'][2]))
print('  printed gamma coefficients 205/18, 98/3, -65/3; Laurent of the printed first forms gives',
      [sp.expand(laurent(PT.first_form(k))[1]).coeff(g) for k in ('HB', 'H4', 'L')])

print('\n=== (d) finite ln(aa\') line of (152) ===')
for k in ['HB', 'H3d', 'H4', 'L']:
    print(f'  {k:4s} P {PT.EQ152_LOG[k]} [x i kappa^2/(4pi)^2] | S {Rs["log"].get(k, 0)} [x i kappa^2/(8pi^2)] | C {Rc["log"].get(k, 0)}')
print('  prefactor: P i kappa^2/(4pi)^2 ; S i kappa^2 k\'(4) = i kappa^2/(8pi^2) = 2 i kappa^2/(4pi)^2  -> NEW (factor 2)')
print('  coefficients: P = S (11/4, 11/2, -6, -3/2) ; C = 0 (exactly O(D-4): T13 + T15)  -> INHERITED (T13-7b, T15-3)')

print('\n=== (e) counterterm structure after the corrected vertices (T10-4: V[P2] = H^2 d^2), Laurent (pole, finite) ===')
print('  S:', Rs['residual'])
print('  C:', Rc['residual'])
print('  d3 pole (shift symmetry requires 0): S', Rs['shift_d3_pole'], '| C', Rc['shift_d3_pole'], '| printed', sp.Rational(-148, 3) + 24)

print('\n=== (f) diagnostic variants of the PRINTED inputs (variant_inputs.py) ===')
from variant_inputs import VARIANTS
for name, inp in VARIANTS.items():
    Rv = assemble(inp)
    lv = {k: Rv['laurent'][k] for k in ('HB', 'H4', 'L', 'LB', 'Ld')}
    print(f'  [{name}]  poles: d2 {lv["HB"][0]}, d3 {lv["H4"][0]}, d4 {lv["L"][0]}, LapBox {lv["LB"][0]}, HLapd0 {lv["Ld"][0]}'
          f' | ln(aa\') (units i kappa^2/8pi^2): {dict((k, v) for k, v in Rv["log"].items() if v != 0)}')
print('  printed first forms: poles d2 -61/9, d3 -76/3, d4 82/3 (Tables with +kappa^2: (155), (156) contain the printed'
      ' Table III, V Totals with + sign; with -kappa^2 they would enter with the opposite sign)')
