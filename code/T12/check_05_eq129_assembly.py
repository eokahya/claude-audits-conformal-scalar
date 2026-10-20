"""check_05_eq129_assembly.py -- sign conventions and the assembly of the renormalized result (129).

Paper A = arXiv:1409.7753v2, pp. 10, 14-18.  Inputs: (59), (91), (123)-(128) [printed]; derived rows from
derived.py; ledger corrections from corrected_inputs.py (T03, T04-1, T10-3/4/6, T11, T11-4/5, T12 rows).
Printed Tables I-III (T11 targets) appear ONLY in parts (d) and (d2), as printed-vs-printed reference values that
identify the sign convention used inside (123); they are not used to derive any T12 target.

Parts
  (a) (128) -> (129): with -iM^2_ren = -iM^2_reg + s * (+i c_i kappa^2 a^2 O_i delta^D), the divergent d_i cancel
      and the local part becomes -i kappa^2 a^2 Dc_i O_i delta only for s = -1 (vertices SUBTRACTED).  With the vertices
      added (T10-6) the same family arises from c_i = d_i + Dc_i, with +i kappa^2 Dc_i.
  (b) Convention of Table IV: compare the derived rows (printed inputs, flipped (114) and recomposed (114)) with the
      printed rows: count rows equal with sign +1 and with sign -1.
  (c) The factor of Table IV in -iM~^2: (91) gives -kappa~^2 (sign); T04-1 gives the factor 4: -4 kappa~^2 H^4/(4pi)^4.
  (d) Reference (printed vs printed): d2, d3, d4 and the d0 term of (123) through the printed Totals of Tables I-III.
  (d2) Reference: the a^2 Box^2 delta^D column of Table II reproduced with sign +1 (Tables I-III list +bracket).
  (e) The 4-point term (59) (T03: final value correct) and its removal by Dc3 in both insertion conventions.
  (f) The Lap^2 row and the pointwise null property of the corrected Table IV (from check_02's exact reduction).
  (g) The corrected (129') written out in both conventions.
Expected: (a) s=-1 cancels, s=+1 leaves 2 d_i; (b) with the flipped (114) all 12 nonzero rows equal +derived;
(c) -4 kt^2; (d) d2 = +7/80, d3, d4 = +(kt^2/k^2) x Totals, d0 term = +9/40 (printed normalization);
(d2) three entries reproduced with sign +1; (e) Dc3 = 1/(8 pi^2) (subtracted), -1/(8 pi^2) (added);
(f) printed Lap^2 row 0, corrected -8 ln x; corrected LHS total identically 0, printed LHS total nonzero.
Runtime: about 5 s.
"""
import sympy as sp
import printed_inputs as PI
import corrected_inputs as CI
import printed_targets as PT
import derived as DV
import check_02_tableIV_exact_yu as C2

R = sp.Rational
D = PI.D
x = DV.x
print('== (a) counterterm sign needed for (128) -> (129) ==')
d, Dc = sp.symbols('d Dc')
c = -d + Dc                                      # (128)
for sv in (+1, -1):
    loc = sp.expand(d - sv*c)                    # coefficient of -i kappa^2 a^2 O_i delta
    print(f'  s = {sv:+d}: local coefficient of -i kappa^2 a^2 O_i delta = {loc};  matches (129) [= Dc]: {sp.simplify(loc - Dc) == 0}')
c_add = d + Dc                                   # vertices added (T10-6): -i k^2 d + i k^2 c = +i k^2 Dc
print(f'  vertices added (T10-6) with c_i = d_i + Dc_i: local part = +i kappa^2 x ({sp.expand(c_add - d)}) O_i delta'
      f'  -> same family with Dc_i -> -Dc_i relative to (129)')

print('== (b) convention of the printed Table IV ==')
for ver in ('flipped', 'recomposed'):
    rows = DV.assemble(version=ver)[0]
    plus = [k for k in PT.ROW_ORDER if PT.TABLE_IV[k] != 0 and sp.simplify(PT.TABLE_IV[k] - rows.get(k, 0)) == 0]
    minus = [k for k in PT.ROW_ORDER if PT.TABLE_IV[k] != 0 and sp.simplify(PT.TABLE_IV[k] + rows.get(k, 0)) == 0]
    print(f'  printed inputs, {ver:10s} (114): nonzero printed rows equal to +derived: {len(plus)};  to -derived: {len(minus)}')
print('  => Table IV entries are coefficients of +kt^2 H^4/(4pi)^4 for the nonlocal part of (aa\') sum_X X f_X (bracket).')

print('== (c) the factor of Table IV in -iM~^2 ==')
print(f'  printed (91): {PI.EQ91_SIGN:+d} kt^2;  corrected (T04-1): {CI.CORRECTED_INPUTS["MULT_BRACKET"]:+d} kt^2;'
      f'  printed (123)/(129): {PI.EQ123["tableIV_sign"]:+d} x [Table IV];  corrected: {CI.CORRECTED_INPUTS["TABLE_IV_FACTOR"]}')
print(f'  kt^2/k^2 at D = 4: {PI.KT_OVER_K.subs(D, 4)**2}  => -4 kt^2 H^4/(4pi)^4 = -kappa^2 H^4/({sp.Integer(256)*36} pi^4)')

print('== (d) reference: convention of the local terms inside (123) (printed vs printed; T11 targets) ==')
KT2 = PI.KT_OVER_K**2
G = sp.gamma(D/2)/((D - 4)*(D - 3))
T1_tot = (D**7 - 29*D**6 + 282*D**5 - 540*D**4 - 856*D**3 + 224*D**2 + 1664*D + 3328)/(32*(D - 2)**2*(D + 1))   # Table I
T2_tot2 = (D - 4)*(D**4 - 23*D**3 + 124*D**2 + 260*D + 208)/(8*(D - 2)**2*(D + 1))                                # Table II col 2
T2_tot3 = (3*D**5 - 3*D**4 - 34*D**3 + 96*D**2 + 112*D - 192)/((D - 2)**2*(D**2 - 1))                              # Table II col 3
T3_tot2 = (D - 4)*(D**4 - 23*D**3 + 124*D**2 + 356*D + 400)/(8*(D - 2)*(D + 1))                                    # Table III col 2
print('  d3 - (kt/k)^2 Gamma(D/2)/((D-4)(D-3)) x TableI_Total      =', sp.simplify(PI.D_COEFFS['d3'] - KT2*G*T1_tot))
print('  d4 - (kt/k)^2 Gamma(D/2)/((D-4)(D-3)) x TableII_col3_Total =', sp.simplify(PI.D_COEFFS['d4'] - KT2*G*T2_tot3))
print('  d2(D=4) from TableII col2 Total:', sp.limit(KT2*G*T2_tot2, D, 4), ' printed d2 =', PI.D_COEFFS['d2_D4'])
v = sp.limit(KT2*G*T3_tot2, D, 4)
print('  d_0-term coefficient from TableIII col2 Total at D=4:', v, ' printed in (123): +', PI.EQ123['d0_term_coeff_kappa2'])
print('  => printed (123): -i k^2 a^2 d_i O_i = -(Tables I, II quantities) [sign of (91)]; "+9/40" and "+Table IV" carry +.')

print('== (d2) convention of Tables I-III: leading a^2 Box^2 delta^D column of Table II (printed-vs-printed reference) ==')
unit = sp.I*PI.H**(D - 4)*sp.gamma(D/2)/((4*sp.pi)**(D/2)*(D - 4)*(D - 3))
lead = {'alpha': PI.TOTALS['alpha']['p2']*PI.P_LOC*PI.LOC112[0],
        'gamma1': PI.TOTALS['gamma1']['p0']*PI.P_LOC*4/((D - 2)*(D - 1)*D),
        'gamma2': 2*PI.TOTALS['gamma2']['p0']*PI.P_LOC*4/((D - 2)*(D - 1)*D)}
printed_T2_col1 = {'alpha': -(D + 2)*(D + 4)/(2*(D - 2)**2*(D + 1)),
                   'gamma1': (D - 20)*(D + 2)/(2*(D - 2)**2*(D + 1)),
                   'gamma2': 12*(D + 2)/((D - 2)**2*(D + 1))}
for X, val in lead.items():
    cX = sp.factor(sp.simplify(sp.gammasimp(val/unit)))
    print(f'  {X:7s}: + local part of kt^2 (aa\')^(D/2-1) X f_X -> {cX};  printed Table II entry: '
          f'{sp.factor(printed_T2_col1[X])};  difference: {sp.simplify(cX - printed_T2_col1[X])}')

print('== (e) the 4-point term (59) and its removal by Dc3 ==')
br = sum(cc*vv for cc, vv in PI.EQ59['bracket_terms'])
print(f'  bracket = {br}; correct prefactor i kappa^2/3 = 48 i kt^2 (T03-5) -> 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4 (printed final, T03)')
Dc3 = sp.Symbol('Dc3')
k2 = CI.CORRECTED_INPUTS['FOURPT_COEFF_KAPPA2']
sol_sub = sp.solve(sp.Eq(-Dc3 + k2/(16*sp.pi**2), 0), Dc3)[0]
sol_add = sp.solve(sp.Eq(+Dc3 + k2/(16*sp.pi**2), 0), Dc3)[0]
print(f'  subtracted vertices (A (129)): -i k^2 a^2 Dc3 H^4 + 2 i k^2 H^4 a^2/(16 pi^2) = 0 for Dc3 = {sol_sub}')
print(f'  added vertices (T10-6)       : +i k^2 a^2 Dc3 H^4 + 2 i k^2 H^4 a^2/(16 pi^2) = 0 for Dc3 = {sol_add}')

print('== (f) the (aa\') Lap^2 row and the pointwise null property of the corrected Table IV ==')
rows_c = DV.assemble(CI.CORRECTED_INPUTS, 'corrected')[0]
rows_b = DV.assemble(CI.V5B_INPUTS, 'corrected')[0]
print('  printed Lap^2 row:', PT.TABLE_IV[('p1', 0, 2)], ';  corrected (V5):', rows_c.get(('p1', 0, 2), 0),
      ';  corrected (V5b):', rows_b.get(('p1', 0, 2), 0))
print('  (aa\') sum_X X[f_X] at x != x\' / ((aa\')^3 H^4 U), exact in (y, u):')
print('     printed inputs  :', C2.by_u(C2.lhs(PI.PRINTED_INPUTS)))
print('     corrected (V5)  :', C2.by_u(C2.lhs(CI.CORRECTED_INPUTS)))
print('     corrected (V5b) :', C2.by_u(C2.lhs(CI.V5B_INPUTS)))
print('  => with the ledger corrections the 13 rows form a pointwise null combination: Table IV has no nonlocal content;')
print('     the corrected rows encode only a local distribution at x = x\' (G09).  The Lap^2-row "check" tests nothing:')
print('     the corrected table is itself a pointwise-null representation whose Lap^2 row is nonzero (-8 ln x), and')
print('     zeta is redundant pointwise with gamma1, gamma2, eps2 (check_06 (C)) (T12-1, statement-level).')

print('== (g) corrected (129\') ==')
print('  A convention (vertices subtracted, (128) as printed), D = 4, rescaled frame (M~^2; M^2_phys = aa\' M~^2):')
print('   -iM~^2_ren = -i kappa^2 [Dc1 (a^2 Box^2 + 2 H^2 a^2 Box + 4 H a d0 Box) + Dc2 (H^2 a^2 Box + 2 H^3 a d0)')
print('                + Dc3 H^4 a^2 + Dc4 H^2 Lap] delta^4                                          [T10-3, T10-4]')
print('                + 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4                                         [(59), T03]')
print('                - 4 kt^2 H^4/(4pi)^4 sum_r O_r[g_r^corr]   (= 0 for x != x\'; local, G09)      [T04-1, T11-5, T12]')
print('                (no H^3 a d0 delta^4 term: T11-4)')
print('  B/C convention (vertices added, T10-6): the same with Dc_i -> -Dc_i.')
print('  By T11 (classification of the local terms) the last term is a finite local distribution in')
print('  span{V[P2] = H^2 d^2 delta^4, S3, S4}; with the 4-point term (S3) and T11\'s finite local parts it is absorbed')
print('  into Dc2, Dc3, Dc4, which gives T11\'s (A.129\'):')
print('   -iM~^2_ren = i kappa^2 [Dc1 V[P1] + Dc2 H^2 d^2 + Dc3 H^4 a^2 + Dc4 H^2 Lap] delta^4   (vertices added)')
print('  i.e. the conformal-conformal part of Paper A has no physical (counterterm-independent) content at one loop.')
for i, k in enumerate(DV.ROW_ORDER, 1):
    print(f'     g_{i:<2d} {PT.ROW_LABELS[k]:30s} = {sp.expand(rows_c.get(k, 0))}')
