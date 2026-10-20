"""check_canonical.py -- exact general-D test of the T16 rows (Paper B, Tables XI-XX) in canonical form.

Purpose   Decide, exactly and for general D, whether a set of coefficient functions f_X reproduces the
          normal part of the terms of B (62).  Both sides are reduced to the unique canonical form
              (aa')^{D/2-1} H^4 [ p^2 Phi_pp(y) + p s Phi_ps(y) + s^2 Phi_ss(y) ],  p = aa', s = a^2 + a'^2,
          (bruteforce.py for the left side, opmaps.py for sum_X X[f_X]) and compared as functions of y.
Equations checked
          (76)-(82) + the reduction: derived unit brackets U_1, U_2, U_3+U_4, U_5, U_6+U_7, U_8 (and the
          alternative route U2_alt); the assembled total sum_k c_k U_k;
          the printed rows of Tables XI-XX, grouped as the tables allow:
            term 2  <-> C_A-part of f_X(A)         (header C_A f(A)),
            terms 1, 3, 4 <-> C_A^{-1}-marked part of f_X(A),
            terms 5-8 <-> f_X(B),
            term 9  <-> f_X(C)                     (header +C_C f(C), (62) has -C_C),
          as printed and with the misprint readings of printed_inputs.VARIANTS;
          diagnosis of the differences (exact identities between power sums).
Method    A, B, C = y**q (q symbolic: every power, no integration constants), F = y**(1-D/2) (the printed
          F of (58)) and, for the derived rows, also F = y**pF (pF symbolic).  D symbolic throughout.
          Exact rational-function arithmetic in sympy.
Expected  every derived test prints True; every printed group prints False (also with the variants);
          the diagnosis lines print True (they identify the printed rows as derived rows plus explicit
          n0 = D/2-1 proportional terms).  A numerical sample (D = 4, q = -1/3) of each nonzero
          residual is printed to show it is not a rounding artefact.
Runtime   ~ 60 s.
"""
import sympy as sp
import bruteforce as bf
import derived as dv
import printed_inputs as pi
from opmaps import canon, add
from powcalc import PS, I, d, Y

D, n0 = dv.D, dv.n0
q, pF = sp.symbols('q pF')
CA = (D - 1) / (D - 3)


def ref_canon(expr, Fexp):
    pp, ps, ss, an = bf.canonical(expr)
    assert all(sp.simplify(x) == 0 for x in an), 'antisymmetric part'
    return [bf.to_ps(x, {'A': q, 'F': Fexp}) for x in (pp, ps, ss)]


def same(c1, c2):
    return all((a - b).is_zero() for a, b in zip(c1, c2))


def sample(c1, c2):
    out = []
    for a, b in zip(c1, c2):
        r = (a - b).simplified()
        out.append([float(sp.N(sp.sympify(v).subs({D: 4, q: sp.Rational(-1, 3)}))) for v in r.values()])
    return out


ut = bf.unit_terms(bf.Af)
BF_GROUPS = {1: ut[1], 2: ut[2], 34: ut[3] + ut[4], 5: ut[5], 67: ut[6] + ut[7], 8: ut[8]}
FUN = {1: dv.U1, 2: dv.U2, 34: dv.U34, 5: dv.U5, 67: dv.U67, 8: dv.U8}

print('== 1. derived unit brackets vs brute force (exact, general D, A = y^q) ==')
for Fexp, lab in [(1 - D / 2, 'F = y^(1-D/2)'), (pF, 'F = y^pF (generic)')]:
    F, P = PS.mono(Fexp), PS.mono(q)
    for k, expr in BF_GROUPS.items():
        print(f'  {lab:20s} U_{k:<3}:', same(ref_canon(expr, Fexp), canon(FUN[k](P, F))))
    print(f'  {lab:20s} U2_alt (route via (85)_00 and (S)):', same(ref_canon(ut[2], Fexp), canon(dv.U2_alt(P, F))))

print('== 2. assembled total sum_k c_k U_k (inputs (62), (63)) vs brute force of the full (62) ==')
F, P = PS.mono(1 - D / 2), PS.mono(q)
qB, qC = sp.symbols('qB qC')
res = dv.assemble(A=P, B=PS.mono(qB), C=PS.mono(qC), F=F)
CC = 2 * (D - 2) / (D - 3)
utB, utC = bf.unit_terms(bf.Bf), bf.unit_terms(bf.Cf)
full_bf = CA * ut[2] - ut[1] - ut[3] - ut[4] + utB[5] + utB[6] + utB[7] + utB[8] - CC * utC[9]
pp_, ps_, ss_, an_ = bf.canonical(full_bf)
ref_full = [bf.to_ps(x, {'A': q, 'B': qB, 'C': qC, 'F': 1 - D / 2}) for x in (pp_, ps_, ss_)]
print('  -iM^2_3ptK(normal)/kappa^2 = + sum_X X[f_X]  (A, B, C = y^q, y^qB, y^qC):', same(ref_full, canon(res['total'])))
print('  derived multiplier of the C rows (c_9 / C_C)  :', sp.simplify(res['coef'][9] / CC), '  (printed headers: +1)')

print('== 3. printed rows vs brute force (exact) ==')
R = {'2': ref_canon(ut[2], 1 - D / 2), 'unitA': ref_canon(-ut[1] - ut[3] - ut[4], 1 - D / 2),
     'B': ref_canon(ut[5] + ut[6] + ut[7] + ut[8], 1 - D / 2)}
rowsets = {'2': 'A_CA', 'unitA': 'A_unit', 'B': 'B'}
var_sets = {'2': [(), ('g1_quarter', 'e1_half'), ('g1_quarter', 'e1_half', 'e3_y2')],
            'unitA': [()], 'B': [(), ('g1B_half', 'e2B_yBF1')]}
for g, key in rowsets.items():
    for var in var_sets[g]:
        rows = {op: pi.PRINTED_TARGETS['rows'][key](op, P, F, var) for op in pi.OPS_TABLES}
        c = canon(rows)
        ok = same(R[g], c)
        print(f'  group {g:6s} variant {str(var):40s}: {ok}')
        if not ok:
            print('      residual sample (D=4, q=-1/3), coefficients of the powers in Phi_pp, Phi_ps, Phi_ss:',
                  [[round(x, 6) for x in r] for r in sample(c, R[g])])
# C rows with the printed header +C_C versus (62)'s -C_C: identical to the A_CA test with A -> C
print('  C rows: printed f(C) = printed C_A-part of f(A) with A -> C, so they fail exactly like group 2;')
print('          in addition the header sign +C_C contradicts the -C_C of (62) (derived multiplier -1).')

print('== 4. diagnosis (exact identities between power sums, per operator) ==')
G = I(P * d(F, 2), 2); K = I(d(P) * d(F))
# (a) C_A^{-1} part: printed = -U1 - U34 minus the n0 terms of identity (R)/(74) and minus (n0/2) zeta I^2[AF']
der_u = add(dv.U1(P, F), dv.U34(P, F), coeffs=[-1, -1])
miss_u = {'eps3': d(G) * Y * n0, 'eps1': G * (n0 * (D - 1)), 'zeta': I(G) * (-n0 / 2) + I(P * d(F), 2) * (n0 / 2)}
pr_u = {op: pi.rows_A_unit(op, P, F) for op in pi.OPS_TABLES}
diff_u = add(pr_u, der_u, miss_u, coeffs=[1, -1, 1])
print('  printed C_A^{-1} part == derived(-U1-U34) - [n0 eps3 yG\' + n0(D-1) eps1 G - (n0/2) zeta I[G] + (n0/2) zeta I^2[AF\']] :',
      all(v.is_zero() for v in diff_u.values()))
# (b) B rows: printed (with gamma1(B) factor 1/2 and y[BF'] readings) = derived + Delta67
der_b = add(dv.U5(P, F), dv.U67(P, F), dv.U8(P, F))
W2 = I(d(P) * d(F), 2)
delta67 = {'eps1': W2 * n0 + G * (n0 * (D - 1)), 'eps2': W2 * n0, 'eps3': (d(G) * Y - W2) * n0, 'zeta': I(G) * (-n0 / 2)}
pr_b = {op: pi.rows_B(op, P, F, ('g1B_half', 'e2B_yBF1')) for op in pi.OPS_TABLES}
diff_b = add(pr_b, der_b, delta67, coeffs=[1, -1, -1])
print('  printed f(B) [gamma1 1/4->1/2, y[BF]->y[BF\']] == derived(U5+U6+U7+U8) + Delta67 :',
      all(v.is_zero() for v in diff_b.values()))
print('     Delta67 = n0{eps1[I^2[B\'F\'] + (D-1)G_B] + eps2[I^2[B\'F\']] + eps3[yG_B\' - I^2[B\'F\']] - zeta[I[G_B]/2]}')
print('     Delta67 is not a null combination (canonical form nonzero):',
      not all(x.is_zero() for x in canon(delta67)))
print('     the (B) differences of the unprimed terms 5 and 8 are only the two misprints:',
      all(add({op: pi.rows_B(op, P, F, ('g1B_half', 'e2B_yBF1')) for op in ['beta2', 'gamma1', 'gamma2', 'gamma3']},
              der_b, coeffs=[1, -1]).get(op, PS()).is_zero() for op in ['beta2', 'gamma1', 'gamma2', 'gamma3']))
# (c) term 2: identified sub-pieces
ab = add(dv.H2dd(P * F), dv.Lapdd(I(P * d(F), 2)), dv.H2dd(I(d(P) * F)), coeffs=[-n0 * D / 2, n0 / 2, n0 * (D - 1)])
pr2 = {op: pi.rows_A_CA(op, P, F, ('g1_quarter', 'e1_half')) for op in pi.OPS_TABLES}
print('  [hand comparison of the row texts, see notes] term 2, step (2a)-(2b): derived gamma1 entries  -(n0 D/2)(D-2)^2/4 [AF] + n0(D-1)(D-2)^2/4 I[A\'F]',
      '; printed has (D^2-4D+4) without the 1/4 (factor 4 too large)')
print('  [hand comparison of the row texts, see notes] term 2, step (2a)-(2b): derived eps1 entry -(n0 D/2)(I[AF]/2 - [AF]); printed -(n0 D/4)(...) (factor 1/2)')
can_ab = canon(ab)
print('  term 2: printed C_A-part (with both corrections) minus derived (2a)+(2b) minus derived (2c) is nonzero:',
      not same(canon(pr2), canon(dv.U2(P, F))))
print('== 5. n0 -> 0 (D = 2) limit: all printed-minus-derived differences of groups (C_A^{-1}) and (B) vanish ==')
print('  miss_u at D=2:', all(PS({s.subs(D, 2): c.subs(D, 2) for s, c in v.d.items()}).is_zero() for v in miss_u.values()),
      '  Delta67 at D=2:', all(PS({s.subs(D, 2): c.subs(D, 2) for s, c in v.d.items()}).is_zero() for v in delta67.values()))

print('== 6. cross-check of the C_C sign with the printed Total of Table XI (leading power only) ==')
# A, C -> leading term F (B (46)-(48)); F = c y^{1-D/2}, c^2 = H^{2D-4} Gamma(D/2-1)^2 pi^{-D} / 16
Fl = PS.mono(1 - D / 2)
I2FF = I(Fl * d(Fl, 2), 2).simplified()          # coefficient of y^{2-D} (times c^2)
c = list(I2FF.values())[0] / 16                    # in units H^{2D-4} Gamma^2 pi^{-D}
printed_total = -D / (64 * (D - 1))
for lab, val in [('printed rows 2C_A f(A) + 2C_C f(C)  (+C_C)', 2 * (CA + CC) * c),
                 ('printed rows with -C_C               ', 2 * (CA - CC) * c),
                 ('derived rows  C_A G_A - C_C G_C      ', (CA - CC) * c)]:
    print(f'  {lab}: {sp.factor(val)}   equals printed Total -D/(64(D-1)): {sp.simplify(val - printed_total) == 0}')
