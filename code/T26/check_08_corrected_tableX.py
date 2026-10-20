"""check_08_corrected_tableX.py -- T26 (sequential pass): the decisive pointwise test of Table X against the direct kernel, and
the representation-independent split of the printed table's error.

Every table is reduced (canon.py, exact, all points x != x' at once) to the canonical form (aa')[p^2 Phi_pp + ps Phi_ps
+ s^2 Phi_ss] and compared with the direct kernel of (104) (check_06): Phi_pp = -1536 (y+4)/y^4, Phi_ps = Phi_ss = 0
(units N^2 = H^4/(4pi)^4 per prefactor).

  (1) corrected Table X, R2 (derived.assemble(corrected_inputs_dict('R2'))) = direct kernel; the same without the dropped f_zeta
      logarithm, with the printed (147) (T09-2), with cN = -1 (literal (130)), or with the printed Table II, is not.
  (2) R3 and the canonical (aa')^3-only representation = direct kernel; R3 - canonical = (3/4)(aa')^2(a-a')^2 H^4 [N_2 - 16 W^2]
      row by row (N_2 = the D = 4 nonlocal part of (145)); this vanishes as a distribution (see notes, Sec. T26:pair).
  (3) printed B Table X, C Table III (v3/erratum) and V0 (printed inputs): canonical forms; the split
          printed - direct = [printed - V0] (new, assembly) + [V0 - R2nolog] (inherited: Table II T19 + Totals T20-T22)
                             + [R2nolog - direct] (new: dropped logarithm),
      each component nonzero; the printed table contains ln y terms in its canonical form (impossible for the rational
      kernel) and y^-5 terms.
  (4) flat-space limit (H -> 0 at fixed aa', Dx, Deta): the corrected tables give -1536[H^2/Dx^6 + 4/(aa' Dx^8)] exactly, whose
      H^0 part is the flat cross kernel -4 kappa kappa~ d^2(dG.dG) (T25); V0 and C's Table III (row 1 = 0, Erratum item 3)
      have the same H^0 part; the printed B Table X has twice it (its row 1, 2 ln(x)/x, alone carries one full flat kernel).
  (5) ln(x)/x-content per family of the corrected tables: all zero.
Expected: (1) True then four False; (2) True, True, True; (3) all components nonzero; (4) ratios 1, 2, 1, 1; (5) zeros.
Runtime: about 1 min.
"""
import time
import sympy as sp
import canon as C
import derived as DV
import printed_inputs as PI
import printed_targets as PT
import corrected_inputs as CI

t0 = time.time()
x, Y = PI.x, C.Y
DIRECT = {k: v.subs(DV.Yc, Y) for k, v in DV.PHI_DIRECT.items()}


def canon(rows):
    c = C.canon_rows(rows, x)
    assert c['anti'] == (0, 0), c['anti']
    return {k: sp.factor(c[k]) for k in ('pp', 'ps', 'ss')}


def diff(c1, c2):
    return {k: sp.factor(sp.expand(c1[k] - c2[k])) for k in ('pp', 'ps', 'ss')}


def zero(c):
    return all(sp.simplify(c[k]) == 0 for k in ('pp', 'ps', 'ss'))


def show(c):
    return 'Phi_pp = %s;  Phi_ps = %s;  Phi_ss = %s' % (c['pp'], c['ps'], c['ss'])


print('== (1) corrected Table X, representation R2, against the direct kernel ==')
R2 = DV.assemble(DV.corrected_inputs_dict('R2'))['rows']
cR2 = canon(R2)
print('  R2 table:', show(cR2))
print('  equal to the direct kernel:', zero(diff(cR2, DIRECT)))
for name, inp in (('without the dropped f_zeta logarithm', DV.corrected_inputs_dict('R2', dropped_logs=False)),
                  ('with the printed (147) (nonlocal part of (1/y)^D)', DV.corrected_inputs_dict('R2', N0='printed')),
                  ('with cN = -1 (literal sign of (130))', DV.corrected_inputs_dict('R2', cN=-1)),
                  ('with the printed Table II', DV.corrected_inputs_dict('R2', tableII=PI.TABLE_II))):
    cc = canon(DV.assemble(inp)['rows'])
    print('  %-52s equal to the direct kernel: %s' % (name, zero(diff(cc, DIRECT))))
R2n = DV.assemble(DV.corrected_inputs_dict('R2', dropped_logs=False))['rows']
cR2n = canon(R2n)

print('\n== (2) R3 and the canonical representation ==')
R3 = DV.assemble(DV.corrected_inputs_dict('R3'))['rows']
CR = DV.canonical_rows()
cR3, cCR = canon(R3), canon(CR)
print('  R3 equal to the direct kernel:', zero(diff(cR3, DIRECT)), ';  canonical rows equal to the direct kernel:',
      zero(diff(cCR, DIRECT)))
L_, W_ = DV.lam, DV.om
N2 = {1: -16*L_, 0: 32*L_ - 16*W_}
exp = {('p2s', 1, 0): sp.Rational(3, 4)*N2[1], ('p2s', 0, 0): sp.Rational(3, 4)*(N2[0] - 16*W_**2),
       ('p3', 1, 0): -sp.Rational(3, 2)*N2[1], ('p3', 0, 0): -sp.Rational(3, 2)*(N2[0] - 16*W_**2)}
dif = {k: sp.expand(R3.get(k, 0) - CR.get(k, 0)) for k in set(R3) | set(CR)}
print('  R3 - canonical = (3/4)(aa\')^2 (a-a\')^2 H^4 [N_2 - 16 W^2] row by row:',
      all(sp.expand(dif.get(k, 0) - exp.get(k, 0)) == 0 for k in set(dif) | set(exp)))

print('\n== (3) printed tables: canonical forms and the split of the error ==')
cP, cC = canon(PT.TABLE_X), canon(PT.C_TABLE_III)
V0 = DV.assemble()['rows']
cV0 = canon(V0)
V0T19 = DV.assemble({'tableII': CI.TABLE_II_CORR})['rows']
cV0T19 = canon(V0T19)
print('  printed B Table X :', show(cP))
print('  printed C Table III:', show(cC))
print('  V0 (printed inputs):', show(cV0))
parts = {'printed - direct': diff(cP, DIRECT),
         'new (assembly): printed - V0': diff(cP, cV0),
         'inherited: V0 - R2nolog': diff(cV0, cR2n),
         '   of which Table II (T19): V0 - V0[T19 Table II]': diff(cV0, cV0T19),
         '   of which Totals (T20-T22): V0[T19 Table II] - R2nolog': diff(cV0T19, cR2n),
         'new (dropped log): R2nolog - direct': diff(cR2n, DIRECT),
         'C Table III - B Table X (row 1)': diff(cC, cP)}
for k, c in parts.items():
    print('  %-58s nonzero: %-5s %s' % (k, not zero(c), show(c)))
chk = {k: sp.simplify(parts['new (assembly): printed - V0'][k] + parts['inherited: V0 - R2nolog'][k]
                      + parts['new (dropped log): R2nolog - direct'][k] - parts['printed - direct'][k]) for k in ('pp', 'ps', 'ss')}
print('  components add up to printed - direct:', all(v == 0 for v in chk.values()))
print('  printed B table contains ln y in its canonical form (not a rational kernel):', any(cP[k].has(C.LYs) for k in cP),
      ';  V0:', any(cV0[k].has(C.LYs) for k in cV0))

print('\n== (4) flat-space limit (H -> 0 at fixed p = aa\', Dx, Deta; conformal coordinates) ==')
Hs, P, Dx, De = sp.symbols('H p Dx Deta', positive=True)
LH = sp.Symbol('lnH')


def flat(c):
    s = 2*P + Hs**2*De**2*P**2
    sub = {Y: P*Hs**2*Dx**2, C.LYs: sp.log(P) + 2*LH + 2*sp.log(Dx), C.Lu: sp.log(P)/2, C.Lv: sp.log(P)/2}
    K = sp.expand(Hs**8*P*(P**2*c['pp'].subs(sub) + P*s*c['ps'].subs(sub) + s**2*c['ss'].subs(sub)))
    out = {}
    for term in sp.Add.make_args(K):
        n = sp.powsimp(term).as_powers_dict().get(Hs, 0)      # exponent of H in this monomial (ln H kept as lnH)
        out[n] = out.get(n, 0) + term/Hs**n
    return {k: sp.factor(sp.expand(vv)) for k, vv in sorted(out.items())}


for name, c in (('corrected (= direct)', DIRECT), ('printed B Table X', cP), ('printed C Table III', cC),
                ('V0 (printed inputs)', cV0)):
    fl = flat(c)
    print('  %-22s powers of H present: %s' % (name, sorted(fl.keys())))
    if 0 in fl:
        print('      H^0 / (correct flat kernel -6144/(aa\' Dx^8)) = %s' % sp.simplify(fl[0]/(-6144/(Dx**8*P))))
    for n in sorted(fl.keys()):
        if n <= 0:
            print('      H^%s: %s' % (n, fl[n]))

print('\n== (5) ln(x)/x content per family of the corrected tables (must vanish) ==')
for name, rows in (('R2', R2), ('R3', R3), ('canonical', CR)):
    print('  %-10s %s' % (name, DV.lambda_content(rows, CI.TABLE_II_CORR)))
