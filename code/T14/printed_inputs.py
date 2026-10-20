"""printed_inputs.py -- the printed inputs used by task T14, as SymPy objects with sources.

Purpose
    Collect every printed equation that T14 uses as an INPUT.  Paper B = S. Boran, E. O. Kahya,
    S. Park, arXiv:1704.05880v3 (PDF built 12 Nov 2018); Paper A = arXiv:1409.7753v2.  All items
    were transcribed from page renders (200-300 dpi) of PAPERS/P2_1704.05880v3.pdf, not from
    pdftotext.  The dictionary INPUTS is what derived.assemble() consumes; a corrected input is
    propagated by editing a copy of INPUTS and calling assemble() again.

    The printed TARGETS of T14 [A (30); B (22), (61)-(67)] are kept separately in
    printed_targets.py and are never used by derived.py.

Equations used (Paper B, arXiv v3, PDF page)
    (4)   p.2  a(eta) = -1/(H eta)                          [conformal patch]
    (13)  p.3  -iM^2_3pt(x;x') = < i dS/dphi(x) . i dS/dphi(x') >_0      [definition, normalization 1]
    (21)  p.4  L_K3pt = -(1/2) kappa d_mu phi d_nu phi ( -h^{mu nu} + (1/2) eta^{mu nu} h )
               = L_K3c + L_K3d
    (30)  p.5  etabar_{mu nu} = eta_{mu nu} + d^0_mu d^0_nu
    (40)  p.6  i[_{mu nu} Delta_{rho sigma}] = sum_{I=A,B,C} [_{mu nu} T^I_{rho sigma}] i Delta_I
    (42)  p.6  [T^A] = 2 etabar_{mu(rho} etabar_{sigma)nu} - 2/(D-3) etabar_{mu nu} etabar_{rho sigma}
    (43)  p.6  [T^B] = -4 d^0_{(mu} etabar_{nu)(rho} d^0_{sigma)}
    (44)  p.6  [T^C] = 2/((D-3)(D-2)) [(D-3) d^0_mu d^0_nu + etabar_{mu nu}][(D-3) d^0_rho d^0_sigma + etabar_{rho sigma}]
    (45)  p.6  i Delta_A = A(y) + k ln(aa'),  k = H^{D-2} Gamma(D-1)/((4 pi)^{D/2} Gamma(D/2))
    (46)  p.6  A(y): first coefficient Gamma(D/2-1) (correct, unlike KW07 (I.14)); y^0 term
               -pi cot(pi D/2) Gamma(D-1)/Gamma(D/2) (times H^{D-2}/(4 pi)^{D/2})
    (49)  p.7  lim i Delta_A = k [ -pi cot(pi D/2) + 2 ln a ]
    (50)  p.7  lim i Delta_B = k x (-1/(D-2))  -> -H^2/(4 pi)^2
    (51)  p.7  lim i Delta_C = k x 1/((D-2)(D-3)) -> H^2/(4 pi)^2
    (55)  p.7  Box = -a^-2 d_0^2 - (D-2) H a^-1 d_0 + a^-2 nabla^2
    (58)  p.8  i Delta_cf = Gamma(D/2-1)/(4 pi)^{D/2} (4/Dx^2)^{D/2-1} = (aa')^{D/2-1} F(y),
               F(y) = H^{D-2}/(4 pi)^{D/2} Gamma(D/2-1) (4/y)^{D/2-1}            [= (32), p.5]
    (59)  p.8  i Delta_{A,B,C} = A(y), B(y), C(y)   (k ln(aa') of i Delta_A kept apart, "logarithm part")
    (60)  p.8  d_mu d'_nu i Delta_A = d^0_mu d^0_nu (i/a^{D-2}) delta^D(x-x') + A'' d_mu y d'_nu y + A' d_mu d'_nu y
               (used, as in (64)'s second line, for F(y), whose leading coefficient equals that of A)
    (31)  p.5  y = a a' H^2 { |x-x'|^2 - (|eta-eta'| - i delta)^2 }

Prior-verified input (not printed in Paper B; KW07 audit, notes ch03, Task 6, derived = printed):
    KW07 (I.46): -iM^2_3pt = -k^2 d_a d'_r{W i[^{ab}D^{rs}] d_b d'_s iD_A} + k^2/2 d^m d'_r{W i[^a_a D^{rs}] d_m d'_s iD_A}
                 + k^2/2 d_a d'^n{W i[^{ab}D^r_r] d_b d'_n iD_A} - k^2/4 d^m d'^n{W i[^a_a D^r_r] d_m d'_n iD_A},
                 W = (aa')^{D-2}.

Sequential pass (corrected inputs)
    LEDGER_STATUS records, for every input, which ledger entry (if any) touches it. No ledger entry
    changes the value of a T14 input, so CORRECTED_INPUTS == INPUTS. Entries that change only the
    reading: T01-2c (frame: phi~, M~^2), T02-1 (B (29): g^ = a^2 eta, so (55) holds), T02-2
    (i Delta_cf = F(y) inside the series (47)-(48); coincidence limits unchanged), T02-4 (k ln(aa') of
    i Delta_A is kept apart as the logarithm part). Earlier corrected outputs used: T01 (1), (3), (4);
    T02 (1)-(5); T03 (5) (coincident values); for the classification only, T10 (1), (2), (4), (5);
    for hand-off observations only (check_05 (e), (f)), T13 (4), (5).

Runtime
    < 1 s (definitions only; running the file prints the dictionary).
"""
import sympy as sp

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
kappa = sp.Symbol('kappa', positive=True)
Pc = sp.Symbol('Pc')            # pi*cot(pi*D/2), kept as a symbol; Pc = 2/(D-4) + O(D-4)

INPUTS = {
    # (13): -iM^2_3pt = norm13 * < i dS/dphi(x) i dS/dphi(x') >_0
    'norm13': sp.Integer(1),
    # (21): L_K3 = cc * d_mu phi d_nu phi h^{mu nu} + cd * d_mu phi d^mu phi h
    'cc21': kappa/2,
    'cd21': -kappa/4,
    # (42): T^A = tA[0] * etabar_{mu(rho} etabar_{sigma)nu} + tA[1] * etabar_{mu nu} etabar_{rho sigma}
    'tA': (sp.Integer(2), -2/(D - 3)),
    # (43): T^B = tB * d^0_{(mu} etabar_{nu)(rho} d^0_{sigma)}
    'tB': sp.Integer(-4),
    # (44): T^C = tC[0] * [tC[1] d^0 d^0 + etabar]_{mu nu} [tC[1] d^0 d^0 + etabar]_{rho sigma}
    'tC': (2/((D - 3)*(D - 2)), D - 3),
    # (45): k
    'k': H**(D - 2)*sp.gamma(D - 1)/((4*sp.pi)**(D/2)*sp.gamma(D/2)),
    # (49)-(51): coincidence limits in units of k; (49) split into its dS-invariant part and the ln a part
    'A0_over_k': -Pc,                    # A(y -> 0) / k
    'lnA_over_k': sp.Integer(2),         # (49): + 2 ln a  (from k ln(aa') at coincidence)
    'B0_over_k': -1/(D - 2),
    'C0_over_k': 1/((D - 2)*(D - 3)),
    # (55): a^2 Box = box[0] d_0^2 + box[1] H a d_0 + box[2] nabla^2
    'box55': (sp.Integer(-1), -(D - 2), sp.Integer(1)),
    # (58): i Delta_cf = (aa')^{cf_pow} F(y)
    'cf_pow58': D/2 - 1,
    # (60): local term of d_0 d'_0 of A (or F): loc_coef * i * a^{loc_pow} delta^D
    'loc_coef60': sp.Integer(1),
    'loc_pow60': 2 - D,
    # (58) flat normalization  i Delta_cf = c_flat * (Dx^2)^{1-D/2}
    'c_flat58': sp.gamma(D/2 - 1)/(4*sp.pi)**(D/2)*4**(D/2 - 1),
}

SOURCES = {
    'norm13': 'B (13), p.3: -iM^2_3pt = < i dS/dphi(x) i dS/dphi(x\') >_0',
    'cc21': 'B (21), p.4: -(1/2) kappa d phi d phi (-h^{mu nu}) -> +kappa/2',
    'cd21': 'B (21), p.4: -(1/2) kappa d phi d phi (+eta h/2) -> -kappa/4',
    'tA': 'B (42), p.6', 'tB': 'B (43), p.6', 'tC': 'B (44), p.6',
    'k': 'B (45), p.6',
    'A0_over_k': 'B (49), p.7 (the -pi cot part; = y^0 term of (46))',
    'lnA_over_k': 'B (49), p.7 (the 2 ln a part)',
    'B0_over_k': 'B (50), p.7', 'C0_over_k': 'B (51), p.7',
    'box55': 'B (55), p.7',
    'cf_pow58': 'B (58), p.8 (= (32), p.5)',
    'loc_coef60': 'B (60), p.8', 'loc_pow60': 'B (60), p.8',
    'c_flat58': 'B (58), p.8: Gamma(D/2-1)/(4pi)^{D/2} (4/Dx^2)^{D/2-1}',
}

LEDGER_STATUS = {
    'norm13': 'T01-2c / T01 (4): the definition is for phi~ and M~^2 (rescaled frame); value 1 unchanged',
    'cc21': 'no ledger entry; T01 (3) confirms B (21) as printed (coupling kappa, not kappa~)',
    'cd21': 'no ledger entry; T01 (3) confirms B (21) as printed',
    'tA': 'no ledger entry; T02 (1): tensor factors = KW07 (I.22)-(I.24), they invert the kinetic operator',
    'tB': 'no ledger entry; T02 (1)',
    'tC': 'no ledger entry; T02 (1)',
    'k': 'no ledger entry; T02-4 concerns the label A(y) in B (59); B (45) carries k ln(aa\') explicitly',
    'A0_over_k': 'no ledger entry; T03 (5) confirms i Delta_A(x;x) = -k Pc + 2k ln a',
    'lnA_over_k': 'no ledger entry; T02-4: the delta x k ln(aa\') piece belongs to the logarithm part (ii)',
    'B0_over_k': 'T02-2 (i Delta_cf = F(y) inside B (47)): reading only; value unchanged (T03 (5))',
    'C0_over_k': 'T02-2 (reading only); value unchanged (T03 (5))',
    'box55': 'T02-1 (B (29) must read g^ = a^2 eta, R^ = D(D-1)H^2) and T02 (3): (55) confirmed; value unchanged',
    'cf_pow58': 'T01-2c, T02-2, T02 (3): (58) is the rescaled-frame propagator (aa\')^{D/2-1} F(y); unchanged',
    'loc_coef60': 'no ledger entry; T02 (5): B (60) = KW07 (I.52); on (aa\')^{D/2-1} F the coefficient is i',
    'loc_pow60': 'no ledger entry; T02 (5)',
    'c_flat58': 'no ledger entry',
}
CORRECTED_INPUTS = dict(INPUTS)          # identical values (see LEDGER_STATUS)

# KW07 (I.46), prior-verified (definition sign = printed sign); W = (aa')^{D-2} sits inside the outer derivatives.
# Each entry: (coefficient / kappa^2, graviton contraction type, outer pair, inner pair)
KW07_I46 = [
    (sp.Integer(-1), 'X^{ab rs}', ('a', 'r'), ('b', 's')),
    (sp.Rational(1, 2), 'X^a_a^{rs}', ('m', 'r'), ('m', 's')),
    (sp.Rational(1, 2), 'X^{ab}^r_r', ('a', 'n'), ('b', 'n')),
    (sp.Rational(-1, 4), 'X^a_a^r_r', ('m', 'n'), ('m', 'n')),
]

if __name__ == '__main__':
    print('T14 printed inputs (Paper B arXiv v3 unless stated)')
    for key, val in INPUTS.items():
        print(f'  {key:12s} = {val}      [{SOURCES[key]}]')
    print('  KW07 (I.46) (prior-verified):')
    for row in KW07_I46:
        print('     ', row)
    print('  sequential pass: ledger status of each input')
    for key, val in LEDGER_STATUS.items():
        print(f'      {key:12s}: {val}')
    print('  CORRECTED_INPUTS == INPUTS :', all(sp.simplify(sp.sympify(CORRECTED_INPUTS[kk]) - sp.sympify(INPUTS[kk])) == 0
                                             if not isinstance(INPUTS[kk], tuple) else CORRECTED_INPUTS[kk] == INPUTS[kk]
                                             for kk in INPUTS))
    # sanity: (58) flat normalization equals Gamma(D/2-1)/(4 pi^{D/2})
    print('  c_flat58 == Gamma(D/2-1)/(4 pi^{D/2}) :',
          sp.simplify(INPUTS['c_flat58'] - sp.gamma(D/2 - 1)/(4*sp.pi**(D/2))) == 0)
