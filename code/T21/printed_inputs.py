"""printed_inputs.py -- the printed inputs used by task T21, as sympy objects with their sources.

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3 (read from 200 dpi renders of pp. 5, 7-8, 11-18).
Task T21: reduction of the 3rd-6th terms of (B 104) to the eleven external operators
(B 90)-(B 100): rows (3A), (3C), (4A), (4C) of Tables XXI-XXXI and their header coefficients.

Only inputs are stored here.  The printed rows (targets) are in printed_targets.py and are never
read by derived.py.

Run `python3 printed_inputs.py` to print everything.
"""
import sympy as sp

D, H = sp.symbols('D H', positive=True)
C1, C2, C3, C4 = sp.symbols('C1 C2 C3 C4')

INPUTS = {
    'C105': dict(src='B (105), p. 13',
                 expr={'C1': sp.Integer(4), 'C2': 4 * (D - 2) / (D - 3), 'C3': 4 / (D - 3),
                       'C4': 4 * (D - 1) / (D - 3)}),
    # (104), p. 13: -iM^2_3ptcross = kappa~^2 { ...
    #   + d_0 [d_0 iDcf Lap'(-C2 iDA + C3 iDC)]          (3rd term)
    #   + d'_0[d'_0 iDcf Lap (-C2 iDA + C3 iDC)]          (4th term)
    #   + C4 d_0 [d_0 iDcf d'_0^2 (iDA - iDC)]            (5th term)
    #   + C4 d'_0[d'_0 iDcf d_0^2 (iDA - iDC)]  ... }      (6th term)
    'c104': dict(src='B (104), p. 13', pref='kappa~^2',
                 expr={'3A': -C2, '3C': C3, '4A': C4, '4C': -C4},
                 note="coefficients of A and C in the 3rd+4th terms (label 3) and 5th+6th terms "
                      "(label 4); the outer d_0 (d'_0) acts on everything (kinetic vertex at x (x'))"),
    # (113)-(120), pp. 15-17: coefficients of the structures that make up the 3rd-6th terms of (104)
    #   key: (equation, structure, propagator) -> coefficient (times kappa~^2)
    #   structures: 'T3' = d_0[d_0 iDcf Lap' iD],  'T4' = d'_0[d'_0 iDcf Lap iD],
    #               'T5' = d_0[d_0 iDcf d'_0^2 iD], 'T6' = d'_0[d'_0 iDcf d_0^2 iD]
    'c113_120': dict(src='B (113)-(120), pp. 15-17 (second forms, after d^2 -> -d_0^2 + Lap)', expr={
        ('113', 'T4', 'C'): 8 / (D - 2), ('113', 'T6', 'C'): -8 / (D - 2),
        ('114', 'T4', 'A'): -4 * (D - 1) / (D - 3), ('114', 'T6', 'A'): 4 * (D - 1) / (D - 3),
        ('114', 'T4', 'C'): 8 / ((D - 3) * (D - 2)), ('114', 'T6', 'C'): -8 / ((D - 3) * (D - 2)),
        ('115', 'T6', 'C'): -4 * (D - 3) / (D - 2), ('115', 'T4', 'C'): -4 / (D - 2),
        ('116', 'T4', 'A'): 4 / (D - 3), ('116', 'T4', 'C'): -4 / ((D - 3) * (D - 2)),
        ('116', 'T6', 'C'): -4 / (D - 2),
        ('117', 'T5', 'C'): -8 / (D - 2), ('117', 'T3', 'C'): 8 / (D - 2),
        ('118', 'T5', 'A'): 4 * (D - 1) / (D - 3), ('118', 'T3', 'A'): -4 * (D - 1) / (D - 3),
        ('118', 'T5', 'C'): -8 / ((D - 3) * (D - 2)), ('118', 'T3', 'C'): 8 / ((D - 3) * (D - 2)),
        ('119', 'T5', 'C'): -4 * (D - 3) / (D - 2), ('119', 'T3', 'C'): -4 / (D - 2),
        ('120', 'T3', 'A'): 4 / (D - 3), ('120', 'T3', 'C'): -4 / ((D - 3) * (D - 2)),
        ('120', 'T5', 'C'): -4 / (D - 2),
    }),
    'y31': dict(src='B (31), p. 5', expr="y = a a' H^2 (|x-x'|^2 - (|eta-eta'| - i delta)^2)"),
    'cf58': dict(src='B (58), p. 8', expr="i Delta_cf = (a a')^(D/2-1) F(y)"),
    'ABC59': dict(src='B (59), p. 8', expr="i Delta_{A,B,C} -> A(y), B(y), C(y) (normal parts)"),
    'box55': dict(src='B (55), p. 7', expr={'d0sq': -1, 'd0': -(D - 2), 'lap': 1},
                  note="Box = -a^-2 d_0^2 - (D-2) H a^-1 d_0 + a^-2 Lap (coefficients of a^-2 d_0^2, "
                       "H a^-1 d_0, a^-2 Lap)"),
    'lap56': dict(src='B (56), p. 8', expr="d'_i = -d_i, Lap' = Lap on functions of x - x'"),
    'I84': dict(src='B (84), p. 12', expr="I[f](y) = Int^y dy' f(y')"),
    'id73': dict(src='B (73), p. 11', expr={'faa': -(D - 1), 'lapI': sp.Rational(1, 2)},
                 note="(a' d_0 + a d'_0) f = -(D-1) H a a' f + Lap I[f]/(2H)"),
    'id74': dict(src='B (74), p. 11', expr={'fy': 1, 'faa': D - 1, 'lapI': -sp.Rational(1, 2)},
                 note="(a d_0 + a' d'_0) f = H (a+a')^2 y f' + (D-1) H a a' f - Lap I[f]/(2H)"),
    'id83': dict(src='B (83), p. 12',
                 expr="d_0 d'_0[(aa')^n f] = (aa')^n{ 1/2 (a+a')^2 [(D-1) y f' + y^2 f''] "
                      "+ 1/2 (a^2+a'^2)[Box f + H^2 y f'] + [n^2 - (D-1)(n - (D-2)/2)] H^2 a a' f "
                      "+ 1/2 [n - (D-2)/2] Lap I[f] - Lap f }   (no H^2 on the first term, as printed)",
                 note="checked in check_identities.py; not needed by the T21 derivation"),
    'id86': dict(src='B (86), p. 12', expr={'c': 2 * (D - 1)},
                 note="f Lap A = Lap I^2[f A''] + 2(D-1) H^2 a a' I[f' A']"),
    'id87': dict(src='B (87), p. 12',
                 expr="f d'_0 d'_0 A = d'_0 d'_0 I^2[f A''] + (d'_0 d'_0 y) I[F' A']  (F' read as f')"),
    'id85': dict(src='B (85), p. 12',
                 expr="f (A'' d_r y d'_s y + A' d_r d'_s y) = d_r d'_s I^2[f A''] + d_r d'_s y I[f' A']"),
    'id121': dict(src='B (121), p. 17',
                  expr="F d_a d'_r d'_s A = d_a d'_r d'_s I^3[F A'''] + (d_a d'_r d'_s y)(I[F'A'] + I^2[F'A'']) "
                       "+ (d_a y d'_r d'_s y + 2 d'_(r y d'_s) d_a y) I[F' A'']"),
    'ops90_100': dict(src='B (90)-(100), p. 12', expr={
        'alpha': "(aa')^(D/2+1) Box^2", 'beta1': "(aa')^(D/2+1) H^2 Box",
        'beta2': "(aa')^(D/2) (a^2+a'^2) H^2 Box", 'gamma1': "(aa')^(D/2+1) H^4",
        'gamma2': "(aa')^(D/2) (a^2+a'^2) H^4", 'gamma3': "(aa')^(D/2) (a+a')^2 H^4",
        'delta': "(aa')^(D/2-1) (a^2+a'^2) Lap Box", 'eps1': "(aa')^(D/2) H^2 Lap",
        'eps2': "(aa')^(D/2-1) (a^2+a'^2) H^2 Lap", 'eps3': "(aa')^(D/2-1) (a+a')^2 H^2 Lap",
        'zeta': "(aa')^(D/2-1) Lap^2"}),
    'pref130': dict(src='B (130), p. 18', expr=-sp.Symbol('kappa_t')**2,
                    note="-iM^2_3ptcross = -kappa~^2 Sum_ops op f_op  (prefactor as printed)"),
}

# ---------------------------------------------------------------------------------------------
# Sequential pass: inputs after the corrections ledger.  Only the overall prefactor of the cross
# part changes (T18-1: kappa~^2 -> kappa kappa~; T20-1: sign of (B 130) -> +).  No ledger entry
# changes (B 104) terms 3-6, (B 105), the identities or the operators, so the derived rows are
# unchanged:  assemble(CORRECTED_INPUTS) == assemble(INPUTS).
# ---------------------------------------------------------------------------------------------
import copy
CORRECTED_INPUTS = copy.deepcopy(INPUTS)
CORRECTED_INPUTS['c104']['pref'] = 'kappa kappa~ = (D-2) kappa^2/(8(D-1))   [T18-1]'
CORRECTED_INPUTS['pref130'] = dict(
    src='B (130) corrected by ledger T18-1 (magnitude) and T20-1 (sign)',
    expr=+sp.Symbol('kappa') * sp.Symbol('kappa_t'),
    note="-iM~^2_3ptcross(normal) = +kappa kappa~ Sum_ops op f_op")

if __name__ == '__main__':
    print('CORRECTED_INPUTS differ from INPUTS only in:',
          [k for k in INPUTS if INPUTS[k] != CORRECTED_INPUTS[k]])
    for k, v in INPUTS.items():
        print(k, '|', v['src'])
        print('    ', v['expr'])
        if 'note' in v:
            print('     note:', v['note'])
