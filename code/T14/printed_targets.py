"""printed_targets.py -- the printed TARGETS of task T14 (used only for comparison, never as input).

Purpose
    Transcriptions (from page renders, Paper B arXiv:1704.05880v3 p.4, 8, 9; Paper A arXiv:1409.7753v2 p.5)
    of the targets of T14, in the P/Q bookkeeping used by the check scripts:
      P, P' = outer derivatives at x, x' (act on everything at their vertex),
      Q, Q' = inner derivatives (act on i Delta_cf only).
    Components are lower-index (P_0 = d_0); spatial dot products are written explicitly.

Targets
    A (30) p.5   -iM^2_3ptK = < i dS_K3c/dphi(x) i dS_K3c/dphi(x') + (c,d) + (d,c) + (d,d) >_0
    B (22) p.4   kappa^2 { 1/2 d_a d'^n [X^{ab}_r^r d_b d'_n iDcf] - d_a d'_r [X^{ab rs} d_b d'_s iDcf]
                           - 1/4 d^m d'^n [X^a_a^r_r d_m d'_n iDcf] + 1/2 d^m d'_r [X^a_a^{rs} d_m d'_s iDcf] }
    B (61) p.8   prototype of a logarithm term: kappa^2 d_i d'_i [ iD_A d_i d'_i iDcf ]
    B (62) p.8   nine terms (see NINE_TERMS_62)
    B (63) p.8   C_A = (D-1)/(D-3), C_C = 2(D-2)/(D-3)
    B (64) p.9   -i k^2 k' Pc C_A { H^2 a^{D/2} Box + (D-2)[H^3 a^{D/2-1} d_0 - (3D-8)/4 H^4 a^{D/2}] - H^2 lap } delta^D + O(D-4)
    B (65) p.9   i k^2 H^2/(4pi)^2 lap delta^4 + O(D-4)
    B (66) p.9   i k^2 H^2/(4pi)^2 { -4 H^2 a^2 Box - 8 H a d_0 + 8 H^2 a^2 + 4 lap } delta^4 + O(D-4)
    B (67) p.9   -i k^2 k' { [Pc C_A + 2] H^2 a^{D/2} Box + [Pc C_A (D-2) + 4] H^3 a^{D/2-1} d_0
                            - [Pc C_A (D-2)(3D-8)/4 + 4] H^4 a^{D/2} - [Pc C_A + 5/2] H^2 lap } delta^D + O(D-4)
    with k' = H^{D-4} Gamma(D-1)/((4 pi)^{D/2} Gamma(D/2)) and Pc = pi cot(pi D/2).

Representation of the local targets
    Each local target is a dict  {basis element: coefficient}  in units of  -i kappa^2 k'  (exact
    D-dependence as printed); basis elements are strings with the power of a kept symbolic:
      'H2 a^p Box', 'H3 a^p d0', 'H4 a^p', 'H2 lap'   with the printed powers p (D/2, D/2-1, 2, 1, ...).

Runtime
    < 1 s.
"""
import sympy as sp
from printed_inputs import D, H, kappa, Pc

CA = (D - 1)/(D - 3)
CC = 2*(D - 2)/(D - 3)

# (22): list of (coefficient/kappa^2, contraction type, outer pair, inner pair) in the printed order
TERMS_22 = [
    (sp.Rational(1, 2), 'X^{ab}^r_r', ('a', 'n'), ('b', 'n')),
    (sp.Integer(-1), 'X^{ab rs}', ('a', 'r'), ('b', 's')),
    (sp.Rational(-1, 4), 'X^a_a^r_r', ('m', 'n'), ('m', 'n')),
    (sp.Rational(1, 2), 'X^a_a^{rs}', ('m', 'r'), ('m', 's')),
]

# (62): nine terms as monomials in the lower-index components; dA, dB, dC label the propagator in the outer bracket.
# b = P.P' (spatial), c = Q.Q', d = P.Q', e = Q.P', a = P.Q, ap = P'.Q'
NINE_TERMS_62 = [
    ('-d_i d\'_i[iDA d_i d\'_i iDcf]', -1, 'dA', 'b*c'),
    ('+C_A d_0 d\'_0[iDA d_0 d\'_0 iDcf]', CA, 'dA', 'p0*q0*pp0*qp0'),
    ('-d_i d\'_0[iDA d_i d\'_0 iDcf]', -1, 'dA', 'a*pp0*qp0'),
    ('-d_0 d\'_i[iDA d_0 d\'_i iDcf]', -1, 'dA', 'p0*q0*ap'),
    ('+d_0 d\'_0[iDB d_i d\'_i iDcf]', 1, 'dB', 'p0*pp0*c'),
    ('+d_i d\'_0[iDB d_0 d\'_i iDcf]', 1, 'dB', 'pp0*q0*d'),
    ('+d_0 d\'_i[iDB d_i d\'_0 iDcf]', 1, 'dB', 'p0*qp0*e'),
    ('+d_i d\'_i[iDB d_0 d\'_0 iDcf]', 1, 'dB', 'b*q0*qp0'),
    ('-C_C d_0 d\'_0[iDC d_0 d\'_0 iDcf]', -CC, 'dC', 'p0*q0*pp0*qp0'),
]
CA_63, CC_63 = CA, CC

# local targets in units of  -i kappa^2 k'  ;  keys: (operator, power of a)
P64 = {('H2 Box', D/2): Pc*CA,
       ('H3 d0', D/2 - 1): Pc*CA*(D - 2),
       ('H4', D/2): -Pc*CA*(D - 2)*(3*D - 8)/4,
       ('H2 lap', 0): -Pc*CA}
# (65): i k^2 H^2/(4pi)^2 lap = -i k^2 k' * (-(1/2)) H^2 lap at D=4  [H^2/(4pi)^2 = k' H^2/2 at D=4]
P65 = {('H2 lap', 0): sp.Rational(-1, 2)}
# (66) as printed: i k^2 (H^2/(4pi)^2){-4 H^2 a^2 Box - 8 H a d0 + 8 H^2 a^2 + 4 lap}; in units -i k^2 k' (D=4):
#   the first term carries an extra H^2 (dimensionally inconsistent); read as -4 a^2 Box it gives coefficient 2.
P66 = {('H2 Box', 2): sp.Integer(2),      # reading -4 a^2 Box (the printed -4 H^2 a^2 Box has dimension 2 too high)
       ('H3 d0', 1): sp.Integer(4),
       ('H4', 2): sp.Integer(-4),
       ('H2 lap', 0): sp.Integer(-2)}
P67 = {('H2 Box', D/2): Pc*CA + 2,
       ('H3 d0', D/2 - 1): Pc*CA*(D - 2) + 4,
       ('H4', D/2): -(Pc*CA*(D - 2)*(3*D - 8)/4 + 4),
       ('H2 lap', 0): -(Pc*CA + sp.Rational(5, 2))}

# (61): prototype, coefficient +1 in front of kappa^2 d_i d'_i [iDA d_i d'_i iDcf]
P61_coeff = sp.Integer(1)

if __name__ == '__main__':
    print('T14 printed targets (for comparison only)')
    print('  (22) terms:', TERMS_22)
    print('  (62) nine terms:')
    for t in NINE_TERMS_62:
        print('     ', t)
    print('  (63) C_A =', CA_63, ', C_C =', CC_63)
    for name, dct in (('(64)', P64), ('(65)', P65), ('(66)', P66), ('(67)', P67)):
        print(f'  {name} in units of -i kappa^2 k\':')
        for kk, vv in dct.items():
            print(f'      {kk[0]:7s} a^({kk[1]}) : {vv}')
