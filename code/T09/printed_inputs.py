"""printed_inputs.py -- the printed INPUTS used by task T09, as SymPy objects with their source.

Task T09: localization identities for non-integrable powers, Paper A (arXiv:1409.7753v2) Eqs. (105)-(116)
and Paper B (arXiv:1704.05880v3) Eqs. (138)-(150).

Only inputs are stored here (never the targets).  The dictionary INPUTS is what derived.assemble() takes;
to propagate a correction of an input, copy INPUTS, change the entry and call assemble() again.

Entries
-------
box   : coefficients of the de Sitter d'Alembertian, Paper A (62) = Paper B (55):
        Box = c_tt a^-2 d_0^2 + c_t H a^-1 d_0 + c_lap a^-2 Lap,
        printed: c_tt = -1, c_t = -(D-2), c_lap = 1.
dota  : d_0 a = H a^dota_pow (Paper A conventions, a = -1/(H eta)); printed: dota_pow = 2.
y     : y = a a' H^2 [ |dx|^2 - (eta-eta')^2 ]   (Paper A (33) = Paper B (31); i delta dropped for x != x').
NF, pF: CC propagator of the un-rescaled field, Paper A (34): i Delta_cf = NF (4/y)^pF with
        NF = H^(D-2) Gamma(D/2-1)/(4 pi)^(D/2), pF = D/2 - 1  (= KW07 (I.26); renamed F(y) in A (63)).
xiR   : conformal coupling times background curvature, xi R = (D-2)/(4(D-1)) * D(D-1) H^2 = D(D-2)H^2/4
        (Paper A (3), conventions); used only to cross-check that F(y) solves (Box - xi R) F = i delta/sqrt(-g).
src_rhs: the propagator equation (Box - xi R) i Delta_cf = src_rhs * delta^D/sqrt(-g), src_rhs = i
        (standard normalization of a Feynman propagator, the convention of KW07 (I.147) / A (27),(63)).
KW153 : prior-verified KW07 (I.153) nonlocal part in (4/y) units, used only as a cross-check of the
        (4/y)^(D-1) step (prior audit, Ch. 8 Task 16, finding D18):
        -1/2 B^2 Lg + B (2 Lg - Z/2) - 2 Lg + Z  with B = Box/H^2, Lg = (4/y) ln(y/4), Z = 4/y.
"""
import sympy as sp

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
B, Lg, Z = sp.symbols('B Lg Z')   # B = Box/H^2 (formal, acts on Lg, Z);  Lg = (4/y) ln(y/4);  Z = 4/y

INPUTS = {
    'box': {'c_tt': sp.Integer(-1), 'c_t': -(D - 2), 'c_lap': sp.Integer(1)},
    'dota_pow': sp.Integer(2),
    'NF': H**(D - 2)*sp.gamma(D/2 - 1)/(4*sp.pi)**(D/2),
    'pF': D/2 - 1,
    'xiR': D*(D - 2)*H**2/4,
    'src_rhs': sp.I,
}

SOURCES = {
    'box': 'Paper A (62), p. 8; Paper B (55), p. 7',
    'dota_pow': 'Paper A text after (4): a = -1/(H eta), d_0 a = H a^2',
    'NF': 'Paper A (34) (= KW07 (I.26)); Paper A (63) F(y)',
    'pF': 'Paper A (34)',
    'xiR': 'Paper A (3): xi = (D-2)/(4(D-1)), R = D(D-1)H^2',
    'src_rhs': 'propagator normalization, KW07 (I.147) / Paper A (27),(63)',
}

# Sequential pass: status of the corrections ledger (T01, T02) with respect to these inputs.
# No ledger entry changes any entry of INPUTS, so the corrected inputs equal the printed ones.
#   T02-2 (meaning of 'i Delta_cf'): T09 uses i Delta_cf = F(y) of A (34), the physical-frame CC
#     propagator, which satisfies [D_A - xi R a^D] F = i delta^D, i.e. (Box - xi R) F = i delta^D/a^D
#     (T02 corrected output (3)).  This is exactly 'src_rhs' below.  With the rescaled-frame meaning
#     (aa')^(D/2-1) F of A (63) = B (32) the delta coefficient of A (105) would not follow.
#   T01-2a/T01-2c (missing sqrt(-g) on -R phi/6 in A (2); frame of M^2): not inputs of T09.
#   T02-1 (B (29) background printed flat): T09 uses the de Sitter Box of A (62) = B (55), unaffected.
LEDGER_STATUS = {
    'T02-2': 'consistent: i Delta_cf = F(y) (A (34)); src_rhs = i with sqrt(-g) = a^D',
    'other entries': 'do not touch the T09 inputs',
}
CORRECTED_INPUTS = dict(INPUTS)   # identical to the printed inputs

KW153 = -sp.Rational(1, 2)*B**2*Lg + B*(2*Lg - Z/2) - 2*Lg + Z   # prior verified, (4/y) units

if __name__ == '__main__':
    for k, v in INPUTS.items():
        print(f'{k:9s} = {v}    [{SOURCES[k]}]')
    print('ledger status:', LEDGER_STATUS)
    print('CORRECTED_INPUTS == INPUTS:', CORRECTED_INPUTS == INPUTS)
    print('KW153     =', KW153, '   [KW07 (I.153), prior audit Ch. 8 Task 16]')
