"""printed_inputs.py -- printed inputs and printed targets of task T16, as sympy objects / functions.

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3, pp. 8, 11-13 (Eqs. (62)-(63), (73)-(74), (76)-(103))
and pp. 32-36 (Tables XI-XX), read from 200-400 dpi page renders.

INPUTS            equations the derivation may use (each with its source).
PRINTED_TARGETS   printed values the derivation is compared with; NEVER used as inputs.
                  Table rows are functions  row(P, F) -> PS  (P = propagator A, B or C, F = F(y);
                  power sums from powcalc), split as in the tables:
                    'A_CA'   : part of f_X(A) without a C_A^{-1} marker (multiplied by C_A in the header),
                    'A_unit' : the C_A^{-1}-marked part of f_X(A) (i.e. C_A * C_A^{-1} * entry = entry),
                    'B'      : f_X(B),
                    'C'      : f_X(C) (multiplied by +C_C in the printed headers).
VARIANTS          readings of entries that look like misprints (used only in the diagnosis).

Run `python3 printed_inputs.py` to list everything.
"""
import sympy as sp
from powcalc import PS, Y, d, I

D = sp.Symbol('D')
n0 = D / 2 - 1
h = sp.Rational(1, 2)
CA_sym, CC_sym = sp.symbols('C_A C_C')

INPUTS = {
    '(31)': 'y = aa\'H^2[Dx^2 - (|Deta| - i delta)^2]',
    '(55)': 'Box = -a^-2 d_0^2 - (D-2) H a^-1 d_0 + a^-2 Lap',
    '(56)': "d'_i = -d_i, Lap' = Lap, d^2 = -d_0^2 + Lap",
    '(58)': "i Delta_cf = (aa')^{D/2-1} F(y),  F = H^{D-2} Gamma(D/2-1) (4/y)^{D/2-1} / (4 pi)^{D/2}  "
            "(F proportional to y^{1-D/2}; the flat propagator)",
    '(59)': 'i Delta_{A,B,C} -> A(y), B(y), C(y) in the normal parts',
    '(62)': {1: -1, 2: CA_sym, 3: -1, 4: -1, 5: 1, 6: 1, 7: 1, 8: 1, 9: -CC_sym},
    '(62) structure': ['d_i d\'_i[A d_j d\'_j cf]', 'd_0 d\'_0[A d_0 d\'_0 cf]', 'd_i d\'_0[A d_i d\'_0 cf]',
                       'd_0 d\'_i[A d_0 d\'_i cf]', 'd_0 d\'_0[B d_i d\'_i cf]', 'd_i d\'_0[B d_0 d\'_i cf]',
                       'd_0 d\'_i[B d_i d\'_0 cf]', 'd_i d\'_i[B d_0 d\'_0 cf]', 'd_0 d\'_0[C d_0 d\'_0 cf]'],
    '(63)': {'C_A': (D - 1) / (D - 3), 'C_C': 2 * (D - 2) / (D - 3)},
    '(73)': "(a' d_0 + a d'_0) f(y) = -(D-1) H aa' f + Lap I[f] / (2H)          (= KW07 (I.86))",
    '(74)': "(a d_0 + a' d'_0) f(y) = H (a+a')^2 y f' + (D-1) H aa' f - Lap I[f] / (2H)   (= KW07 (I.88))",
    '(84)': 'I[f](y) = int^y dy\' f(y\')            (= KW07 (I.68))',
    '(85)': "f {A'' d_rho y d'_sigma y + A' d_rho d'_sigma y} = d_rho d'_sigma I^2[fA''] + d_rho d'_sigma y I[f'A']  (= KW07 (I.70))",
    '(90)-(100)': {'alpha': "(aa')^{D/2+1} Box^2", 'beta1': "(aa')^{D/2+1} H^2 Box",
                   'beta2': "(aa')^{D/2}(a^2+a'^2) H^2 Box", 'gamma1': "(aa')^{D/2+1} H^4",
                   'gamma2': "(aa')^{D/2}(a^2+a'^2) H^4", 'gamma3': "(aa')^{D/2}(a+a')^2 H^4 = 2 gamma1 + gamma2",
                   'delta': "(aa')^{D/2-1}(a^2+a'^2) Lap Box", 'eps1': "(aa')^{D/2} H^2 Lap",
                   'eps2': "(aa')^{D/2-1}(a^2+a'^2) H^2 Lap", 'eps3': "(aa')^{D/2-1}(a+a')^2 H^2 Lap = 2 eps1 + eps2",
                   'zeta': "(aa')^{D/2-1} Lap^2"},
}


# ------------------------------------------------------------------ printed targets
def _b(P, F):
    """Shorthand products."""
    return dict(PF=P * F, P1F=d(P) * F, PF1=P * d(F), PF2=P * d(F, 2), P1F1=d(P) * d(F))


def rows_A_CA(op, P, F, variant=()):
    """C_A-part of f_X(A) (and, by the printed C rows, f_X(C) with P = C)."""
    b = _b(P, F); PF, P1F, PF1, PF2, P1F1 = b['PF'], b['P1F'], b['PF1'], b['PF2'], b['P1F1']
    c44 = (D**2 - 4 * D + 4) / (4 if 'g1_quarter' in variant else 1)
    if op == 'alpha':
        return I(PF2, 2) * 2
    if op == 'beta2':
        return PF * (-n0 * D / 4) + I(P1F) * (n0 * h * (D - 1)) + I(P1F1) - I(P1F1, 2) * (h * (D - 1))
    if op == 'gamma1':
        return (PF * (-n0 * D / 2 * c44) + I(P1F) * (n0 * (D - 1) * c44)
                + I(P1F1) * ((n0**2 - 1) * (2 - Y) - 2 * (D - 1)) + I(P1F1, 2) * (n0 * (D - 1))
                + I(P1F1) * ((D - 1) * Y) - I(P1F1, 2) * ((D - 1) * sp.Rational(1, 4) * (D**2 - 4 * D + 4)))
    if op == 'gamma2':
        return (d(PF) * Y * (-n0 * D / 4) + P1F * Y * (n0 * (D - 1) * h)
                - (d(P1F1) * (4 * Y - Y**2) + P1F1 * (D * (2 - Y))) * Y * h
                + P1F1 * ((2 - Y) * h * Y) - I(P1F1) * ((D - 1) * Y))
    if op == 'gamma3':
        return ((d(PF) * ((D - 1) * Y) + d(PF, 2) * Y**2) * (-n0 * D / 4)
                + (P1F * ((D - 1) * Y) + d(P1F) * Y**2) * (n0 * (D - 1) * h)
                - P1F1 * (2 * Y)
                + (P1F1 * ((D - 1) * Y) + d(P1F1) * Y**2) * ((2 - Y) * h)
                - (I(P1F1) * ((D - 1) * Y) + P1F1 * Y**2) * ((D - 1) * h))
    if op == 'delta':
        return I(PF1, 2) * (n0 / 4) - I(PF2, 2) + I(P1F1, 3) * sp.Rational(1, 4)
    if op == 'eps1':
        e1d = (D / 2) if 'e1_half' in variant else (D / 4)
        return ((I(PF) * h - PF) * (-n0 * e1d)
                + I(PF1, 2) * (n0 * sp.Rational(1, 8) * (D**2 - 4 * D + 4))
                + (I(P1F, 2) * h - I(P1F)) * (n0 * (D - 1))
                + I(P1F1, 3) * ((n0**2 - 1 - n0) * h) - I(P1F1 * Y, 2) * h + I(P1F1, 2) * 2
                + (I(P1F1) * (-2) + I(d(P1F1) * Y, 2))
                - (I(P1F1, 3) * h - I(P1F1, 2)) * (D - 1))
    if op == 'eps2':
        return I(PF1) * Y * (n0 / 4) + I(PF1, 2) * sp.Rational(1, 4)
    if op == 'eps3':
        last = P1F1 if 'e3_y2' in variant else I(P1F1)
        first = I(P1F1, 2) if 'e3_I2' in variant else I(P1F1)   # broken glyph 'I^[' in Table XIX f_eps3(A)
        return ((I(PF1) * ((D - 1) * Y) * h + PF1 * Y**2 * h) * (n0 * h)
                + (first * ((D - 1) * Y) * h + last * Y**2 * h) * h)
    if op == 'zeta':
        return ((I(PF1, 3) * h - I(PF1, 2)) * (n0 * h) + I(PF2, 2) - I(P1F1, 3) * h + I(PF1, 2) * (n0 * h))
    return PS()


def rows_A_unit(op, P, F, variant=()):
    """C_A^{-1}-marked part of f_X(A)."""
    b = _b(P, F); PF1, PF2, P1F1 = b['PF1'], b['PF2'], b['P1F1']
    if op == 'delta':
        return I(PF2, 2)
    if op == 'eps1':
        return I(P1F1) * (-2 * (D - 1)) - (I(PF1) * (n0 * (D - 1)) + I(P1F1, 2) * (D - 1))
    if op == 'eps2':
        return -(I(PF1) * n0 + I(P1F1, 2)) * (D / 2)
    if op == 'eps3':
        return -(PF1 * (n0 * Y) + I(P1F1) * Y)
    if op == 'zeta':
        return -I(PF2, 2) + (I(PF2, 2) * (-2) + I(P1F1, 3) * h)
    return PS()


def rows_B(op, P, F, variant=()):
    """f_X(B)."""
    b = _b(P, F); PF, PF1, PF2, P1F1 = b['PF'], b['PF1'], b['PF2'], b['P1F1']
    if op == 'beta2':
        return I(P1F1) * (-(D - 1))
    if op == 'gamma1':
        fac = sp.Rational(1, 2) if 'g1B_half' in variant else sp.Rational(1, 4)
        return I(P1F1) * (-(D - 1) * fac * (D**2 - 4 * D + 4))
    if op == 'gamma2':
        return P1F1 * (-(D - 1) * Y)
    if op == 'gamma3':
        return (P1F1 * ((D - 1) * Y) + d(P1F1) * Y**2) * (-(D - 1))
    if op == 'delta':
        return I(PF2, 2) * (-h) - I(PF2, 2)
    if op == 'eps1':
        return (I(PF2, 2) * (-n0**2) - (I(P1F1, 2) * h - I(P1F1)) * (2 * (D - 1)) + I(PF1) * n0
                + I(P1F1, 2) * (D / 2) - PF * n0**2 + I(P1F1) * (2 * (D - 1)))
    if op == 'eps2':
        last = PF1 if 'e2B_yBF1' in variant else PF
        return (I(PF2) * Y * (-h) - (I(PF1) + I(PF2 * Y)) + I(P1F1, 2) * (D / 2)
                - (PF2 * (4 * Y - Y**2) + PF1 * (D * (2 - Y))) * h - last * Y * h)
    if op == 'eps3':
        return (-(I(PF2) * ((D - 1) * Y) + PF2 * Y**2) * h - (I(PF1) + I(PF2 * Y)) * n0
                - PF1 * Y - PF2 * Y**2 + I(P1F1) * Y - (PF1 * ((D - 1) * Y) + PF2 * Y**2) * h)
    if op == 'zeta':
        return I(PF2, 2) - I(PF1, 2) * (n0 * h) + (I(PF2, 2) * 2 - I(P1F1, 3) * h) + I(PF2, 2)
    return PS()


def rows_C(op, P, F, variant=()):
    """f_X(C): printed identical to the C_A part of f_X(A) with A -> C (Table XIX prints A, B-letters: see notes)."""
    return rows_A_CA(op, P, F, variant)


OPS_TABLES = ['alpha', 'beta2', 'gamma1', 'gamma2', 'gamma3', 'delta', 'eps1', 'eps2', 'eps3', 'zeta']
TABLE_OF = dict(zip(OPS_TABLES, ['XI', 'XII', 'XIII', 'XIV', 'XV', 'XVI', 'XVII', 'XVIII', 'XIX', 'XX']))

PRINTED_TARGETS = {
    'headers': {op: ('C_A f(A) + f(B) + C_C f(C)' if op != 'alpha' else 'C_A f(A) + C_C f(C)') for op in OPS_TABLES},
    'header_note': 'Table XII header prints "f_{beta2(A)}" for the B term; Table XIX prints A in the C row.',
    'rows': {'A_CA': rows_A_CA, 'A_unit': rows_A_unit, 'B': rows_B, 'C': rows_C},
    '(101)': "-d_i d'_i[iD_A d_i d'_i iD_cf] = -(zeta I^2[AF''] + 2(D-1) eps1 I[A'F'])",
    '(102)': {'eps3': h * sp.Symbol('[(D-1)yI[BF\'\']+y^2[BF\'\']]'), 'note': 'printed gamma2 y[B\'F\']\' (prime)'},
    '(103)': '-iM^2_3ptK = -kappa^2 {alpha f_alpha + beta2 f_beta2 + gamma1..3 + delta + eps1..3 + zeta}',
    '(83)': "d_0 d'_0[(aa')^n f] = (aa')^n{1/2 (a+a')^2 [(D-1)yf' + y^2 f''] + 1/2 (a^2+a'^2)[Box f + H^2 y f'] "
            "+ [n^2 - (D-1)(n - (D-2)/2)] H^2 aa' f + 1/2 [n - (D-2)/2] Lap I[f] - Lap f}   (no H^2 on the first term)",
    '(87)': "f d'_0 d'_0 A = d'_0 d'_0 I^2[fA''] + (d'_0 d'_0 y) I[F'A']   (F' printed)",
    '(80) 3rd term': "+d'_i d_0[(aa')^{D/2-1}(D/2-1) H a' B d'_i F]",
    '(82) lhs': "+kappa^2 C_C d_0 d'_0[iD_C d_0 d'_0 iD_cf] = -kappa^2 C_C {...}",
}

VARIANTS = {
    'g1_quarter': 'Table XIII f_gamma1(A),(C): (D^2-4D+4) -> (D^2-4D+4)/4 in the [AF] and I[A\'F] entries',
    'e1_half': 'Table XVII f_eps1(A),(C): -(D/2-1)(D/4)(I[AF]/2 - [AF]) -> -(D/2-1)(D/2)(...)',
    'e3_y2': 'Table XIX f_eps3(A),(C): y^2 I[A\'F\'] -> y^2 [A\'F\']',
    'e3_I2': 'Table XIX f_eps3(A): broken glyph in (1/2)(D-1) y I^[A\'F\'] read as I^2[A\'F\'] (sequential pass; the C row prints I)',
    'g1B_half': 'Table XIII f_gamma1(B): (1/4) -> (1/2)  (as in (102))',
    'e2B_yBF1': 'Table XVIII f_eps2(B): -(1/2) y[BF] -> -(1/2) y[BF\']',
}

if __name__ == '__main__':
    print('INPUTS:')
    for k, v in INPUTS.items():
        print(' ', k, ':', v)
    print('PRINTED TARGETS (non-row items):')
    for k, v in PRINTED_TARGETS.items():
        if k != 'rows':
            print(' ', k, ':', v)
    q = sp.Symbol('q')
    P, F = PS.mono(q), PS.mono(1 - D / 2)
    print('Rows (A = y^q, F = y^(1-D/2)), number of power terms per row:')
    for op in OPS_TABLES:
        print(f'  Table {TABLE_OF[op]:5s} {op:7s}',
              {k: len(f(op, P, F).simplified()) for k, f in PRINTED_TARGETS['rows'].items()})
    print('VARIANTS:')
    for k, v in VARIANTS.items():
        print(' ', k, ':', v)
