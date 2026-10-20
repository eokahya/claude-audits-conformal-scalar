"""printed_inputs.py -- the printed INPUTS used by task T10, as SymPy objects with their source.

Task T10: counterterms for the rescaled conformally coupled (CC) scalar and the allowed local
structures (Paper A = arXiv:1409.7753v2, Paper B = arXiv:1704.05880v3, Paper C = arXiv:1708.01831v3).

Only inputs are stored here.  The dictionary INPUTS is what derived.assemble() takes; to propagate a
correction of an input, copy INPUTS, change the entry and call assemble() again.

Entries of INPUTS
-----------------
box          coefficients of the de Sitter d'Alembertian, Paper A (62) = Paper B (55) (= KW07 (I.90)):
             Box = c_tt a^-2 d_0^2 + c_t H a^-1 d_0 + c_lap a^-2 Lap;  printed c_tt=-1, c_t=-(D-2), c_lap=1.
sqrtg_pow    sqrt(-g^) = a^sqrtg_pow, from g^_{mu nu} = a^2 eta_{mu nu}, Paper A (4),(31):  D.
ginv_pow     g^{mu nu} = a^ginv_pow eta^{mu nu}:  -2.
rescale_pow  phi~ = a^rescale_pow varphi, from Paper A (7) with Omega = a and (16) (exact D):  D/2 - 1.
xi           conformal coupling, Paper A (3): -(D-2)/(8(D-1)) phi^2 R sqrt(-g) = -(1/2) xi phi^2 R sqrt(-g):
             xi = (D-2)/(4(D-1)).
Rhat         background Ricci scalar, Paper A (31): D(D-1)H^2.
Ric_coeff    background Ricci tensor R^_{mu nu} = Ric_coeff g^_{mu nu}, Paper A text before (93): (D-1)H^2.
vertex_rule  coefficient of delta^2 S/delta phi~ delta phi~' in -iM~^2, from the definition Paper A (14)
             (= Paper B (13), second line), with phi = phi~ the RESCALED field (A (16)):
             -iM~^2_4pt = < i delta^2 S/delta phi~(x) delta phi~(x') >_0  ->  i.   (Fig. 1 of A adds the
             counterterm diagram with '+'.)
eq2_sign     sign with which int M~^2 phi~ enters delta Gamma~/delta phi~ in the effective field equation.
             Printed A (2) (= B (1)) is the physical-frame form and lacks sqrt(-g) on the R phi term (ledger T01-2a);
             its kernel is M^2 = (aa')^(D/2-1) M~^2 (ledger T01-2c).  Corrected input: the rescaled-frame equation
             C (9) = T01 corrected output (4): d^2 phi~ - int d^Dx' M~^2 phi~' = 0, i.e. Gamma~ = S~ - 1/2 phi~ M~^2 phi~
             ->  -1 (same value as read from the printed A (2)).

Printed counterterm Lagrangians (inputs of the literal second variations; their exact-D form is
itself a T10 target, so they are kept apart in PRINTED_LAGRANGIANS):
  A (93) = B (131) = C (10) first three terms, A (102) = B (135) (with c4 restored, as in C (10)).
  P1 = 1/2 a^2 (Box pt)^2,  P2 = -1/2 H^2 eta^{mu nu} d_mu pt d_nu pt,  P3 = 1/2 H^4 a^2 pt^2,
  P4 = -1/2 H^2 grad pt . grad pt,   with  Delta L = kappa^2 sum_i c_i P_i.
  'pt' is the rescaled field phi~; in the rescaled frame indices are moved with eta (Paper A (16)).

Prior verified work reused (cited, not re-derived): KW07 (I.126)-(I.145) as audited in
claude-audits-quantum-gravity, Ch. 7 Tasks 14-15 (D17, C14); scripts check_126_135.py and
check_136_145.py.  Used here: the residual symmetries of the gauge (35) (translations, rotations,
dilatation; spatial special conformal transformations broken), the form
L_ct = kappa^2 a^D Q(a^-1 d_0, a^-1 d_i, H)[varphi, varphi] of an admissible counterterm, the
shift-symmetric basis B1..B5 and the flat-space-limit argument.  KW_BASIS stores B1..B5.
"""
import sympy as sp

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)

INPUTS = {
    'box': {'c_tt': sp.Integer(-1), 'c_t': -(D - 2), 'c_lap': sp.Integer(1)},
    'sqrtg_pow': D,
    'ginv_pow': sp.Integer(-2),
    'rescale_pow': D/2 - 1,
    'xi': (D - 2)/(4*(D - 1)),
    'Rhat': D*(D - 1)*H**2,
    'Ric_coeff': (D - 1)*H**2,
    'vertex_rule': sp.I,
    'eq2_sign': sp.Integer(-1),
}

SOURCES = {
    'box': 'Paper A (62), p. 9; Paper B (55)',
    'sqrtg_pow': 'Paper A (4), (31): g^ = a^2 eta',
    'ginv_pow': 'Paper A (4), (31)',
    'rescale_pow': 'Paper A (7) with Omega = a, (16); Paper C (7)',
    'xi': 'Paper A (3)',
    'Rhat': 'Paper A (31)',
    'Ric_coeff': 'Paper A, text before (93)',
    'vertex_rule': 'Paper A (14); Paper B (13)',
    'eq2_sign': 'Paper A (2); Paper B (1); Paper C (9)',
}

# printed counterterm Lagrangians, as functions of (box, a, field) -- see the docstring
def PRINTED_LAGRANGIANS(box, a, pt, d0, lap, flat_grad_sq, spatial_grad_sq):
    half = sp.Rational(1, 2)
    return {
        'P1': half*a**2*box(pt)**2,                 # A (93) Delta L1 / (c1 kappa^2)
        'P2': -half*H**2*flat_grad_sq(pt),          # A (93) Delta L2 / (c2 kappa^2)
        'P3': half*H**4*a**2*pt**2,                 # A (93) Delta L3 / (c3 kappa^2)
        'P4': -half*H**2*spatial_grad_sq(pt),       # A (102) Delta L4 / (c4 kappa^2), c4 restored as in C (10)
    }

LAGRANGIAN_SOURCES = {
    'P1': 'Paper A (93); Paper B (131); Paper C (10)',
    'P2': 'Paper A (93); Paper B (131); Paper C (10)',
    'P3': 'Paper A (93); Paper B (131); Paper C (10)',
    'P4': 'Paper A (102) and Paper B (135) (printed without c4); Paper C (10) (with c4)',
}

# KW07 shift-symmetric basis (prior audit, Ch. 7 Task 15), physical field varphi:
#   B1 = a^D (Box varphi)^2, B2 = H^2 a^(D-2) eta^{mu nu} d varphi d varphi, B3 = a^(D-2) Box varphi Lap varphi,
#   B4 = a^(D-4) (Lap varphi)^2, B5 = H^2 a^(D-2) grad varphi . grad varphi
def KW_BASIS(box, a, ph, Dv, d0, lap, flat_grad_sq, spatial_grad_sq):
    return {
        'B1': a**Dv*box(ph)**2,
        'B2': H**2*a**(Dv - 2)*flat_grad_sq(ph),
        'B3': a**(Dv - 2)*box(ph)*lap(ph),
        'B4': a**(Dv - 4)*lap(ph)**2,
        'B5': H**2*a**(Dv - 2)*spatial_grad_sq(ph),
    }


# ---------------------------------------------------------------- sequential pass: ledger status of every input
# Ledger entries handed in (T01, T02, T09) that touch a T10 input, and what they change.  No entry changes the
# VALUE of any input, so CORRECTED_INPUTS == INPUTS; the frame statements change only the reading of
# 'vertex_rule' and 'eq2_sign' (both refer to the rescaled field phi~ and to M~^2).
LEDGER_STATUS = {
    'box': 'confirmed by T02 corrected output (3): Box = -a^-2 d0^2 - (D-2)H a^-1 d0 + a^-2 Lap; no ledger entry',
    'sqrtg_pow': 'no ledger entry (T02-1 concerns B (29), which T10 does not use; A (31) is correct)',
    'ginv_pow': 'no ledger entry',
    'rescale_pow': 'no ledger entry; T01 (5), T02 (3) use the exact a^(D/2-1) (the D = 4 form "a" before A (93) is notation)',
    'xi': 'no ledger entry; T02 (3): a^D (Box - xi R)(a^(1-D/2) phi~) = a^(D/2-1) d^2 phi~',
    'Rhat': 'no ledger entry',
    'Ric_coeff': 'no ledger entry',
    'vertex_rule': 'T01-2c (frame): the definition A (13)-(14) is for phi~ and M~^2 (rescaled frame); value i unchanged',
    'eq2_sign': 'T01-2a (A (2) lacks sqrt(-g) on R phi) and T01-2c (frame): use C (9) / T01 (4) in the rescaled '
                'frame; value -1 unchanged',
}
CORRECTED_INPUTS = dict(INPUTS)          # identical values (see LEDGER_STATUS)
CORRECTED_SOURCES = dict(SOURCES)
CORRECTED_SOURCES['vertex_rule'] = 'Paper A (13)-(14), (16), Fig. 1; T01 corrected output (4) (rescaled frame)'
CORRECTED_SOURCES['eq2_sign'] = 'Paper C (9); T01 corrected output (4) (Gamma~ = S~ - 1/2 phi~ M~^2 phi~)'
# Ledger entries that touch only the consequence checks (not the T10 targets):
#   T09-1 (A (114) local part Box^2/H^4) and T09-2 (nonlocal part of (114)/(147)): not used by T10;
#   T09 corrected output (3): A (115)-(116) = B (148)-(149) confirmed (used in check_03/check_10 as a comparison only);
#   T09 corrected output (5): A (119) last two terms wrong -- agrees with the T10 image (check_07, check_10).


if __name__ == '__main__':
    for k, v in INPUTS.items():
        print('%-12s = %-40s [%s]' % (k, v, SOURCES[k]))
    print()
    for k, v in LAGRANGIAN_SOURCES.items():
        print('%-3s printed Lagrangian: %s' % (k, v))
    print('KW07 basis B1..B5: prior audit Ch. 7 Task 15 (check_136_145.py)')
    print()
    print('sequential pass -- ledger status of each input (CORRECTED_INPUTS == INPUTS: %s):'
          % (CORRECTED_INPUTS == INPUTS))
    for k, v in LEDGER_STATUS.items():
        print('  %-12s %s' % (k, v))
