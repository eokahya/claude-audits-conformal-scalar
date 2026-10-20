"""corrected_inputs.py -- T29 (sequential pass): the CORRECTED inputs of T29, i.e. the corrected outputs of earlier
tasks that enter Paper C (26)-(27), (43) and (44).  Nothing here is derived in T29; every item is transcribed from the
stored corrected output of its owner task.  check_09_transcription.py re-reads those stored outputs (read only) and
confirms the transcriptions.

Format: the same dictionary format as printed_inputs.INPUTS, so that derived.assemble() takes either.

What changes relative to printed_inputs.INPUTS (all in the local part of C (43) = C (11), D = 4):
  * Delta c part of the renormalized self-mass (T10 (2), (5); T27-4; T28 corrected outputs (6)):
        i kappa^2 a^2 [ Dc1 (Box^2 + 2 H^2 Box + 4 (H/a) d0 Box) + Dc2 (H^2 Box + 2 (H^3/a) d0)
                        + Dc3 H^4 + Dc4 (H^2/a^2) Lap ] delta^4 .
    The literal flat-measure vertices are V[P1] = S1 + (D-2) S2 + 2(D-2) S5 and V[P2] = S2 + (D-2) S6 = H^2 d^2
    (T10-3, T10-4); the printed C (43) lacks 2 Dc1 H^2 Box (relabelling of Dc2, T27-4) and 2 Dc2 (H^3/a) d0 (T10-4).
  * Finite local terms of C (43) (T28 corrected outputs (6), 'finite_local_bracket_corrected'):
        the 9/40 (H^3/a) d0 term does not exist                                    [T11-4]
        every ln(aa') coefficient is 0 at D = 4                                    [T13-7b, T15-3, T15 (5), T23-4, T27 (3)]
        the 4-point constant 2 H^4 / (4 pi)^2 is correct (definition sign)         [T03 (2), T03-5]
  * Hidden local terms (not in C (43); variants only):
        Paper A's L_hidden (distributional content of the corrected A Table IV) lies in span{V[P2], S3, S4}, finite,
        values open (G09)                                                          [T11 (6), T12 (4)]
        R2 bookkeeping of the cross part leaves finite non-counterterm terms d7 Lap Box + d9 H a^-1 Lap d0, with
        d7 = 25/216, d9 = 25/54 (units 1/(4 pi)^2 at D = 4), compensated by the R2 Table X; absent in the R3 /
        canonical bookkeeping that T28 uses for (43')                              [T25 (3), (5)]
  * Nonlocal part (Tables I'-III'): not an input of T29 (owners T30-T32).  T08-1/T12: Table I' = 0.
  * Unchanged printed inputs: C (2), (8), (9) (rescaled frame, T01 (1), (4)), (12), (13), B (32), the KW08 SK rule
    (prior Ch. 9, E5), eta_i = -1/H.  The sign convention of C (9) is the definition sign (T01 (4)); the
    renormalized local terms are in the definition sign with the counterterm vertices ADDED (T10 (1), T27 (5)).

Structures (inside  i kappa^2 a^2 ( ... ) delta^4,  Paper C notation; T10 names in brackets):
    'box2'  Box^2            [S1]      'H2box'  H^2 Box        [S2]      'H4'   H^4               [S3]
    'lap'   (H^2/a^2) Lap    [S4]      'd0box'  (H/a) d0 Box   [S5]      'd0'   (H^3/a) d0        [S6]
    'lapbox' a^-2 Lap Box    [S7]      'Hlapd0' (H/a^3) Lap d0 [S9]
Run:  python3 corrected_inputs.py   (< 1 s; prints the dictionaries)
"""
import sympy as sp
from printed_inputs import INPUTS, H, k, eps, Dc1, Dc2, Dc3, Dc4

# A's hidden local terms (values open, G09): coefficients of V[P2], S3, S4 in units 1/(4 pi)^2 (symbols)
h2, h3, h4 = sp.symbols('h2 h3 h4', real=True)

# R2-bookkeeping finite non-counterterm terms of the cross part (T25 (3)), units 1/(4 pi)^2 = eps at D = 4
D7_R2 = sp.Rational(25, 216)
D9_R2 = sp.Rational(25, 54)

# T03 (2): -iM~^2_4pt = 2 i kappa^2 H^4 a^2/(16 pi^2) delta^4  (definition sign, correct)
FOUR_POINT_H4 = sp.Integer(2)


def _base():
    ci = dict(INPUTS)
    ci['local_A'] = {
        'box2': Dc1,                         # V[P1] at D = 4: Box^2 + 2 H^2 Box + 4 (H/a) d0 Box   [T10 (2)]
        'H2box': Dc2 + 2*Dc1,                # S2: Dc2 (V[P2]) + 2 Dc1 (V[P1])                        [T27-4]
        'H4': Dc3 + FOUR_POINT_H4*eps,       # S3: Dc3 + 4-point constant                              [T03]
        'lap': Dc4,                          # S4
        'd0box': 4*Dc1,                      # S5: 2(D-2) Dc1 -> 4 Dc1
        'd0': 2*Dc2,                         # S6: (D-2) Dc2 -> 2 Dc2 (no 9/40 term)                 [T10-4, T11-4]
    }
    ci['local_B'] = {}                       # no ln(aa') terms                                          [T13-7b, T15-3, T23-4]
    return ci


CORRECTED_INPUTS = _base()

VARIANTS = {}
VARIANTS['corrected'] = CORRECTED_INPUTS

v = _base(); v['c_override'] = 3
VARIANTS['corrected_printed_operator'] = v           # the printed operator of C (27) with the corrected source

v = _base(); v['local_A'] = dict(v['local_A'])
v['local_A']['lapbox'] = D7_R2*eps
v['local_A']['Hlapd0'] = D9_R2*eps
VARIANTS['corrected_R2_bookkeeping'] = v             # R2 bookkeeping of the cross part (T25 (3))

v = _base(); v['local_A'] = dict(v['local_A'])
v['local_A']['H2box'] = v['local_A']['H2box'] + h2*eps          # V[P2] = H^2 Box + 2 (H^3/a) d0
v['local_A']['d0'] = v['local_A']['d0'] + 2*h2*eps
v['local_A']['H4'] = v['local_A']['H4'] + h3*eps
v['local_A']['lap'] = v['local_A']['lap'] + h4*eps
VARIANTS['corrected_with_A_Lhidden'] = v            # Paper A's hidden local terms, symbolic (G09)

v = _base(); v['local_A'] = dict(v['local_A'])
v['local_A']['H4'] = Dc3
VARIANTS['corrected_4pt_absorbed'] = v               # scheme in which Dc3 absorbs the 4-point constant

v = _base(); v['local_A'] = dict(v['local_A'])
v['local_A']['H2box'] = Dc2
v['local_A']['d0'] = sp.Integer(0)
VARIANTS['corrected_printed_Dc_structure'] = v       # printed Dc structure of C (43) (T10-4, T27-4 not applied)

SOURCES_CORRECTED = {
    'local_A': 'T28 corrected outputs (6) (eq43_corrected, renormalized_local_D4, finite_local_bracket_corrected); '
               'T10 (2), (5); T27-4; T03 (2); T11-4',
    'local_B': 'T13-7b, T15-3, T15 (5), T23-4, T27 (3): no ln(aa\') terms at D = 4',
    'R2 extras': 'T25 corrected outputs (3), (5): d7 = 25/216, d9 = 25/54 (finite, R2 bookkeeping only)',
    'A L_hidden': 'T11 corrected outputs (6), T12 (4): span{V[P2], S3, S4}, values open (G09)',
    'frame and sign': 'T01 (1), (4), (5): rescaled-frame kernel, definition sign; M^2_phys = aa\' M~^2 at D = 4',
}

if __name__ == '__main__':
    for name, ci in VARIANTS.items():
        print('%-34s local_A = %s ; local_B = %s ; c_override = %s'
              % (name, ci['local_A'], ci['local_B'], ci.get('c_override')))
    print()
    for kk, vv in SOURCES_CORRECTED.items():
        print('%-15s %s' % (kk, vv))
