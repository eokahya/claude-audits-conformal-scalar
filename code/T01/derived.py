"""derived.py -- T01: derived targets, assemble(inputs) and the verdict table.

Purpose
    Hold the results of the analytic T01 derivation (notes, chapter T01) in a
    form that can be recomputed from an inputs dictionary, so that a later
    correction of an input can be propagated mechanically:

        targets = assemble(inputs)

    'inputs' has the keys of printed_inputs.INPUTS (values may be given bare
    or as {'value': ...}).  The GR expansion coefficients of R~ and of
    sqrt(-g~) R~ (DERIVED_R2) are not printed inputs: they follow from the
    definition of the Ricci scalar alone (hand derivation in the notes; checked
    in check_curvature_bracket.py).

Equations covered
    A (10)-(12), (15), (22), (28); B (10)-(12), (14), (15), (19), (21);
    the Weyl identity A (8) = B (8) = C (6) with its total derivative;
    the frame map of the kernel (physical M^2 versus rescaled M~^2), A (2),
    B (1), C (9), C (57); the Weyl-mode coupling c = (D-2) kappa/4.

Method
    Pure bookkeeping on top of the derived coefficient tables.  Running the
    file prints assemble(INPUTS), the comparison with printed_inputs.PRINTED,
    and the verdict table.

Sequential pass (2026-10-19)
    LEDGER_IN is empty (T01 is layer L0), so assemble(INPUTS) is evaluated with
    the printed inputs and its results are T01's final corrected results.
    NEW_LEDGER_ENTRIES lists the errors found in T01 (all new, none inherited);
    corrected_outputs() returns the compact set of results that later tasks
    must use; VERDICTS carries a column 'new' / 'inherited' / '-'.

Expected result
    Every comparison prints 'agree' except: A (12)/B (12) read as R~ (differ by
    (1/2) h R1, i.e. S10/2 - S9/2), which is the labelling typo; A (2)/B (1)
    curvature term (missing sqrt(-g)); B (1) index typo.

Runtime
    < 2 s.
"""
import sympy as sp

from printed_inputs import INPUTS, PRINTED, LEDGER_IN

D, kappa, H = sp.symbols('D kappa H')
R = sp.Rational

STRUCTS = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8', 'S9', 'S10']

# --- derived from the definition of R alone (notes, Sec. T01 derivation (c)) ---
DERIVED_R1 = {'d_m d_n h^{mn}': 1, 'd^2 h': -1}
DERIVED_R2 = {'S1': -2, 'S2': 1, 'S3': 1, 'S4': R(3, 4), 'S5': 1, 'S6': -1,
              'S7': R(-1, 2), 'S8': R(-1, 4), 'S9': 0, 'S10': 0}


def _val(inputs, key):
    v = inputs[key]
    return v['value'] if isinstance(v, dict) and 'value' in v else v


def assemble(inputs):
    """Recompute the T01 targets from an inputs dictionary (see module docstring)."""
    cK = sp.sympify(_val(inputs, 'kin_coeff'))           # -1/2
    cXi = sp.sympify(_val(inputs, 'xi_coeff'))           # -(D-2)/(8(D-1))
    s = sp.sympify(_val(inputs, 'weyl_exponent_phi'))    # (2-D)/2
    pg = sp.sympify(_val(inputs, 'weyl_exponent_metric'))  # 2
    Rhat = sp.sympify(_val(inputs, 'Rhat'))              # D(D-1)H^2
    I6 = {k: sp.sympify(v) for k, v in _val(inputs, 'KW07_I6_bracket').items()}
    out = {}

    # (b) sqrt(-g~) to first order: its h-coefficient is the K1b entry of (I.6)
    sqrtg1 = I6['K1b']
    # (c) R~ and sqrt(-g~) R~ to O(kappa^2): SR2 = R2 + sqrtg1 * h * R1,  h*R1 = S10 - S9
    SR2 = dict(DERIVED_R2)
    SR2['S10'] = SR2['S10'] + sqrtg1
    SR2['S9'] = SR2['S9'] - sqrtg1
    out['Rtilde_linear'] = dict(DERIVED_R1)
    out['Rtilde_quadratic'] = dict(DERIVED_R2)
    out['sqrtgR_quadratic'] = SR2
    # L_CC = cXi phi~^2 sqrt(-g~)R~ = cXi kappa phi~^2 R1 + cXi kappa^2 phi~^2 SR2
    out['A15_prefactor'] = sp.simplify(cXi)
    out['A15_quadratic_bracket'] = SR2
    # variant (for the propagation ledger): if the printed (12) bracket were read literally as R~ and
    # multiplied by sqrt(-g~), the cross term (1/2) h R1 would be counted twice
    PR12 = {k: sp.sympify(v) for k, v in PRINTED['A12']['value']['quadratic'].items()}
    var = dict(PR12); var['S10'] = var['S10'] + sqrtg1; var['S9'] = var['S9'] - sqrtg1
    out['variant_A15_if_A12_read_as_Rtilde'] = var
    # (d) cubic vertices
    out['kappa_tilde'] = sp.factor(-cXi * kappa)       # L_3pt = -kappa~ phi^2 R1
    out['LK_bracket'] = I6                             # B (14), prefactor cK
    out['LK_prefactor'] = cK
    out['LK3pt'] = {'h^{mn} d_m phi d_n phi': cK * I6['K1a'], 'eta^{mn} h d_m phi d_n phi': cK * I6['K1b']}
    # Weyl identity (a): phi = Omega^s phi~, g = Omega^pg g~ (pg = 2 assumed in the formula)
    assert pg == 2
    out['weyl_kinetic_power'] = sp.simplify(D - 2 + 2 * s)          # must vanish
    out['weyl_obstruction_cross'] = sp.simplify(2 * cK * s + 4 * cXi * (D - 1))   # coeff of phi~ d phi~ . d ln Omega
    out['weyl_obstruction_square'] = sp.simplify(cK * s ** 2 - cXi * (D - 2) * (D - 1))  # coeff of phi~^2 (d ln Omega)^2
    out['weyl_total_derivative_coeff'] = sp.factor(-2 * cXi * (D - 1))  # V^mu = c phi~^2 sqrt(-g~) g~^{mu nu} d_nu ln Omega
    # Weyl-mode cubic coupling for h = sigma eta (c sigma phi~ d^2 phi~ + leftover sigma (d phi~)^2)
    c_mode = sp.factor(2 * cXi * kappa * (1 - D))
    leftover = sp.simplify(2 * cXi * (1 - D) + cK * (I6['K1a'] + D * I6['K1b']))
    out['weyl_mode_c'] = c_mode
    out['weyl_mode_leftover'] = leftover                # must vanish
    # (d) frame map: M^2 = (a a')^p M~^2, with phi = a^s phi~ -> p = -s
    out['frame_power_p'] = sp.factor(-s)
    out['covariant_kernel_power'] = sp.factor(-s - D)   # M^2/(sqrt(-g) sqrt(-g')) = (aa')^(-s-D) M~^2
    # physical-frame curvature term: -xi sqrt(-g^) R^ phi, xi = -2 cXi
    xi = sp.factor(-2 * cXi)
    out['xi'] = xi
    out['phys_curvature_term'] = sp.factor(xi * Rhat)   # times a^D phi
    out['phys_curvature_term_D4'] = sp.simplify((xi * Rhat).subs(D, 4))  # times a^4 phi
    out['C57_exponent_general'] = s
    out['C57_exponent_D4'] = s.subs(D, 4)
    # auxiliary (owned by T04, no T01 verdict): prefactor of the CC-CC 3-pt bracket from (13) + (22)
    out['aux_3pt_CC_prefactor'] = sp.factor(-(2 * (-cXi * kappa)) ** 2)   # = -4 kappa~^2
    return out


# ----------------------------------------------------------------------------
# verdict table (target, verdict, new/inherited, short reason)
# ----------------------------------------------------------------------------
VERDICTS = [
    ('A (1)', 'confirmed', '-', 'literature statement; standard Delta^2_R = GH^2/(pi eps), Delta^2_h = 16GH^2/pi; never used later'),
    ('A (2) + restatement: curvature term', 'typo', 'new', 'sqrt(-g) missing on (1/6)R phi; should be -(1/6) sqrt(-g^) R^ phi'),
    ('A (2) + restatement: frame of M^2', 'convention', 'new', 'physical-frame equation; its M^2 must be (aa\')^{D/2-1} M~^2 (= aa\' M~^2 at D=4), not stated'),
    ('A (7) = B (7) ~ C (7)', 'confirmed', '-', 'definition; C (7) is the inverse form'),
    ('A (8) = B (8) = C (6)', 'confirmed', '-', 'holds up to the omitted total derivative d_mu[(D-2)/4 phi~^2 sqrt(-g~) g~^{mu nu} d_nu ln Omega]'),
    ('A (9) = B (9) = C (8)', 'confirmed', '-', 'Omega = a in (6)'),
    ('A (10) = B (10)', 'confirmed', '-', 'KW07 (I.4) with a -> 1'),
    ('A (11) = B (11)', 'confirmed', '-', 'KW07 (I.5) with a -> 1'),
    ('A (12) = B (12)', 'typo', 'new', 'printed bracket is the expansion of sqrt(-g~) R~, not of R~; as R~ it is off by +(1/2) h R1 at O(kappa^2); used correctly in (15)'),
    ('A (13), B (13) first line', 'confirmed', '-', '= O(kappa^2) 1PI 2-point function with -iM^2 = delta^2(i Gamma_1)/delta phi delta phi (definition sign)'),
    ('A (14), B (13) second line', 'confirmed', '-', 'same'),
    ('A (15) = B (15)', 'confirmed', '-', 'prefactor and all ten O(kappa^2) coefficients; linear term'),
    ('A (16) = B (16)', 'confirmed', '-', 'notation'),
    ('A (22) = B (19)', 'confirmed', '-', 'kappa~ = (D-2) kappa/(8(D-1))'),
    ('A (28) = B (21)', 'confirmed', '-', 'coupling kappa'),
    ('B (1): index', 'typo', 'new', 'd_mu(sqrt(-g) g^{mu nu} d_mu phi) should read d_nu phi'),
    ('B (1): curvature term', 'typo', 'new', 'as A (2)'),
    ('B (1): frame of M^2', 'convention', 'new', 'as A (2)'),
    ('B (14)', 'confirmed', '-', 'KW07 (I.6) with a^{D-2} -> 1'),
    ('C (9)', 'confirmed', '-', 'rescaled-frame equation; its M^2 is the M~^2 of A, B; missing sqrt(-g~) on R~ term immaterial (R~ = 0 on g~ = eta)'),
    ('C (57)', 'confirmed', '-', 'phi = a^{1-D/2} phi~ -> phi~/a at D = 4; u = u~/a follows'),
]

# ----------------------------------------------------------------------------
# sequential pass: new ledger entries (errors found in T01; none inherited)
# ----------------------------------------------------------------------------
NEW_LEDGER_ENTRIES = [
    {'item': 'A (12) = B (12): label of the O(kappa^2) bracket',
     'printed': 'R~ = kappa R1 + kappa^2 (-2S1 + S2 + S3 + 3/4 S4 + S5 - S6 - 1/2 S7 - 1/4 S8 - 1/2 S9 + 1/2 S10)',
     'corrected': 'the printed bracket is (sqrt(-g~) R~)^(2); R~^(2) = -2S1 + S2 + S3 + 3/4 S4 + S5 - S6 - 1/2 S7 - 1/4 S8 '
                  '(no S9, S10); printed - R~^(2) = (1/2) h R1, not a total derivative',
     'kind': 'typo',
     'downstream_effect': 'none: A (15) = B (15) use the bracket correctly as phi~^2 R~ sqrt(-g~) (all ten coefficients confirmed)'},
    {'item': 'A (2), its restatement after A (3), B (1): curvature term',
     'printed': '-(1/6) R phi (no sqrt(-g))',
     'corrected': '-xi sqrt(-g^) R^ phi = -(1/4) D (D-2) H^2 a^D phi  (-2 H^2 a^4 phi at D = 4)',
     'kind': 'typo',
     'downstream_effect': 'none numerically (A, B never solve the equation; C uses the rescaled-frame C (9)); '
                          'the reader flags report the same omission in A (130), B (177) (owner T29; not checked in T01)'},
    {'item': 'B (1): index',
     'printed': 'd_mu(sqrt(-g) g^{mu nu} d_mu phi)',
     'corrected': 'd_mu(sqrt(-g) g^{mu nu} d_nu phi)',
     'kind': 'typo',
     'downstream_effect': 'none'},
    {'item': 'A (2), its restatement, B (1): frame of the kernel M^2',
     'printed': 'physical-frame equation for phi with the kernel M^2 that A and B compute; frame not stated',
     'corrected': 'A and B compute the rescaled kernel M~^2; the kernel of A (2)/B (1) is M^2 = (aa\')^{D/2-1} M~^2 '
                  '(= aa\' M~^2 at D = 4), both with the coordinate measure d^Dx\'',
     'kind': 'convention',
     'downstream_effect': 'none in A, B; C works consistently in the rescaled frame; every physical-frame statement '
                          '(A (130), B (177), the C (57)-(58) conversion; owners T29, T32/T33, G11) must use the map'},
]


def corrected_outputs(inputs=None):
    """Compact set of T01 results that later tasks must use (sequential pass).
    All are recomputed through assemble(); with LEDGER_IN empty they coincide
    with the printed Feynman rules, apart from the four ledger entries above."""
    T = assemble(INPUTS if inputs is None else inputs)
    return {
        'frame': 'all A, B, C self-masses are M~^2 of phi~ = a^{D/2-1} phi on g~ = eta + kappa h',
        'sqrtg_R_quadratic': T['sqrtgR_quadratic'],          # = printed A (12)/(15) bracket
        'Rtilde_quadratic': T['Rtilde_quadratic'],            # the true R~^(2) (8 terms)
        'kappa_tilde': T['kappa_tilde'],                      # (D-2) kappa/(8(D-1))
        'dS3_dphi': '-2 kappa~ phi~(x) R1(x),  R1 = d_m d_n h^{mn} - d^2 h',
        'dSK3_dphi': '-kappa d_m[(h^{mn} - (1/2) eta^{mn} h) d_n phi~]   (coupling kappa)',
        'definition': 'Gamma~ = S~ - (1/2) int int phi~ M~^2 phi~;  -iM~^2 = <i dS3/dphi~(x) i dS3/dphi~(x\')>_0 '
                      '+ <i d^2 S4/dphi~(x) dphi~(x\')>_0  (interaction parts; both orderings for mixed vertices)',
        'CC_CC_exchange_prefactor': T['aux_3pt_CC_prefactor'],  # -4 kappa~^2 (A (26) prints -kappa~^2; owner T04)
        'cross_exchange_coupling': sp.factor(T['kappa_tilde'] * kappa),  # kappa kappa~ (B (26)-(28) use kappa~^2; owner T18)
        'kernel_map_power': T['frame_power_p'],              # M^2 = (aa')^{(D-2)/2} M~^2
        'physical_curvature_term': T['phys_curvature_term'],  # coefficient of a^D phi
        'C57_exponent': T['C57_exponent_general'],
        'mode_operator_rescaled_D4': "(d_t^2 + H d_t + k^2/a^2) u~_1 = -a^{-2} int d eta' u~_0 int d^3x' M~^2_1 e^{ik.(x'-x)}",
        'mode_operator_physical_D4': "(d_t^2 + 3H d_t + 2H^2 + k^2/a^2) u_1 = -a^{-4} int d eta' u_0 int d^3x' M^2_1 e^{ik.(x'-x)}",
    }


def _cmp(name, derived, printed, ref='printed'):
    """Compare a derived value with a reference ('printed' = paper value; 'expected' = not printed,
    value of the hand derivation in the notes, recomputed here by assemble())."""
    ok = sp.simplify(sp.sympify(derived) - sp.sympify(printed)) == 0
    print(f'  {name:46s} derived = {str(derived):28s} {ref} = {str(printed):28s} -> {"agree" if ok else "DIFFER"}')
    return ok


if __name__ == '__main__':
    T = assemble(INPUTS)
    print('== assemble(INPUTS) ==')
    for k, v in T.items():
        print(f'  {k:30s} = {v}')
    print('\n== comparison with the printed targets ==')
    P = PRINTED
    print('A (15) = B (15): prefactor and bracket')
    _cmp('prefactor of kappa phi~^2(...) and kappa^2 phi~^2(...)', T['A15_prefactor'], P['A15']['value']['prefactor'])
    for s_ in STRUCTS:
        _cmp(f'  {s_}', T['A15_quadratic_bracket'][s_], P['A15']['value']['quadratic'][s_])
    print('A (12) = B (12) read as R~ (printed label):')
    for s_ in STRUCTS:
        _cmp(f'  {s_}', T['Rtilde_quadratic'][s_], P['A12']['value']['quadratic'][s_])
    print('A (12) = B (12) read as sqrt(-g~) R~:')
    for s_ in STRUCTS:
        _cmp(f'  {s_}', T['sqrtgR_quadratic'][s_], P['A12']['value']['quadratic'][s_])
    print('A (22) = B (19): kappa~')
    _cmp('kappa~', T['kappa_tilde'], P['A22']['value']['coupling'])
    print('A (28) = B (21): kinetic cubic vertex -(1/2) kappa dphi dphi (-h^{mn} + (1/2) eta^{mn} h)')
    _cmp('coefficient of kappa h^{mn} d_m phi d_n phi', T['LK3pt']['h^{mn} d_m phi d_n phi'], R(1, 2))
    _cmp('coefficient of kappa eta^{mn} h d_m phi d_n phi', T['LK3pt']['eta^{mn} h d_m phi d_n phi'], R(-1, 4))
    print('B (14): kinetic bracket')
    for kk in ['K0', 'K1a', 'K1b', 'K2a', 'K2b', 'K2c', 'K2d']:
        _cmp(f'  {kk}', T['LK_bracket'][kk], P['B14']['value'][kk])
    print('Weyl identity and Weyl mode:')
    _cmp('Omega-power of the kinetic term', T['weyl_kinetic_power'], 0, 'expected')
    _cmp('obstruction phi~ d phi~ . d ln Omega', T['weyl_obstruction_cross'], 0, 'expected')
    _cmp('obstruction phi~^2 (d ln Omega)^2', T['weyl_obstruction_square'], 0, 'expected')
    _cmp('total-derivative coefficient (not printed)', T['weyl_total_derivative_coeff'], (D - 2) / 4, 'expected')
    _cmp('Weyl-mode leftover sigma (d phi~)^2', T['weyl_mode_leftover'], 0, 'expected')
    _cmp('Weyl-mode coupling c (not printed)', T['weyl_mode_c'], (D - 2) * kappa / 4, 'expected')
    print('Frame map and effective equations:')
    _cmp('p in M^2 = (aa\')^p M~^2 (not printed)', T['frame_power_p'], (D - 2) / 2, 'expected')
    _cmp('curvature term (D=4), coefficient of a^4 phi', T['phys_curvature_term_D4'], 2 * H ** 2, 'expected')
    _cmp('C (57) exponent at D = 4', T['C57_exponent_D4'], -1)
    print('  printed A (2)/B (1) curvature term: -(1/6) R phi = -2 H^2 phi on the background;'
          ' derived: -2 H^2 a^4 phi  -> DIFFER by a^4 (missing sqrt(-g))')
    print('\n== verdict table (target, verdict, new/inherited, reason) ==')
    for tgt, ver, org, why in VERDICTS:
        print(f'  {tgt:40s} {ver:11s} {org:9s} {why}')
    print('\n== sequential pass ==')
    print(f'  LEDGER_IN = {LEDGER_IN}  (no corrected input; inherited errors: none)')
    print('  NEW_LEDGER_ENTRIES:')
    for e in NEW_LEDGER_ENTRIES:
        print(f'    - [{e["kind"]}] {e["item"]}\n        printed:   {e["printed"]}\n        corrected: {e["corrected"]}'
              f'\n        downstream: {e["downstream_effect"]}')
    print('  corrected_outputs():')
    for k, v in corrected_outputs().items():
        print(f'    {k:28s} = {v}')
