"""derived.py -- derived targets of task T11, recomputed from an inputs dictionary by assemble(inputs).

Purpose
  Localize the divergent parts of the eleven coefficient functions f_X of Paper A (91) and collect
  the local structures (Tables I-III of Paper A, arXiv:1409.7753v2), the coefficients d1-d4 of (123)
  with their closed forms and Laurent expansions (124)-(127), the finite H^3 a d_0 delta^4 term of
  (123), and the six terms of (119).

Method (the analytic derivation of the chapter, in code form)
  For an operator X = sum coef a^p a'^q H^h Box^j (nabla^2)^l of (80)-(90), the prefactor (aa')^(D/2-1)
  of (91) gives a^s a'^t with s = p + D/2 - 1, t = q + D/2 - 1.  A divergent power (1/y)^P of the
  Total of f_X is replaced by its local part,  LOCAL_FACTOR * sum_m c_m B^m (a^(-D) delta^D),  B = Box/H^2
  ((112)-(114)).  Because a' commutes with Box (Box acts on x), a'^t can be moved next to delta and set
  to a^t there:  a^s a'^t Box^(j+m) (a^-D delta) = a^s Box^k (a^n delta),  n = t - D,  k = j + m.
  Box^k (a^n delta) is expanded with (115) (k=1) or (116) (k=2), taken from the inputs dictionary.
  The coefficient (exact in D) is converted to the table unit U = i H^(D-4) Gamma(D/2)/((4 pi)^(D/2)(D-4)(D-3)).

Inputs: see printed_inputs.INPUTS (the printed Totals, local parts, (115)-(116), (80)-(90), (19), (91), (59)).

Output of assemble(inputs): a dict with
  'rows'          {X: {column: coefficient}}  local part of (aa')^(D/2-1) X f_X in the unit U (no kappa-tilde^2)
  'unmapped'      structures not belonging to the six table columns (must be empty)
  'totals'        column sums
  'eq119_prefactor', 'eq119_brace'
  'd'             d1..d4 of (123) (units H^(D-4)/(4 pi)^(D/2)), exact in D
  'laurent'       {name: {-1: pole coefficient, 0: finite part}}
  'd0_term_coef'  coefficient of i kappa^2 (H^3 a/16 pi^2) d_0 delta^4 in -iM^2_reg (sign of (91))
  'd0_term_exactD'  the same before D -> 4, in units i kappa^2 H^(D-4)/(4 pi)^(D/2) H^3 a d_0 delta^D
  'sign_table_IV' factor with which '[Table IV]' (printed units) enters -iM^2_reg given (91)
  inputs may contain 'norm91' (default 1): a correction factor of the (91)/(26) prefactor; it rescales d_i, the
  d_0 term and the Table IV factor, but not the table entries (which are defined without kappa-tilde^2).
  'symmetry_defects' {X or 'Total': (T3a - 2(D-2)T2a, T3b - (D-2)T2b + (D-2)^2 T2a)}

Sequential pass (corrected inputs of the ledger): printed_inputs.CORRECTED_INPUTS (Table XVI Total from T08/T07-1,
  norm91 = 4 from T04-1).  counterterm_remainder() applies the corrected vertices of T10 (V[P2] = H^2 d^2 delta) with the
  insertion rule of T10-6 (vertices added); booking_comparison() compares the corrected booking (V5) with T08's
  equivalent booking (V5b); corrected_outputs() collects the results that later tasks use, including (resumed pass)
  the consequences of ledger T08-1 (no nonlocal CC-CC part at D = 4) and the classification of all local terms
  (check_bracket_D4.py).

Expected result: see expected_output/derived.txt.  Runtime: about 15 s.
"""
import sympy as sp

from printed_inputs import D, H, INPUTS, LOCAL_FACTOR, NORM, CORRECTED_INPUTS, V5B_INPUTS, CORRECTED_VERTICES

COLUMNS = ['H4a2', 'a2Box2', 'H2a2Box', 'H2Lap', 'Ha_d0Box', 'H3a_d0']
ROWS = ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2', 'gamma3', 'delta', 'eps1', 'eps2', 'eps3', 'zeta']
EPS = sp.Symbol('epsilon')     # D = 4 + epsilon

# table unit (without kappa-tilde^2)
U = sp.I * H ** (D - 4) * sp.gamma(D / 2) / ((4 * sp.pi) ** (D / 2) * (D - 4) * (D - 3))
CONV = sp.factor(sp.simplify(sp.gammasimp(sp.powsimp(NORM * LOCAL_FACTOR / U, force=True))))

# (H power, a power, operator, nabla^2 power) -> table column
STRUCT_MAP = {
    (4, 2, '1', 0): 'H4a2',
    (0, 2, 'Box2', 0): 'a2Box2',
    (2, 2, 'Box', 0): 'H2a2Box',
    (2, 0, 'Lap', 0): 'H2Lap',
    (2, 0, '1', 1): 'H2Lap',
    (1, 1, 'd0Box', 0): 'Ha_d0Box',
    (3, 1, 'd0', 0): 'H3a_d0',
}


def box_k(n, k, inputs):
    """Box^k (a^n delta) from (115)/(116) as supplied in inputs: {(H power, relative a power, op): coef}."""
    if k == 0:
        return {(0, 0, '1'): sp.Integer(1)}
    if k == 1:
        return inputs['box1'](n)
    if k == 2:
        return inputs['box2'](n)
    raise NotImplementedError('Box^%d not needed for Paper A' % k)


def local_row(X, inputs):
    """Local part of (aa')^(D/2-1) X f_X (divergent powers only), in the unit U."""
    out, extra = {}, {}
    tot = inputs['totals'][X]
    for P in ('D', 'D-1', 'D-2'):
        cP = tot[P]
        if cP == 0:
            continue
        for m, cm in inputs['local'][P].items():
            for (coef, p, q, j, l, h) in inputs['operators'][X]:
                s = p + D / 2 - 1
                t = q + D / 2 - 1
                n = t - D
                for (hp, da, op), val in box_k(n, j + m, inputs).items():
                    key = (h - 2 * m + hp, sp.simplify(s + n + da), op, l)
                    contrib = coef * cP * CONV * cm * val
                    col = STRUCT_MAP.get(key)
                    if col is None:
                        extra[key] = extra.get(key, 0) + contrib
                    else:
                        out[col] = out.get(col, 0) + contrib
    out = {c: sp.factor(sp.simplify(out.get(c, 0))) for c in COLUMNS}
    extra = {k: sp.simplify(v) for k, v in extra.items()}
    return out, {k: v for k, v in extra.items() if v != 0}


def laurent(expr, order=1):
    """Exact Laurent coefficients in epsilon = D-4 up to epsilon^(order-1)."""
    ser = sp.series(sp.simplify(expr.subs(D, 4 + EPS)), EPS, 0, order).removeO()
    ser = sp.expand(ser)
    return {k: sp.nsimplify(sp.simplify(ser.coeff(EPS, k))) if k != 0 else sp.simplify(ser.coeff(EPS, 0))
            for k in range(-1, order)}


def symmetry_defects(row):
    """x<->x' symmetry (formal self-adjointness) requires both entries to vanish (see check_symmetry.py)."""
    T2a, T2b, T3a, T3b = row['a2Box2'], row['H2a2Box'], row['Ha_d0Box'], row['H3a_d0']
    return (sp.simplify(T3a - 2 * (D - 2) * T2a),
            sp.simplify(T3b - (D - 2) * T2b + (D - 2) ** 2 * T2a))


def assemble(inputs):
    rows, unmapped = {}, {}
    for X in inputs['operators']:
        rows[X], unmapped[X] = local_row(X, inputs)
    totals = {c: sp.factor(sp.simplify(sum(rows[X][c] for X in rows))) for c in COLUMNS}

    # (119): alpha, (1/y)^(D-2):  prefactor * {brace}
    pref = sp.factor(inputs['totals']['alpha']['D-2'] * CONV)
    brace = {c: sp.factor(sp.simplify(rows['alpha'][c] / pref)) for c in COLUMNS} if pref != 0 else {}

    # d_i in the format of (123): -i kappa^2 a^2 (d1 Box^2 + d2 H^2 Box + d3 H^4 + d4 H^2 nabla^2/a^2) delta^D
    s91 = inputs['sign91'] * inputs.get('norm91', 1)   # overall factor of (91) relative to -kappa-tilde^2
    kt2 = inputs['kt2_over_k2']
    gfac = sp.gamma(D / 2) / ((D - 4) * (D - 3))
    dmap = {'d1': 'a2Box2', 'd2': 'H2a2Box', 'd3': 'H4a2', 'd4': 'H2Lap'}
    d = {name: sp.simplify(-s91 * kt2 * totals[col] * gfac) for name, col in dmap.items()}
    lau = {name: laurent(expr) for name, expr in d.items()}

    # finite H^3 a d_0 delta term (sign of (91)), exact D and D -> 4
    d0_exact = sp.simplify(s91 * kt2 * totals['H3a_d0'] * gfac)
    d0_lau = laurent(d0_exact)

    sym = {X: symmetry_defects(rows[X]) for X in rows}
    sym['Total'] = symmetry_defects(totals)
    return {
        'conv': CONV,
        'rows': rows,
        'unmapped': unmapped,
        'totals': totals,
        'eq119_prefactor': pref,
        'eq119_brace': brace,
        'd': d,
        'laurent': lau,
        'd0_term_exactD': d0_exact,
        'd0_term_laurent': d0_lau,
        'd0_term_coef': d0_lau[0] if d0_lau[-1] == 0 else None,
        'd0_minus_Dm2_times_d2_sector': sp.simplify(s91 * kt2 * gfac * (totals['H3a_d0'] - (D - 2) * totals['H2a2Box'])),
        'sign_d_terms_in_123': -1,
        'sign_table_IV': s91,
        'four_point_coef': inputs['four_point'],
        'symmetry_defects': sym,
    }


def derive_all():
    return assemble(INPUTS)


# ------------------------------------------------------------------------------------------ sequential pass
DCOL = {'d1': 'a2Box2', 'd2': 'H2a2Box', 'd3': 'H4a2', 'd4': 'H2Lap', 'd5': 'Ha_d0Box', 'd6': 'H3a_d0'}
PRINTED_VERTICES = {'c1': {'a2Box2': 1}, 'c2': {'H2a2Box': 1}, 'c3': {'H4a2': 1}, 'c4': {'H2Lap': 1}}   # (94)-(96), (103)


def d_all(R, inputs):
    """d1..d6 in the format of (123): -iM^2_reg = -i kappa^2 sum_j d_j S_j delta^D (units H^(D-4)/(4 pi)^(D/2))."""
    s91 = inputs['sign91'] * inputs.get('norm91', 1)
    gfac = sp.gamma(D / 2) / ((D - 4) * (D - 3))
    return {k: sp.simplify(-s91 * inputs['kt2_over_k2'] * R['totals'][c] * gfac) for k, c in DCOL.items()}


def counterterm_remainder(d, vertices):
    """Local part -i kappa^2 sum_j d_j S_j plus counterterm vertices + i kappa^2 sum_k c_k V_k (T10-6: vertices added).
    c1, c3, c4 are fixed by the S1, S3, S4 coefficients and c2 by S2; returns (c, remainder) with the remainder as the
    coefficient vector of i kappa^2 S_j that no choice of c_k removes (S5, S6 components)."""
    c = {}
    c['c1'] = sp.simplify(d['d1'] / vertices['c1']['a2Box2'])
    c['c2'] = sp.simplify((d['d2'] - c['c1'] * vertices['c1'].get('H2a2Box', 0)) / vertices['c2']['H2a2Box'])
    c['c3'] = d['d3']
    c['c4'] = d['d4']
    rem = {}
    for k, col in DCOL.items():
        v = -d[k] + sum(c[ck] * vertices[ck].get(col, 0) for ck in c)
        rem[col] = sp.simplify(v)
    return c, rem


def booking_comparison():
    """Corrected booking V5 (Table XVI corrected) versus T08's equivalent booking V5b (correction carried by gamma1,
    gamma2): column Totals must have equal poles (difference proportional to (D-4)); finite parts may differ."""
    R5, Rb = assemble(CORRECTED_INPUTS), assemble(V5B_INPUTS)
    out = {}
    for c in COLUMNS:
        diff = sp.factor(sp.simplify(R5['totals'][c] - Rb['totals'][c]))
        out[c] = {'V5_minus_V5b': diff, 'same_pole': sp.simplify(diff.subs(D, 4)) == 0}
    d5, db = d_all(R5, CORRECTED_INPUTS), d_all(Rb, V5B_INPUTS)
    out['d_D4'] = {k: (laurent(d5[k]), laurent(db[k])) for k in d5}
    return out


def corrected_outputs():
    """Machine-readable corrected outputs of T11 (sequential pass, resumed) for later tasks (T12, T28, T29, G05, G06,
    G09, G11).  Ledger items used: T04-1 (norm91 = 4), T07-1/T08 (Table XVI Total), T08-1 (no nonlocal CC-CC part at
    D = 4), T09-1 (Box^2/H^4), T10-3..T10-6 (vertices, allowed structures, insertion sign)."""
    R = assemble(CORRECTED_INPUTS)
    d = d_all(R, CORRECTED_INPUTS)
    c_corr, rem_corr = counterterm_remainder(d, CORRECTED_VERTICES)
    c_print, rem_print = counterterm_remainder(d, PRINTED_VERTICES)
    return {
        'conventions': 'rescaled-frame kernel, definition sign (T01 (4)).  rows/totals: coefficients of the local part '
                       'of (aa\')^(D/2-1) X f_X in the unit U = i H^(D-4) Gamma(D/2)/((4 pi)^(D/2)(D-4)(D-3)) (bracket '
                       'coefficients = printed table entries, no kappa~^2); -iM~^2_3pt = -4 kappa~^2 x bracket (T04-1), so '
                       'each entry contributes -4 kappa~^2 U x entry x structure to -iM~^2 (the table captions "multiplied by '
                       '+i kappa~^2 ..." lack the sign and the 4).  d_A: A convention -iM^2_reg = -i kappa^2 sum d_j S_j; '
                       'd_T10 = -d_A: T10/B/C convention -iM^2_reg = +i kappa^2 sum d_j S_j.  Units H^(D-4)/(4 pi)^(D/2) '
                       '(-> 1/(16 pi^2)).  S1..S6 = a^2 Box^2, H^2 a^2 Box, H^4 a^2, H^2 Lap, H a d0 Box, H^3 a d0 on delta^D.',
        'rows': R['rows'], 'totals': R['totals'],
        'd_A_closed': {k: sp.factor(v) for k, v in d.items()},
        'd_A_D4': {k: laurent(v) for k, v in d.items()},
        'd_T10_D4': {k: {kk: -vv for kk, vv in laurent(v).items()} for k, v in d.items()},
        'all_poles_zero': all(laurent(v)[-1] == 0 for v in d.values()),
        'H2_sector_d6_minus_Dm2_d2': sp.simplify(d['d6'] - (D - 2) * d['d2']),
        'counterterms_corrected_vertices': {'c': c_corr, 'remainder': rem_corr},
        'counterterms_printed_vertices': {'c': c_print, 'remainder': rem_print,
                                          'remainder_S6_D4': laurent(rem_print['H3a_d0'])},
        'finite_parts_representation_dependent': 'd2, d3, d4 (finite) depend on the operator decomposition of the '
                                                 'bracket (booking V5 vs V5b: -77/180, -337/180, 43/90 with norm 4) and '
                                                 'omit the local terms hidden in the distributional content of the '
                                                 'D = 4 remainders (corrected Table IV, Delta of T08-1); only the poles '
                                                 '(all zero) are representation independent',
        'nonlocal_part_D4': 'zero (T08-1; bracket of (66) = 0 identically for x != x\' at D = 4, exact: '
                            'check_bracket_D4.py).  The corrected Table IV vanishes pointwise; as a distribution it is '
                            'a local term L_hidden',
        'classification_of_local_terms': 'the complete D = 4 kernel of the CC-CC 3-point part (L_T11 + L_hidden) lies in '
                                         'span{V[P2] = H^2 d^2 delta, V[P3] = H^4 a^2 delta, V[P4] = H^2 Lap delta}: '
                                         'x<->x\' symmetry + no H^0 (flat) local part + dilatation/E(3) covariance '
                                         '(check_bracket_D4.py (B), seq_check.py (2), check_flat_limit.py).  All are '
                                         'absorbed by finite shifts of c2, c3, c4: no divergence, no nonlocal term and '
                                         'no counterterm-independent finite term (no H^3 a d0 delta^4 term) survives',
        'paper_A_total_after_renormalization': 'only the arbitrary Delta c family (the 4-point term (59) is of c3 form)',
        'share_in_paper_C': 'A contributes no pole to the d_i of C (35)-(39) (A\'s poles 3/(40(D-4)) of d3 and 2/(9(D-4)) '
                            'of d4 are absent after T11-3 and T07-1), no H^3 a d0 delta^4 term (T11-4) and no nonlocal '
                            'source (C Table I = A Table IV = 0, T08-1)',
        'table_IV_factor_in_minus_iM2': '-4 kappa~^2 H^4/(4 pi)^4 x [Table IV entries] (entries = bracket coefficients); '
                                        'moot: the correct Table IV is zero pointwise (T08-1)',
        'eq123_corrected': '-iM~^2_reg = -i kappa^2 [d2 H^2 d^2 + d3 H^4 a^2 + d4 H^2 Lap] delta^D + L_hidden '
                           '+ 2 i kappa^2 H^4 a^2/(16 pi^2) delta^4 + O(D-4), d^2 = a^2 Box + (D-2) H a d0; d1 = d5 = 0; '
                           'd2 = 7/20, d3 = 47/20, d4 = -17/90 (units 1/16pi^2, booking V5, no poles); '
                           'L_hidden in span{H^2 d^2, H^4 a^2, H^2 Lap} delta^4 (finite, not computed: G09); no nonlocal term',
        'eq129_corrected': 'vertices added (T10-6): -iM~^2_ren = i kappa^2 [Dc1 V[P1] + Dc2 H^2 d^2 + Dc3 H^4 a^2 + '
                           'Dc4 H^2 Lap] delta^4 with all finite local terms (d_i parts, L_hidden, 4-point term) absorbed '
                           'into the arbitrary Dc2, Dc3, Dc4 (A\'s subtraction convention: Dc -> -Dc); nothing else',
    }


if __name__ == '__main__':
    R = derive_all()
    print('unit conversion  NORM*LOCAL_FACTOR/U =', R['conv'])
    print('\n== rows (local part of (aa\')^(D/2-1) X f_X, unit U) ==')
    for X in ROWS:
        nz = {c: v for c, v in R['rows'][X].items() if v != 0}
        print(' ', X, nz if nz else 0, ' unmapped:', R['unmapped'][X] if R['unmapped'][X] else 'none')
    print('\n== totals ==')
    for c in COLUMNS:
        print(' ', c, R['totals'][c])
    print('\n== (119) ==  prefactor', R['eq119_prefactor'])
    for c in COLUMNS:
        print('   brace', c, sp.factor(R['eq119_brace'][c]))
    print('\n== d_i (units H^(D-4)/(4 pi)^(D/2)) ==')
    for k, v in R['d'].items():
        print(' ', k, '=', sp.factor(sp.simplify(v)), '   Laurent:', R['laurent'][k])
    print('\n== finite d_0 term ==')
    print('  exact D (unit i kappa^2 H^(D-4)/(4pi)^(D/2) H^3 a d_0 delta^D):', sp.factor(R['d0_term_exactD']))
    print('  D=4 coefficient of i kappa^2 (H^3 a/16 pi^2) d_0 delta^4:', R['d0_term_coef'])
    print('  [d0-term] - s91*kt2*gfac*(D-2)*T2b_total =', R['d0_minus_Dm2_times_d2_sector'])
    print('\n== symmetry defects (must be 0,0) ==')
    for k, v in R['symmetry_defects'].items():
        print(' ', k, v)
    print('\n== signs in (123) given (91) ==  d-terms:', R['sign_d_terms_in_123'], '  Table IV:', R['sign_table_IV'],
          '  4-point coefficient (from (59)):', R['four_point_coef'])

    print('\n\n######## SEQUENTIAL PASS: corrected inputs (T04-1 norm91 = 4; T07-1/T08 Table XVI Total) ########')
    CO = corrected_outputs()
    print('rows that differ from the printed-input rows:')
    for X in ROWS:
        for c in COLUMNS:
            if sp.simplify(CO['rows'][X][c] - R['rows'][X][c]) != 0:
                print('  %s %s: %s   (printed inputs: %s)' % (X, c, CO['rows'][X][c], R['rows'][X][c]))
    print('Totals (unit U):')
    for c in COLUMNS:
        print('  %-9s %s' % (c, CO['totals'][c]))
    print('d_j, A convention (-i kappa^2 sum d_j S_j), units H^(D-4)/(4pi)^(D/2):')
    for k in sorted(CO['d_A_closed']):
        print('  %s = %s   Laurent %s' % (k, CO['d_A_closed'][k], CO['d_A_D4'][k]))
    print('all poles zero:', CO['all_poles_zero'], ';  d6 - (D-2) d2 =', CO['H2_sector_d6_minus_Dm2_d2'])
    print('counterterms with the corrected vertices (T10): c =', CO['counterterms_corrected_vertices']['c'])
    print('   remainder:', CO['counterterms_corrected_vertices']['remainder'])
    print('counterterms with the printed vertices (94)-(96),(103): remainder S6 at D=4 (coefficient of i kappa^2 H^3 a d0 delta/16pi^2):',
          CO['counterterms_printed_vertices']['remainder_S6_D4'])
    print('Table IV in -iM^2:', CO['table_IV_factor_in_minus_iM2'])
    print('booking comparison V5 vs V5b (T08):')
    for c, v in booking_comparison().items():
        print('  ', c, v)
    print('\n######## SEQUENTIAL PASS (resumed): T08-1 and the classification of the local terms ########')
    for k in ('nonlocal_part_D4', 'classification_of_local_terms', 'finite_parts_representation_dependent',
              'paper_A_total_after_renormalization', 'share_in_paper_C', 'eq123_corrected', 'eq129_corrected'):
        print('%s: %s' % (k, CO[k]))
