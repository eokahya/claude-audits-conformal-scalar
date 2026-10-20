"""
derived.py  --  T28: how Paper C combines Papers A and B (C (34), (35)-(39), (40)-(43) = (11), Appendix A, Tables I-III)
                 First draft (printed inputs) + sequential pass (corrected inputs of the ledger).

Purpose
    (I)  STEP CHECK with the PRINTED inputs.  assemble(inputs) recomputes every T28 target from the printed A (123)-(127),
         B (152)-(170) and the combination rule, so that C's own step can be judged separately from its inputs.
    (II) SEQUENTIAL PASS.  assemble_corrected(ci) recomputes the targets from the CORRECTED inputs of the ledger
         (corrected_inputs.py: T03, T04, T08, T10, T11, T12, T18, T23-T27).  compare() splits every discrepancy with
         the printed C v3 (= Erratum) values into the part inherited from upstream errors and the part made in C's step.
         corrected_outputs() collects what later tasks (T29-T33, G05, G11, G12) must use.

Equations / rules
    Paper C convention: -iM^2_reg contains + i kappa^2 a^2 (d1 Box^2 + d2 H^2 Box + d3 H^4 + d4 (H^2/a^2) Lap
    + d5 (H/a) d0 Box) delta^D = + i kappa^2 sum_j d_j S_j delta^D (S1..S5 of T10; S6 = H^3 a d0 is absent from C (34)).
    Printed-input rule:   d_i^C = s_A d_i^A + d_i^K + w d_i^X,  s_A = -1 (A (123) writes -i kappa^2 a^2 (...)),
                          w = kappa/kappa~ = 8(D-1)/(D-2) (B's cross d_i carry kappa~^2, T18-1).
    Corrected inputs:     d_j^C = s_A d_j^A[T11] + K{G (T_j^K + T_j^X) + R (s_j^K + s_j^X)}  (T23, T25; w included in T^X).
    Counterterms (C (40)-(42) = B (171)-(173)), vertices ADDED (T10 (1)); corrected V[P2] = H^2 d^2 (T10-4).

Method   exact SymPy (Laurent series in eps = D - 4, EulerGamma kept symbolic); independent numerical and exact-rational
         checks are in check_08_sequential.py, the transcription of the corrected inputs in check_09_transcription.py,
         the canonical forms of the nonlocal input in check_10_nonlocal_canonical.py.

Expected result (expected_output/derived.txt)
    (I)  d1, d5 reproduced exactly; d2, d3, d4 not reproduced by any reading of the printed inputs (check_02, check_03).
    (II) corrected d_i: residues d1 -1/3, d2 23/3, d3 0, d4 -38/3, d5 -4/3 and the missing d6 50/3; gamma = -residue/2;
         C (35), (39) confirmed exactly; C (36)-(38) wrong (inherited part + C's own slips); (43): Delta c family with
         2 Dc1 H^2 Box and 2 Dc2 (H^3/a) d0 added, no 9/40 term, no ln(aa') terms, the 4-point constant 2 confirmed;
         Table I' = 0, Table II' = T24 (R), Table III' = T26 (canonical) with weight kappa kappa~ = kappa~~^2.

Runtime  ~ 20 s.
"""
import sympy as sp
import printed_inputs as P
import corrected_inputs as CI

D = P.D
EG = P.EG
eps = sp.Symbol('epsilon')
G = sp.Symbol('gamma_E')          # stands for EulerGamma after expansion
W8 = 8 * (D - 1) / (D - 2)        # kappa*kt / kt^2  =  kappa/kt

assert D == CI.D


# ======================================================================================================================
# (I)  STEP CHECK WITH THE PRINTED INPUTS  (first draft; unchanged)
# ======================================================================================================================
def laurent(expr):
    """(pole, finite rational part, gamma coefficient) of expr at D = 4 (eps = D - 4)."""
    e = sp.sympify(expr)
    if e == 0:
        return (sp.Integer(0), sp.Integer(0), sp.Integer(0))
    s = sp.series(e.subs(D, 4 + eps), eps, 0, 1).removeO()
    s = sp.expand(s)
    pole = sp.nsimplify(sp.simplify(s.coeff(eps, -1)))
    fin = sp.expand(s.coeff(eps, 0)).subs(sp.EulerGamma, G)
    fg = sp.nsimplify(sp.simplify(fin.coeff(G, 1)))
    fr = sp.nsimplify(sp.simplify(fin.coeff(G, 0)))
    return (pole, fr, fg)


def pick(table, form):
    """Return {i: expr} from a printed d-table, using form 'first' if printed, else 'second'."""
    out = {}
    for i, rec in table.items():
        if form == 'first' and rec['first'] is not None:
            out[i] = rec['first']
        else:
            out[i] = rec['second']
    return out


def default_inputs(variant='closed'):
    """Printed-input dictionaries.
    'closed'     : A and B closed forms (A d2: only the expansion 7/80 exists)            [variant V1]
    'expansions' : all printed expansions ("second forms")                                [variant V2]
    'C_like'     : printed expansions with the two B corrections that C's d3 implies:
                   B (155): -1376 -> +1376 ; B (162): gamma coefficient -17/9 -> -17/36  [forensic, V2c]
    """
    form = 'first' if variant == 'closed' else 'second'
    inp = {
        'A_d': pick(P.A_d, form), 'B_K': pick(P.B_K, form), 'B_X': pick(P.B_X, form),
        's_A': sp.Integer(P.A_SIGN_OF_LOCAL_PARAMETRIZATION),    # -1
        'w': W8,
        'A_finite_local': dict(P.A_finite_local),                 # {'H4': 2, 'H3d0': 9/40}
        'B_ln_local': dict(P.B_ln_local),
        'cross_finite_local': {},                                 # B (159): none
        'tables': {'I': P.A_TableIV, 'II': P.B_TableVI, 'III': P.B_TableX},
        'tableIII_row1': None,                                    # None = take B Table X row 1 as printed
        'cross_table_norm_over_kt2': W8,                          # physical cross prefactor kappa*kt = W8 * kt^2
        'counterterm_vertices': P.B_vertex,
        'counterterm_sign': +1,                                   # vertices ADDED to -iM^2 (see check_04)
    }
    if variant == 'C_like':
        Dv = D
        inp['B_K'] = dict(inp['B_K'])
        inp['B_K'][3] = (9*Dv**6 - 150*Dv**5 + 914*Dv**4 - 2774*Dv**3 + 4596*Dv**2 - 3960*Dv + 1376) \
            / (2**4 * (Dv - 4) * (Dv - 3) * (Dv - 1)) - 9 + sp.Rational(98, 3) * EG
        inp['B_X'] = dict(inp['B_X'])
        inp['B_X'][3] = inp['B_X'][3] + (sp.Rational(17, 9) - sp.Rational(17, 36)) * EG
    return inp


def assemble(inputs):
    """Recompute all T28 targets from a printed-input dictionary (see default_inputs for the keys)."""
    sA, w = inputs['s_A'], inputs['w']
    out = {'d_expr': {}, 'd': {}}
    # --- C (34)-(39): regulated local coefficients -------------------------------------------
    for i in range(1, 6):
        e = sA * inputs['A_d'].get(i, 0) + inputs['B_K'].get(i, 0) + w * inputs['B_X'].get(i, 0)
        out['d_expr'][i] = e
        out['d'][i] = laurent(e)
    # --- C (42): d5 - 2(D-2) d1 ---------------------------------------------------------------
    out['rel42'] = laurent(out['d_expr'][5] - 2 * (D - 2) * out['d_expr'][1])
    # --- finite local bracket of C (34)/(43)/(11), units i kappa^2 (4pi)^-2 a^2 [...] delta^4 ---
    fl = {'H2Box_L': 0, 'H3d0': 0, 'H3d0_L': 0, 'H4': 0, 'H4_L': 0, 'H2Lap_L': 0}
    for k, v in inputs['A_finite_local'].items():
        fl[k] += v
    for k, v in inputs['B_ln_local'].items():
        fl[k] += v
    for k, v in inputs['cross_finite_local'].items():
        fl[k] += v
    out['finite_local'] = {k: sp.nsimplify(v) for k, v in fl.items()}
    # --- C (40)-(43): renormalized local structure ------------------------------------------
    d = sp.symbols('d1:6')
    dc = sp.symbols('Delta_c1:5')
    c1 = -d[0] + dc[0]
    c2 = -d[1] + (D - 2) * d[0] + dc[1]
    c3 = -d[2] + dc[2]
    c4 = -d[3] + dc[3]
    V = inputs['counterterm_vertices']
    s = inputs['counterterm_sign']
    # coefficients of the five structures inside i kappa^2 a^2 ( ... ) delta^D
    tot = {
        'Box2': d[0] + s * c1 * V['c1'].get('a2Box2', 0),
        'H2Box': d[1] + s * (c1 * V['c1'].get('H2a2Box', 0) + c2 * V['c2'].get('H2a2Box', 0)),
        'H4': d[2] + s * c3 * V['c3'].get('H4a2', 0),
        'H2Lap_over_a2': d[3] + s * c4 * V['c4'].get('H2Lap', 0),
        'H_over_a_d0Box': d[4] + s * c1 * V['c1'].get('Ha_d0Box', 0),
    }
    tot = {k: sp.expand(v.subs(d[4], 2 * (D - 2) * d[0])) for k, v in tot.items()}   # use (42)
    out['ren_local_D'] = tot
    out['ren_local_D4'] = {k: sp.expand(v.subs(D, 4)) for k, v in tot.items()}
    # --- Appendix A and Tables I-III ------------------------------------------------------------
    kt_over_k = P.KT_OVER_KAPPA
    out['appA'] = {'kt2_over_kappa2': sp.factor(kt_over_k**2),
                   'ktt2_over_kappa2': sp.factor(kt_over_k**2 * inputs['cross_table_norm_over_kt2'])}
    T = inputs['tables']
    rowsIII = list(T['III']['rows'])
    if inputs['tableIII_row1'] is not None:
        rowsIII[0] = inputs['tableIII_row1']
    out['tables'] = {'I': {'rows': list(T['I']['rows']), 'norm_over_kappa2': sp.factor(kt_over_k**2)},
                     'II': {'rows': list(T['II']['rows']), 'norm_over_kappa2': sp.Integer(1)},
                     'III': {'rows': rowsIII,
                             'norm_over_kappa2': sp.factor(kt_over_k**2 * inputs['cross_table_norm_over_kt2'])}}
    return out


# ======================================================================================================================
# (II)  SEQUENTIAL PASS: CORRECTED INPUTS
# ======================================================================================================================
S = CI.S_NAMES
C_D = {1: 'S1', 2: 'S2', 3: 'S3', 4: 'S4', 5: 'S5'}           # Paper C's d1..d5 -> T10 structures
DC = sp.symbols('Delta_c1:5')


def corrected_input_dict(rep='R3', four_point_in_d3=False):
    """Corrected inputs (see corrected_inputs.py).  rep: cross representation 'R3' (pure counterterm form; pairs with
    the canonical Table X of T26) or 'R2' (pairs with T26's R2 Table X).  four_point_in_d3: put A's finite 4-point
    term into d3 instead of keeping it in the finite bracket (C keeps it separately)."""
    return {'rep': rep, 'A_D_A': dict(CI.A_D_A), 's_A': CI.A_SIGN_TO_C,
            'KIN_T': dict(CI.KIN_T), 'KIN_S': dict(CI.KIN_S),
            'CROSS_T': dict(CI.CROSS_T[rep]), 'CROSS_S': dict(CI.CROSS_S[rep]),
            'FOUR_POINT_S3': CI.FOUR_POINT_S3, 'four_point_in_d3': four_point_in_d3,
            'vertices': CI.VERTICES_CORRECTED, 'vertices_printed': CI.VERTICES_PRINTED,
            'finite_local': dict(CI.FINITE_LOCAL_CORRECTED),
            'tables': {'I': CI.TABLE_I_CORR, 'II': CI.TABLE_II_CORR,
                       'III': CI.TABLE_III_CORR['canonical' if rep == 'R3' else 'R2']},
            'weights': {'I': CI.W_TABLE_I, 'II': CI.W_TABLE_II, 'III': CI.W_TABLE_III}}


def _rel_ok(dct):
    """d5 = 2(D-2) d1 and d6 = (D-2)[d2 - (D-2) d1], exactly in D, for a dict over S1..S6."""
    r5 = sp.simplify(dct['S5'] - 2 * (D - 2) * dct['S1'])
    r6 = sp.simplify(dct['S6'] - (D - 2) * (dct['S2'] - (D - 2) * dct['S1']))
    return r5 == 0 and r6 == 0


def renormalize(dvals, vertices):
    """Local part i kappa^2 sum_j d_j S_j plus the counterterm vertices (ADDED), with C (40)-(41):
    c_i = -d_i + Dc_i (i = 1, 3, 4), c2 = -d2 + (D-2) d1 + Dc2.  dvals: exact d_j (S1..S9).
    Returns per structure: (pole, finite part without Delta c, Delta c part at general D, at D = 4)."""
    dsym = {nm: sp.Symbol('d_' + nm) for nm in S}
    c = {'c1': -dsym['S1'] + DC[0], 'c2': -dsym['S2'] + (D - 2) * dsym['S1'] + DC[1],
         'c3': -dsym['S3'] + DC[2], 'c4': -dsym['S4'] + DC[3]}
    out = {}
    for j, nm in enumerate(S):
        tot = dsym[nm] + sum(c[k] * vertices[k][j] for k in c)
        tot = sp.expand(tot)
        dcpart = sum(tot.coeff(dc) * dc for dc in DC)
        rest = sp.expand(tot - dcpart).subs({dsym[m]: dvals[m] for m in S})
        L = laurent(rest)
        out[nm] = {'pole': L[0], 'finite': (L[1], L[2]), 'Dc': sp.factor(dcpart), 'Dc_D4': sp.expand(dcpart.subs(D, 4))}
    return out


def assemble_corrected(ci):
    """Recompute the T28 targets from corrected inputs (dictionary of corrected_input_dict)."""
    Gf, Rf = CI.G, CI.R
    parts = {}
    for nm in S:
        dA = ci['s_A'] * ci['A_D_A'].get(nm, 0)
        dK = Gf * ci['KIN_T'][nm] + Rf * ci['KIN_S'][nm]
        dX = Gf * ci['CROSS_T'][nm] + Rf * ci['CROSS_S'][nm]
        d4p = Rf * ci['FOUR_POINT_S3'] if (nm == 'S3' and ci['four_point_in_d3']) else sp.Integer(0)
        parts[nm] = {'A': dA, 'K': dK, 'X': dX, 'tot': dA + dK + dX + d4p}
    lau = {nm: {k: laurent(v) for k, v in parts[nm].items()} for nm in S}
    out = {'rep': ci['rep'], 'parts': parts, 'laurent': lau}
    # exact relations, checked on the coefficient functions of each part
    out['relations'] = {
        'A': _rel_ok({nm: ci['A_D_A'][nm] for nm in S}),
        'K_T': _rel_ok(ci['KIN_T']), 'K_S': _rel_ok(ci['KIN_S']),
        'X_T': _rel_ok(ci['CROSS_T']), 'X_S': _rel_ok(ci['CROSS_S'])}
    out['gamma_rule'] = all(lau[nm][k][2] == -lau[nm][k][0] / 2 for nm in S for k in ('A', 'K', 'X', 'tot'))
    dvals = {nm: parts[nm]['tot'] for nm in S}
    out['ren_corrected'] = renormalize(dvals, ci['vertices'])
    out['ren_printed133'] = renormalize(dvals, ci['vertices_printed'])
    out['finite_local'] = ci['finite_local']
    out['tables'] = {'I': {'rows': ci['tables']['I'], 'weight_kappa2': sp.factor(ci['weights']['I'])},
                     'II': {'rows': ci['tables']['II'], 'weight_kappa2': ci['weights']['II']},
                     'III': {'rows': ci['tables']['III'], 'weight_kappa2': sp.factor(ci['weights']['III'])}}
    return out


def compare():
    """Printed C v3 (= Erratum) d_i versus (a) the correct combination of the PRINTED inputs (V1 closed forms,
    V2 expansions, CL = expansions with the two B corrections C's d3 implies) and (b) the CORRECTED inputs (R3, R2)."""
    prn = {i: laurent(P.TARGETS_C_d[i]) for i in range(1, 6)}
    step = {v: assemble(default_inputs(v))['d'] for v in ('closed', 'expansions', 'C_like')}
    cor = {rep: assemble_corrected(corrected_input_dict(rep)) for rep in ('R3', 'R2')}
    rows = {}
    for i in range(1, 6):
        nm = C_D[i]
        r3 = cor['R3']['laurent'][nm]['tot']
        r2 = cor['R2']['laurent'][nm]['tot']
        v2 = step['expansions'][i]
        cl = step['C_like'][i]
        rows[i] = {'printed': prn[i], 'V1': step['closed'][i], 'V2': v2, 'CL': cl, 'R3': r3, 'R2': r2,
                   'new_vs_V2': tuple(sp.nsimplify(prn[i][k] - v2[k]) for k in range(3)),
                   'new_vs_CL': tuple(sp.nsimplify(prn[i][k] - cl[k]) for k in range(3)),
                   'inherited_V2_minus_R3': tuple(sp.nsimplify(v2[k] - r3[k]) for k in range(3)),
                   'gamma_rule_printed': prn[i][2] == -prn[i][0] / 2}
    rows['d6'] = {'printed': None, 'R3': cor['R3']['laurent']['S6']['tot'], 'R2': cor['R2']['laurent']['S6']['tot'],
                  'from_printed_C_d1_d2': laurent((D - 2) * (P.TARGETS_C_d[2] - (D - 2) * P.TARGETS_C_d[1]))}
    return rows, cor


def corrected_outputs(precomputed=None):
    """Machine-readable corrected outputs of T28 (sequential pass).  precomputed: optional result of compare()."""
    rows, cor = precomputed if precomputed is not None else compare()
    r3 = cor['R3']
    dlau = {nm: r3['laurent'][nm]['tot'] for nm in S if any(x != 0 for x in r3['laurent'][nm]['tot'])}
    return {
        'conventions': 'rescaled frame, definition sign; Paper C convention -iM^2 contains +i kappa^2 a^2 (sum d_i O_i) '
                       'delta^D = +i kappa^2 sum_j d_j S_j delta^D; d_j in units K = H^(D-4)/(4 pi)^(D/2), Laurent '
                       '(residue, finite rational, gamma coefficient) at D = 4; physical frame M^2 = aa\' M~^2 (D = 4)',
        'combination_rule_printed_inputs': 'd_i^C = -d_i^A + d_i^K + (8(D-1)/(D-2)) d_i^X  (exact in D)',
        'combination_rule_corrected': 'd_j^C = -d_j^A[T11] + K{G (T_j^K[T23] + T_j^X[T25]) + R (s_j^K + s_j^X)}',
        'd_corrected_R3_A_V5': dlau,
        'd_corrected_R2_A_V5': {nm: cor['R2']['laurent'][nm]['tot'] for nm in S
                                if any(x != 0 for x in cor['R2']['laurent'][nm]['tot'])},
        'residues_invariant': {nm: dlau.get(nm, (0, 0, 0))[0] for nm in ('S1', 'S2', 'S3', 'S4', 'S5', 'S6')},
        'gamma_rule': 'gamma coefficient = -residue/2 for every part and every d_j (checked)',
        'finite_parts': 'bookkeeping dependent (R3 vs R2 for the cross part; A booking V5 vs V5b) and exclude A\'s '
                        'L_hidden (span{V[P2], S3, S4}, values open, G09); all absorbed by Delta c_i',
        'd6_missing_from_C34': 'C (34) lacks + i kappa^2 a^2 d6 (H^3/a) d0 delta^D with d6 = (D-2)[d2 - (D-2) d1] '
                               '(residue 50/3); inherited from T10-4',
        'counterterms': 'C (40)-(42) correct; with V[P2] = H^2 d^2 (T10-4) they also remove d6; with the printed B (133) '
                        'a pole (50/3) K/(D-4) S6 survives',
        'renormalized_local_D4': {nm: r3['ren_corrected'][nm]['Dc_D4'] for nm in S if r3['ren_corrected'][nm]['Dc_D4'] != 0},
        'eq43_corrected': '-iM~^2_ren = i kappa^2 a^2 [Dc1 (Box^2 + 2 H^2 Box + 4 (H/a) d0 Box) + Dc2 (H^2 Box + 2 (H^3/a) d0)'
                          ' + Dc3 H^4 + Dc4 (H^2/a^2) Lap] delta^4 + Table I\' + Table II\' + Table III\''
                          ' + i kappa^2 (4 pi)^-2 a^2 [2 H^4] delta^4 ; Table I\' = 0 (T08-1, T12), Table II\' = T24 (R),'
                          ' Table III\' = T26 canonical with kappa~~^2 = kappa kappa~ = (D-2) kappa^2/(8(D-1)); the 2 H^4'
                          ' term is of Dc3 form (absorbable); no 9/40 term, no ln(aa\') term',
        'finite_local_bracket_corrected': CI.FINITE_LOCAL_CORRECTED,
        'table_weights_kappa2_units': {'I': sp.factor(CI.W_TABLE_I), 'II': 1, 'III': sp.factor(CI.W_TABLE_III)},
        'table_III_header': 'kappa~~^2 = kappa kappa~ (C v3 = Erratum item 3): correct (T18-1)',
        'table_I_factor': '-4 kappa~^2 (T04-1, T11-5), not +kappa~^2; moot because Table I\' = 0',
        'nonlocal_closed_form_D4': '-(kappa^2 H^8/(4pi)^4)[512 (aa\')^3/y^3 + 512 (aa\')^3/y^4 + 1920 (aa\')^2 (a-a\')^2/y^4]'
                                   ' (x != x\'; T27 (5)); canonical Phi_pp = 3328/y^4 - 512/y^3, Phi_ps = -1920/y^4,'
                                   ' Phi_ss = 0 (units kappa^2 H^8/(4pi)^4 times aa\'); physical frame: times aa\'',
        'erratum_items': {'1 (d1, d5)': 'fixed-by-erratum (confirmed exactly)', '1 (d2, d3, d4)': 'erratum-wrong',
                          '3': 'fixed-by-erratum (Appendix-A sentence, Table III header; row 1: T26-3)',
                          '2': 'owner T32; established here: the d_i cancel exactly against c_i = -d_i + Delta c_i, '
                               'so (43), (44), (56), (58) cannot depend on them'},
        'printed_vs_corrected_d': {i: {k: rows[i][k] for k in ('printed', 'V2', 'R3')} for i in range(1, 6)},
    }


def fmt(t):
    return '(%s, %s, %s)' % tuple(str(v) for v in t)


def main():
    targets = {i: laurent(P.TARGETS_C_d[i]) for i in range(1, 6)}
    print('=' * 112)
    print('(I) STEP CHECK WITH THE PRINTED INPUTS')
    print('Paper C (35)-(39) printed [v3 = Erratum (1)-(5)], Laurent (pole, finite rational, gamma coeff):')
    for i in range(1, 6):
        print('  d%d  C printed  %s' % (i, fmt(targets[i])))
    print()
    res = {}
    for variant in ('closed', 'expansions', 'C_like'):
        res[variant] = assemble(default_inputs(variant))
        print('Derived with input variant %-11s (s_A = -1, w = 8(D-1)/(D-2)):' % variant)
        for i in range(1, 6):
            t = res[variant]['d'][i]
            ok = [sp.simplify(t[j] - targets[i][j]) == 0 for j in range(3)]
            print('  d%d  derived %-40s  match(pole,fin,gamma) = %s' % (i, fmt(t), ok))
        print('  (42): d5 - 2(D-2) d1 ->', fmt(res[variant]['rel42']))
        print()
    print('Propagation variants of the printed-input step (closed forms unless stated):')
    for label, mod in (('s_A = +1', {'s_A': sp.Integer(1)}),
                       ('w = 1 (B cross d_i as printed, kt^2 normalization)', {'w': sp.Integer(1)}),
                       ('w = (8(D-1)/(D-2))^2 (the factor of B (165))', {'w': W8**2})):
        inp = default_inputs('closed')
        inp.update(mod)
        rv = assemble(inp)
        print('  %s:' % label)
        for i in range(1, 6):
            print('     d%d %s' % (i, fmt(rv['d'][i])))
    r = res['closed']
    print('Finite local bracket i kappa^2 (4pi)^-2 a^2 [...] delta^4 from the printed inputs (C (34) = (43) = (11)):')
    for k, v in r['finite_local'].items():
        print('  %-8s derived %-6s printed %-6s %s' % (k, v, P.TARGETS_C_finite_local[k],
                                                    'OK' if sp.simplify(v - P.TARGETS_C_finite_local[k]) == 0 else 'DIFF'))
    print('Renormalized local structure with the printed vertices B (132)-(136), D = 4 (compare C (43) = (11)):')
    for k, v in r['ren_local_D4'].items():
        tgt = P.TARGETS_C_ren_local[k]
        print('  %-16s derived %-26s printed %-12s %s' % (k, v, tgt, 'OK' if sp.simplify(v - tgt) == 0 else 'DIFF'))
    print('Appendix A: kt^2/kappa^2 =', r['appA']['kt2_over_kappa2'], '; ktt^2/kappa^2 =', r['appA']['ktt2_over_kappa2'],
          '(printed:', P.TARGETS_C_appA['kt2_over_kappa2'], ',', P.TARGETS_C_appA['ktt2_over_kappa2'], ')')
    for name, key in (('I', 'TARGETS_C_TableI'), ('II', 'TARGETS_C_TableII'), ('III', 'TARGETS_C_TableIII')):
        tg = getattr(P, key)['rows']
        dr = r['tables'][name]['rows']
        diffs = [k + 1 for k in range(len(tg)) if sp.simplify(tg[k] - dr[k]) != 0]
        print('Table %-3s rows differing between printed C and its source (A IV / B VI / B X):' % name, diffs)

    print()
    print('=' * 112)
    print('(II) SEQUENTIAL PASS: CORRECTED INPUTS')
    rows, cor = compare()
    for rep in ('R3', 'R2'):
        out = cor[rep]
        print('  cross representation %s; A booking V5 (L_hidden not included); kinetic bookkeeping (L)' % rep)
        for nm in S:
            L = out['laurent'][nm]
            if any(x != 0 for t in L.values() for x in t):
                print('     %-3s %-14s A %-22s K %-28s X %-26s | total %s' % (
                    nm, CI.C_LABEL[nm], fmt(L['A']), fmt(L['K']), fmt(L['X']), fmt(L['tot'])))
        print('     exact relations d5 = 2(D-2)d1, d6 = (D-2)[d2-(D-2)d1] per part:', out['relations'])
        print('     gamma rule (gamma coefficient = -residue/2) for all parts:', out['gamma_rule'])
        print('     renormalization, vertices ADDED, V[P2] = H^2 d^2, C (40)-(41):')
        for nm in S:
            rr = out['ren_corrected'][nm]
            if rr['pole'] != 0 or rr['finite'] != (0, 0) or rr['Dc'] != 0:
                print('        %-3s pole %s ; finite (non-Dc) %s ; Dc part %s -> D=4: %s' % (
                    nm, rr['pole'], rr['finite'], rr['Dc'], rr['Dc_D4']))
        left = {nm: out['ren_printed133'][nm]['pole'] for nm in S if out['ren_printed133'][nm]['pole'] != 0}
        print('     with the printed B (133) c2 vertex: left poles', left)
    print()
    print('  Comparison per Paper C coefficient [Laurent (pole, finite, gamma); finite parts bookkeeping dependent]:')
    for i in range(1, 6):
        rr = rows[i]
        print('  d%d  printed C %-40s gamma rule holds: %s' % (i, fmt(rr['printed']), rr['gamma_rule_printed']))
        print('      step V1 (printed closed forms)  %s' % fmt(rr['V1']))
        print('      step V2 (printed expansions)    %s' % fmt(rr['V2']))
        if i == 3:
            print('      step CL (C-like B inputs)       %s' % fmt(rr['CL']))
        print('      corrected R3 (+A V5)            %s' % fmt(rr['R3']))
        print('      corrected R2 (+A V5)            %s' % fmt(rr['R2']))
        print('      NEW (printed - V2) %s ; %s INHERITED (V2 - corrected R3) %s' % (
            fmt(rr['new_vs_V2']), ('printed - CL %s ;' % fmt(rr['new_vs_CL'])) if i == 3 else '',
            fmt(rr['inherited_V2_minus_R3'])))
    print('  d6 (H^3/a) d0: not printed in C (34); corrected R3 %s ; R2 %s ; T10-4 estimate from printed C d1, d2: %s' % (
        fmt(rows['d6']['R3']), fmt(rows['d6']['R2']), fmt(rows['d6']['from_printed_C_d1_d2'])))
    print()
    print('  Finite local bracket of C (34) = (43) = (11), coefficients of i kappa^2 (4pi)^-2 a^2 [...] delta^4:')
    for k in ('H2Box_L', 'H3d0', 'H3d0_L', 'H4', 'H4_L', 'H2Lap_L'):
        print('     %-8s printed %-6s corrected %-4s  [%s]' % (k, P.TARGETS_C_finite_local[k], CI.FINITE_LOCAL_CORRECTED[k],
                                                          CI.FINITE_LOCAL_SOURCES[k]))
    print('  Renormalized Delta c structure at D = 4 (inside i kappa^2 a^2 (...) delta^4), corrected vs printed (43):')
    r3 = cor['R3']['ren_corrected']
    for nm, key in (('S1', 'Box2'), ('S2', 'H2Box'), ('S3', 'H4'), ('S4', 'H2Lap_over_a2'), ('S5', 'H_over_a_d0Box'),
                    ('S6', None)):
        print('     %-14s corrected %-22s printed %s' % (CI.C_LABEL[nm], r3[nm]['Dc_D4'],
                                                        P.TARGETS_C_ren_local[key] if key else '0 (no such term)'))
    print('  Table weights in kappa^2 units: I', sp.factor(CI.W_TABLE_I), '-> D=4:', CI.W_TABLE_I.subs(D, 4),
          '(C: +kappa~^2 -> 1/144); II 1; III', sp.factor(CI.W_TABLE_III), '-> D=4:', CI.W_TABLE_III.subs(D, 4),
          '(C v3: kappa~~^2 -> 1/12)')
    print('  Table I\' = 0 (null combination); Table II\' = T24 (R), %d rows; Table III\' = T26 canonical, %d rows' % (
        len(CI.TABLE_II_CORR), len(CI.TABLE_III_CORR['canonical'])))
    print()
    co = corrected_outputs((rows, cor))
    print('corrected_outputs():')
    for k, v in co.items():
        print('  %s: %s' % (k, v))


if __name__ == '__main__':
    main()
