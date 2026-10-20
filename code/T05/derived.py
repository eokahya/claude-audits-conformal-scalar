"""derived.py -- T05 targets recomputed from an inputs dictionary (assemble).

Purpose
    Recompute, from the inputs of task T05, the spatial derivative table (76),
    the coefficients of (77), the operator form (78) = Table V, the
    nabla^4-sector contributions of (91) [f_gamma1(2a,2c), f_eps1(2a,2c),
    f_zeta(2a,2c)], the redundancies (85), (89), and the mass dimension /
    conformal weight of the eleven external operators (80)-(90); compare with
    the printed targets of printed_inputs.PRINTED_TARGETS.

    assemble(inputs) takes a dictionary with (all optional, defaults from
    printed_inputs.INPUTS or from the derivation of (76) from (33)):
        'D'          dimension symbol
        'dy'         dict of spatial y-derivative coefficients in units of H^2 a a'
                     {'g1': dy/dx^i / (H^2aa' dx_i), 'g2': dy/dx'^j / (H^2aa' dx_j),
                      'h1': d2y/dx^i dx^j / (H^2aa' eta_ij), 'h2': d2y/dx^i dx'^j / (H^2aa' eta_ij),
                      'h3': d2y/dx'^i dx'^j / (H^2aa' eta_ij)}
        'k79_1','k79_2'  coefficients of (79)
        'C2a','C2c'  coefficients of (66)/(67)
    and returns a dictionary of derived targets, so that a corrected input can
    be propagated by calling assemble again.

Method
    Identity (74) (derived in the notes, verified in check_74_pointwise.py) is
    contracted with rho=sigma=i, alpha=beta=j:  the 4th and 3rd derivatives of
    y vanish; T2 -> h1 h3 (D-1)^2 + 2 h2^2 (D-1); T3 -> (4 g1 h2 g2 + g1^2 h3 (D-1)
    + g2^2 h1 (D-1)) |dx|^2; then (79) with grad.grad' = -nabla^2 converts
    |dx|^2 I[F'A'''].  The y-derivatives are recomputed from (33) with sympy.

Expected result
    Agreement with (76), (77) line 1-2, (78), Table V entries, Tables XII/XVI/XIX
    (2a),(2c) entries; disagreement with the last line of (77) [8(D^2-1) vs
    4(D^2-1)], with the Table V row label 'delta' (must be zeta), with the
    H^2 in the Table XV caption, and (added in the verification pass) with the
    (a+a)^2 of the Table XIV caption, which must be (a+a')^2 by (85).

Sequential pass
    assemble(which='corrected') uses printed_inputs.CORRECTED_INPUTS (ledger
    T04-1: overall factor -4 kappa~^2; T04-2: C1c, C3c).  Only the (91) prefactor
    and the C-list of (91) change; the nabla^4 sector (C2a, C2c only) does not.
    corrected_outputs() returns the T05 results for later tasks.

Runtime
    a few seconds.
"""
import sympy as sp
import printed_inputs as PI

D = PI.D
J12, J23, J33, I4 = PI.J12, PI.J23, PI.J33, PI.I4
J12c, J23c, J33c, I4c = PI.J12c, PI.J23c, PI.J33c, PI.I4c


def dy_from_33(Dn=None):
    """spatial derivatives of y = aa'H^2(|dx|^2 - deta^2), in units of H^2 a a' (from A (33))."""
    Hs, a, ap = sp.symbols('H a ap', positive=True)
    x1, x2, xp1, xp2, t = sp.symbols('x1 x2 xp1 xp2 t', real=True)
    y = a * ap * Hs**2 * ((x1 - xp1)**2 + (x2 - xp2)**2 - t**2)
    u = Hs**2 * a * ap
    return {'g1': sp.simplify(sp.diff(y, x1) / (u * (x1 - xp1))),
            'g2': sp.simplify(sp.diff(y, xp1) / (u * (x1 - xp1))),
            'h1': sp.simplify(sp.diff(y, x1, x1) / u), 'h2': sp.simplify(sp.diff(y, x1, xp1) / u),
            'h3': sp.simplify(sp.diff(y, xp1, xp1) / u),
            'h_offdiag': sp.simplify(sp.diff(y, x1, x2) / u), 'third': sp.diff(y, x1, x1, xp1)}


CKEYS = ('C1a', 'C2a', 'C3a', 'Cb', 'C1c', 'C2c', 'C3c')


def default_inputs(which='printed'):
    src = PI.as_dict(which)
    inp = {'D': D, 'dy': dy_from_33(), 'k79_1': src['k79_1'], 'k79_2': src['k79_2'],
           'prefactor_66': src['prefactor_66']}
    inp.update({k: src[k] for k in CKEYS})
    return inp


def assemble(inputs=None, which='printed'):
    """which = 'printed' or 'corrected' selects the default input set; 'inputs' overrides entries."""
    inp = default_inputs(which)
    if inputs: inp.update(inputs)
    Dd = inp['D']; g = inp['dy']
    g1, g2, h1, h2, h3 = g['g1'], g['g2'], g['h1'], g['h2'], g['h3']
    out = {}
    out['76'] = {'dy_dxi': g1, 'dy_dxpj': g2, 'd2y_dxidxj': h1, 'd2y_dxidxpj': h2,
                 'trace_unprimed': h1 * (Dd - 1), 'trace_primed': h3 * (Dd - 1)}
    T2 = sp.factor(h1 * h3 * (Dd - 1)**2 + 2 * h2**2 * (Dd - 1))         # x (H^2aa')^2
    T3 = sp.factor(4 * g1 * h2 * g2 + g1**2 * h3 * (Dd - 1) + g2**2 * h1 * (Dd - 1))  # x (H^2aa')^3 |dx|^2
    out['77_T2'] = T2; out['77_T3'] = T3
    # (79): aa'H^2|dx|^2 f = k1 I[f] + k2 (grad.grad')/(aa'H^2) I^2[f],  grad.grad' = -nabla^2
    k1, k2 = inp['k79_1'], inp['k79_2']
    rowsA = {'zeta': I4,
             'gamma1': sp.factor(T2 * (J12 + J23) + T3 * k1 * J23),
             'eps1': sp.factor(-k2 * T3 * J33)}
    out['78'] = rowsA
    out['TableV'] = rowsA          # row labels follow from (90): nabla^4 = zeta
    sub = {J12: J12c, J23: J23c, J33: J33c, I4: I4c}
    out['91_nabla4_sector'] = {op: sp.factor(inp['C2a'] * e + inp['C2c'] * e.subs(sub)) for op, e in rowsA.items()}
    # (91): same overall factor as (66); f_X = sum_s C_s f_X(s) with the seven C's of (66)/(67)
    out['91_prefactor'] = inp['prefactor_66']
    out['91_C'] = {k: sp.factor(inp[k]) for k in CKEYS}
    C = out['91_C']
    out['flat_relations'] = {'C1a+C1c': sp.factor(C['C1a'] + C['C1c']), 'C2a+C2c': sp.factor(C['C2a'] + C['C2c']),
                             '-[2(C3a+C3c)-Cb]/2': sp.factor(-(2 * (C['C3a'] + C['C3c']) - C['Cb']) / 2)}
    out['TableXII_2a_2c'] = {'2a': rowsA['gamma1'], '2c': rowsA['gamma1'].subs(sub)}
    out['TableXVI_2a_2c'] = {'2a': rowsA['eps1'], '2c': rowsA['eps1'].subs(sub)}
    out['TableXIX_2a_2c'] = {'2a': rowsA['zeta'], '2c': rowsA['zeta'].subs(sub)}
    # operators: redundancies
    a, ap, H, Lap = sp.symbols('a ap H Lap')
    g1o, g2o, g3o = (a * ap)**2 * H**4, a * ap * (a**2 + ap**2) * H**4, a * ap * (a + ap)**2 * H**4
    e1o, e2o, e3o = a * ap * H**2 * Lap, (a**2 + ap**2) * H**2 * Lap, (a + ap)**2 * H**2 * Lap
    out['85_gamma3_minus_2g1_g2'] = sp.expand(g3o - 2 * g1o - g2o)
    out['89_eps3_minus_2e1_e2'] = sp.expand(e3o - 2 * e1o - e2o)
    # Table XIV caption as printed, aa'(a+a)^2 H^4, versus (85) (verification pass)
    out['TableXIV_caption_minus_gamma3'] = sp.factor(sp.expand(a * ap * (a + a)**2 * H**4 - g3o))
    # (mass dimension, conformal weight) with [H]=1,[nabla]=1,[Box]=2; weight: a->a/lam, nabla->nabla/lam, Box,H inert
    md = {'a': (0, -1), 'H': (1, 0), 'nabla': (1, -1), 'Box': (2, 0)}
    def dimw(mono):
        m = sum(md[k][0] * n for k, n in mono.items()); w = sum(md[k][1] * n for k, n in mono.items())
        return (m, w)
    ops = {'alpha': {'a': 4, 'Box': 2}, 'beta1': {'a': 4, 'H': 2, 'Box': 1}, 'beta2': {'a': 4, 'H': 2, 'Box': 1},
           'gamma1': {'a': 4, 'H': 4}, 'gamma2': {'a': 4, 'H': 4}, 'gamma3': {'a': 4, 'H': 4},
           'delta': {'a': 2, 'nabla': 2, 'Box': 1}, 'eps1': {'a': 2, 'H': 2, 'nabla': 2},
           'eps2': {'a': 2, 'H': 2, 'nabla': 2}, 'eps3': {'a': 2, 'H': 2, 'nabla': 2}, 'zeta': {'nabla': 4},
           'delta_TableXV_caption': {'a': 2, 'H': 2, 'nabla': 2, 'Box': 1},
           'LHS_nabla4_on_FA': {'nabla': 4}}
    out['op_dims'] = {k: dimw(v) for k, v in ops.items()}
    return out


def compare(out):
    P = PI.PRINTED_TARGETS
    rows = []
    def cmp(name, derived, printed):
        ok = sp.simplify(sp.sympify(derived) - sp.sympify(printed)) == 0
        rows.append((name, derived, printed, 'agree' if ok else 'DIFFER'))
    for k in ('dy_dxi', 'dy_dxpj', 'd2y_dxidxj', 'd2y_dxidxpj', 'trace_unprimed', 'trace_primed'):
        cmp('(76) ' + k, out['76'][k], P['76']['expr'][k])
    cmp('(77) line 1, T2 coefficient', out['77_T2'], P['77_line1_T2']['expr'])
    cmp('(77) line 2, T3 coefficient', out['77_T3'], P['77_line2_T3']['expr'])
    cmp('(77) last line, T2 coefficient', out['77_T2'], P['77_last_T2']['expr'])
    cmp('(77) last line, T3 coefficient', out['77_T3'], P['77_last_T3']['expr'])
    for k in ('zeta', 'gamma1', 'eps1'):
        cmp('(78) ' + k, out['78'][k], P['78']['expr'][k])
    cmp('Table V row gamma1', out['TableV']['gamma1'], P['TableV']['expr']['gamma1'])
    cmp('Table V row eps1', out['TableV']['eps1'], P['TableV']['expr']['eps1'])
    cmp('Table V entry I4[FA4] (printed under label delta)', out['TableV']['zeta'], P['TableV']['expr']['delta'])
    rows.append(('Table V label of the I4[FA4] row', 'zeta (= nabla^4, (90))', 'delta', 'DIFFER (label)'))
    for T in ('TableXII_2a_2c', 'TableXVI_2a_2c', 'TableXIX_2a_2c'):
        for k in ('2a', '2c'):
            cmp('%s %s' % (T, k), out[T][k], P[T]['expr'][k])
    cmp('(91) overall prefactor', out['91_prefactor'], P['91_prefactor']['expr'])
    cmp('(85) gamma3 - 2gamma1 - gamma2', out['85_gamma3_minus_2g1_g2'], 0)
    cmp('(89) eps3 - 2eps1 - eps2', out['89_eps3_minus_2e1_e2'], 0)
    cmp("Table XIV caption aa'(a+a)^2H^4 minus (85)", out['TableXIV_caption_minus_gamma3'], 0)
    for k, v in out['op_dims'].items():
        rows.append(('dims (mass, weight) ' + k, v, 'required (4, -4)', 'agree' if v == (4, -4) else 'DIFFER'))
    return rows


def corrected_outputs():
    """T05 corrected outputs (sequential pass), machine-readable, for T06-T08, T11, T12, G01."""
    R = assemble(which='corrected')
    return {
        'identity_74': 'confirmed as printed (naive; also distributional in dim reg, see notes); weights (1;2,2,1,2;4,1,1), weight-1/2 symmetrization',
        'integration_constants': 'IBP-consistent antiderivatives, I[y^s] = y^(s+1)/(s+1)',
        '77_last_line_T2': R['77_T2'], '77_last_line_T3': R['77_T3'],          # 4(D^2-1), 16(D+1)  (printed 8(D^2-1))
        'TableV': {'zeta': R['78']['zeta'], 'gamma1': R['78']['gamma1'], 'eps1': R['78']['eps1']},
        'operators': "alpha=(aa')^2 Box^2, beta1=(aa')^2H^2Box, beta2=aa'(a^2+a'^2)H^2Box, gamma1=(aa')^2H^4, "
                     "gamma2=aa'(a^2+a'^2)H^4, gamma3=aa'(a+a')^2H^4=2gamma1+gamma2, delta=(a^2+a'^2)nabla^2Box, "
                     "eps1=aa'H^2nabla^2, eps2=(a^2+a'^2)H^2nabla^2, eps3=(a+a')^2H^2nabla^2=2eps1+eps2, zeta=nabla^4",
        '91_prefactor': R['91_prefactor'],                                    # -4 kappa~^2 (printed -kappa~^2, ledger T04-1)
        '91_C': R['91_C'],                                                    # C1c, C3c per ledger T04-2
        '91_nabla4_sector': R['91_nabla4_sector'],
        'flat_relations': R['flat_relations'],
    }


if __name__ == '__main__':
    out = assemble()
    print('derived y-derivatives from (33):', dy_from_33())
    print('nabla^4 sector of (91):')
    for k, v in out['91_nabla4_sector'].items():
        print('   %-7s %s' % (k, v))
    print()
    for name, d, p, verdict in compare(out):
        print('%-52s derived: %-34s printed: %-34s %s' % (name, d, p, verdict))
    # sequential pass: corrected inputs (ledger T04-1, T04-2)
    outc = assemble(which='corrected')
    print('\nSEQUENTIAL PASS: assemble with CORRECTED_INPUTS (ledger T04-1, T04-2)')
    changed = [k for k in outc if str(outc[k]) != str(out[k])]
    print('   entries that change relative to the printed-input run:', changed)
    for name, d, p, verdict in compare(outc):
        if verdict != 'agree':
            print('   %-52s derived: %-34s printed: %-34s %s' % (name, d, p, verdict))
    print('   (91) prefactor: printed-input run %s, corrected run %s  -> inherited from ledger T04-1'
          % (out['91_prefactor'], outc['91_prefactor']))
    print('   flat relations, printed C:', out['flat_relations'])
    print('   flat relations, corrected C:', outc['flat_relations'])
    assert outc['91_nabla4_sector'] == out['91_nabla4_sector']
    assert len(set(outc['flat_relations'].values())) == 1
    print('   nabla^4 sector of (91) unchanged by the corrections: True')
    # propagation demo: the variant in which (77) last line is taken at face value (T2 -> 8(D^2-1))
    print('\nVariant: if the printed 8(D^2-1) of (77) were used, gamma1 row would be',
          sp.factor(8 * (D**2 - 1) * (J12 + J23) + 16 * (D + 1) * PI.INPUTS['k79_1']['expr'] * J23),
          '(differs from printed (78))')
