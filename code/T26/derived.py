"""derived.py -- T26 derived targets: Table X of Paper B (finite nonlocal cross terms at D = 4) and the finite part of (158),
with assemble(inputs) so that corrected inputs can be propagated.  First draft (printed inputs, V0) and sequential pass
(our corrected inputs: T09-2, T18-1, T19, T20-1, T22 R2/R3, plus the dropped f_zeta logarithm found here, T26-2).

Paper B = arXiv:1704.05880v3.  Printed inputs: printed_inputs.py; corrected inputs: corrected_inputs.py.  Table X and (158) are
used only in compare()/classify() (printed_targets.py).

Method (the hand derivation of notes/chapters/T26.tex, coded)
  1. Each Total: f_X = PREF [cp1 (1/y)^(D+1) + c0 (1/y)^D + c1 (1/y)^(D-1) + c2 (1/y)^(D-2)] + PREF (G1/g) h0 y^(-D/2)
                       + (H^4/pi^4) [e/y + t ln(y)/y + logy0 ln y]      (PREF = H^(2D-4) pi^-D Gamma(D/2-1)^2 -> H^4/pi^4).
  2. (1/y)^(D-k) = [delta terms] + NL_k + O(D-4), NL_k = sum_j Bx^j [lamc L + omc W], Bx = Box/H^2, L = ln(x)/x, W = 1/x.
     NL_2, NL_1 = printed (145), (146); NL_0 = Bx NL_1/24 ((139); = T09-2's corrected (147), default 'recomposed') or the
     printed (147) ('printed'); NL_{-1} = (Bx + 4) NL_0/48  ((1/y)^(D+1) = [Bx + D](1/y)^D/(2D(D+2)), exact).
     The h0 slot y^(-D/2) -> 1/y^2 = W^2/16 is kept as a function (it occurs only as gamma1 - gamma2/2, prop. to (a-a')^2,
     locally integrable; T22, T25): those W^2 entries of the (aa')^3 H^4 and (aa')^2(a^2+a'^2) H^4 rows must be used together.
     Units U = H^4/(4pi)^4: (H^4/pi^4) = 256 U.
  3. X|_{D=4} split into a-structures with (95), (99); row key (astructure, nBox, nLap) = astructure Box^nBox Lap^nLap
     H^(4 - 2 nBox - 2 nLap).
  4. Table X = cN [finite nonlocal part of sum_X X f_X] + Table II; cN = +1 (tables and (158); T20-1).

assemble(inputs) -> dict(rows, by_X, by_src); inputs may override 'totals', 'operators', 'nonlocal', 'N0', 'tableII', 'cN',
'order'.  Defaults = printed inputs (first draft V0).  corrected_inputs_dict(rep) gives the sequential-pass inputs.
Running `python3 derived.py` prints the first-draft sections, then the sequential pass: corrected Table X in R2, R3 and the
canonical representation, the row comparison (printed / V0 / corrected) with the new / inherited split, (158), and the
corrected outputs.  Expected output: expected_output/derived.txt.  Runtime ~1 min (canonical forms).
"""
import sympy as sp
import printed_inputs as PI
import printed_targets as PT
import corrected_inputs as CI

D, x = PI.D, PI.x
R = sp.Rational
lam, om, lnx = sp.log(x)/x, 1/x, sp.log(x)
Lsym = sp.Symbol('Lsym')


# ------------------------------------------------------------------------------------------------ building blocks
def nonlocal_D4(nl_in=None, N0='recomposed'):
    """{k: {j: G_kj(x)}}: units U per unit coefficient of (H^4/pi^4)(1/y)^(D-k), i.e. 256 * NL_k at D = 4; k = -1..2."""
    nl = nl_in or PI.NONLOCAL_PRINTED
    G = {}
    for k, d in nl.items():
        G[k] = {}
        for j, (cl, co) in d.items():
            G[k][j] = sp.expand(256*(PI.at4(cl)*lam + PI.at4(co)*om))
    if N0 == 'recomposed':
        # (139): (1/y)^D = Bx (1/y)^(D-1) / (2 (D-1) D) -> factor 1/24 at D = 4 (exact in D, no delta term); = T09-2
        G[0] = {j + 1: sp.expand(g/24) for j, g in G[1].items()}
    elif N0 != 'printed':
        raise ValueError(N0)
    # (1/y)^(D+1) = [Bx + D] (1/y)^D / (2 D (D+2))  (exact; T22 (4), T25)  -> (Bx + 4)/48 at D = 4
    Gm = {}
    for j, g in G[0].items():
        Gm[j + 1] = sp.expand(Gm.get(j + 1, 0) + g/48)
        Gm[j] = sp.expand(Gm.get(j, 0) + 4*g/48)
    G[-1] = {j: g for j, g in Gm.items() if g != 0}
    return G


_POW = ((-1, 'cp1'), (0, 'c0'), (1, 'c1'), (2, 'c2'))


def _finite_terms(t):
    """D = 4 non-localized terms of one Total, units U: h0 slot (W^2), 1/y slot, ln(y)/y, ln y (constant ln 4 dropped)."""
    h0, e, tt, l0 = (sp.sympify(t.get(k, 0)) for k in ('h0', 'e', 't', 'logy0'))
    out = {}
    if h0 != 0:
        out['h0'] = sp.expand(16*CI.G1G_4*PI.at4(h0)*om**2)        # 256 (G1/g) h0 / y^2, 1/y^2 = W^2/16
    if e != 0:
        out['e'] = sp.expand(64*e*om)                               # 256 e/y, 1/y = W/4
    if tt != 0:
        out['t'] = sp.expand(64*tt*(lam + 2*sp.log(2)*om))          # 256 t ln(y)/y
    if l0 != 0:
        out['logy0'] = sp.expand(256*l0*lnx)                        # 256 logy0 ln y; ln 4 is analytic (dropped)
    return out


def total_rep(t, G):
    """D = 4 finite nonlocal representation of one Total: {j: g_j(x)} meaning sum_j Bx^j g_j, units U."""
    rep = {}
    for src, d in total_rep_by_source(t, G).items():
        for j, g in d.items():
            rep[j] = rep.get(j, 0) + g
    return {j: sp.expand(g) for j, g in rep.items() if sp.expand(g) != 0}


def total_rep_by_source(t, G):
    """Same as total_rep, split by source: 'cp1', 'c0', 'c1', 'c2', 'h0', 'e', 't', 'logy0'."""
    out = {}
    for k, key in _POW:
        ck = PI.at4(t.get(key, 0))
        if ck != 0:
            out[key] = {j: sp.expand(ck*g) for j, g in G[k].items()}
    for key, g in _finite_terms(t).items():
        out[key] = {0: g}
    return out


DEFAULT_INPUTS = {'totals': PI.TOTALS, 'operators': PI.OPERATORS_D4, 'nonlocal': PI.NONLOCAL_PRINTED,
                  'N0': 'recomposed', 'tableII': PI.TABLE_II, 'cN': 1, 'order': PI.ORDER_X}


def assemble(inputs=None):
    """Recompute Table X (and its decompositions) from an inputs dictionary; see the module docstring."""
    inp = dict(DEFAULT_INPUTS)
    inp.update(inputs or {})
    G = nonlocal_D4(inp['nonlocal'], inp['N0'])
    cN = inp['cN']
    rows, byX, bysrc = {}, {}, {}
    for X in inp['order']:
        sgn = cN.get(X, 1) if isinstance(cN, dict) else cN
        byX[X] = {}
        for src, rep in total_rep_by_source(inp['totals'][X], G).items():
            bysrc[(X, src)] = {}
            for (astr, nb, nl, w) in inp['operators'][X]:
                for j, g in rep.items():
                    key = (astr, nb + j, nl)
                    c = sp.expand(sgn*w*g)
                    rows[key] = sp.expand(rows.get(key, 0) + c)
                    byX[X][key] = sp.expand(byX[X].get(key, 0) + c)
                    bysrc[(X, src)][key] = sp.expand(bysrc[(X, src)].get(key, 0) + c)
    byX['TableII'] = {}
    for key, g in inp['tableII'].items():
        rows[key] = sp.expand(rows.get(key, 0) + g)
        byX['TableII'][key] = sp.expand(g)
    rows = {k: v for k, v in rows.items() if v != 0}
    return dict(rows=rows, by_X=byX, by_src=bysrc)


def corrected_inputs_dict(rep='R2', dropped_logs=True, **over):
    """Sequential-pass inputs: corrected Totals (T22 R2 or R3), corrected (147) (T09-2), corrected Table II (T19),
    cN = +1 (T20-1); dropped_logs adds the y^0 logarithm of f_zeta (T26-2; R2 only)."""
    if rep == 'R2':
        tot = CI.TOTALS_R2 if dropped_logs else CI.TOTALS_R2_NOLOG
    elif rep == 'R3':
        tot = CI.TOTALS_R3
    else:
        raise ValueError(rep)
    d = {'totals': tot, 'N0': CI.N0_CORR, 'tableII': CI.TABLE_II_CORR, 'cN': CI.CN_CORR}
    d.update(over)
    return d


def eq158_finite(inputs=None):
    """Finite nonlocal part of beta1 f_beta1 (the last line of (158)), units H^4/(4pi)^4."""
    inp = dict(inputs or {})
    inp.update(order=['beta1'], tableII={})
    return assemble(inp)['rows']


# ------------------------------------------------------------------------------------------------ the direct kernel
Yc = sp.Symbol('Y', positive=True)
PHI_DIRECT = {'pp': -1536*(Yc + 4)/Yc**4, 'ps': sp.Integer(0), 'ss': sp.Integer(0)}   # units N^2 = H^4/(4pi)^4, per kappa kappa~
CLOSED_FORM = ("-iM~^2_3pt,cross(x;x') = -1536 kappa kappa~ H^8/(4pi)^4 (aa')^3 (y+4)/y^4 "
               "= -(6 kappa kappa~/pi^4) [H^2/Dx^6 + 4/(aa' Dx^8)]   (x != x', D = 4, rescaled frame; kappa kappa~ = kappa^2/12)")


def canonical_rows():
    """The (aa')^3-only localized representation of the direct kernel: Phi_pp = -24 (W^3 + W^4) (units U) localized directly,
    W^4 -> NL_0, W^3 -> NL_1/4 (at D = 4 these equal 256/y^4, 256/y^3 pointwise)."""
    G = nonlocal_D4(N0='recomposed')        # pointwise G[0] = W^4, G[1] = 4 W^3, G[2] = 16 W^2 (units U)
    rows = {}
    for coef, k in ((-24, 0), (-6, 1)):          # -24 W^4 = -24 G[0] ;  -24 W^3 = -6 G[1]
        for j, g in G[k].items():
            rows[('p3', j, 0)] = sp.expand(rows.get(('p3', j, 0), 0) + coef*g)
    return {k: v for k, v in rows.items() if v != 0}


# ------------------------------------------------------------------------------------------------ bookkeeping
def coeffs(expr):
    """{'lam': c, 'om': c, 'W2': c, 'lnx': c, '1': c, others}: expr = c_lam ln(x)/x + c_om/x + c_W2/x^2 + c_lnx ln x + ..."""
    e = sp.expand(sp.expand_log(sp.sympify(expr), force=True))
    if e == 0:
        return {}
    e = sp.expand(e.subs(sp.log(x), Lsym))
    P = sp.Poly(sp.expand(e*x**2), Lsym, x)
    out = {}
    names = {(1, 1): 'lam', (0, 1): 'om', (0, 0): 'W2', (1, 2): 'lnx', (0, 2): '1'}
    for (i, k), c in P.terms():
        name = names.get((i, k), 'L^%d x^%d' % (i, k - 2))
        c = sp.nsimplify(sp.simplify(c), [sp.log(2)]) if c.has(sp.log(2)) else sp.nsimplify(c)
        if c != 0:
            out[name] = c
    return out


def fmt(expr):
    c = coeffs(expr)
    if not c:
        return '0'
    order = ['lnx', 'lam', 'om', 'W2', '1']
    names = {'lam': ' ln(x)/x', 'om': '/x', 'W2': '/x^2', 'lnx': ' ln(x)', '1': ''}
    keys = sorted(c, key=lambda k: order.index(k) if k in order else 99)
    return ' + '.join('(%s)%s' % (c[k], names.get(k, ' ' + k)) for k in keys)


def label(key):
    astr, nb, nl = key
    hp = 4 - 2*nb - 2*nl
    s = PI.ASTRUCT_TEXT[astr]
    if hp > 0:
        s += ' H^%d' % hp
    if nl:
        s += ' Lap' + ('^%d' % nl if nl > 1 else '')
    if nb:
        s += ' Box' + ('^%d' % nb if nb > 1 else '')
    if hp < 0:
        s += '/H^%d' % (-hp)
    return s


_AORDER = ['p3', 'p2s', 'p2', 'p1s', 'p1']


def all_keys(*dicts):
    keys = list(PT.TABLE_X_ORDER)
    extra = set()
    for d in dicts:
        extra |= {k for k in d if k not in keys}
    keys += sorted(extra, key=lambda k: (_AORDER.index(k[0]), k[2], -k[1]))
    return keys


def compare(rows, printed=PT.TABLE_X):
    res = {}
    for k in all_keys(rows, printed):
        dv, pv = sp.expand(rows.get(k, 0)), sp.expand(printed.get(k, 0))
        res[k] = (dv, pv, sp.expand(pv - dv))
    return res


def lambda_content(rows, exclude_tableII=None):
    """Per family (astructure, nLap): sum_n 2^n [coefficient of ln(x)/x in the Bx^n row] (Table II entries removed first).
    Must vanish for rows built from Totals with no ln(y)/y term (Bx^n L = 2^n L + pure powers at x != x')."""
    fam = {}
    for (astr, nb, nl), g in rows.items():
        g2 = sp.expand(g - (exclude_tableII or {}).get((astr, nb, nl), 0))
        c = coeffs(g2).get('lam', 0)
        fam[(astr, nl)] = fam.get((astr, nl), 0) + 2**nb*c
    return fam


def variants():
    import variants_inputs as VI
    return {
        'V0 printed Totals + printed Table II, cN=+1 (first draft)': {},
        'V1 = V0 with cN = -1 (literal sign of (130))': dict(cN=-1),
        'V2 = V0 with Table II from the printed (112) in y-calculus': dict(tableII=VI.TABLE_II_Y),
        'V3 = V0 with the corrected Table II (T19)': dict(tableII=CI.TABLE_II_CORR),
        'V7 = V0 with the delta and zeta Totals entering with cN = -1': dict(cN={'delta': -1, 'zeta': -1}),
        'V8 = V0 with the Table XXV constant +304 (T25 reading)': dict(totals=VI.TOTALS_GAMMA2_304),
        'C-R2 corrected inputs, representation R2 (PRIMARY)': corrected_inputs_dict('R2'),
        'C-R2n = C-R2 without the dropped f_zeta logarithm': corrected_inputs_dict('R2', dropped_logs=False),
        'C-R2p = C-R2 with the printed (147) for (1/y)^D, (1/y)^(D+1)': corrected_inputs_dict('R2', N0='printed'),
        'C-R3 corrected inputs, representation R3': corrected_inputs_dict('R3'),
    }


def classify():
    """Row-by-row: printed, V0 (printed inputs), corrected R2, canonical; new = printed - V0, inherited = V0 - R2."""
    V0 = assemble()['rows']
    R2 = assemble(corrected_inputs_dict('R2'))['rows']
    CR = canonical_rows()
    out = []
    for i, k in enumerate(all_keys(R2, CR, PT.TABLE_X), 1):
        p = PT.TABLE_X.get(k, 0)
        v0, r2, cr = V0.get(k, 0), R2.get(k, 0), CR.get(k, 0)
        out.append(dict(row=(i if k in PT.TABLE_X_ORDER else None), key=k, printed=p, V0=v0, R2=r2, canonical=cr,
                        new=sp.expand(p - v0), inherited=sp.expand(v0 - r2)))
    return out


def corrected_outputs():
    """Corrected Table X for later tasks (units: coefficients of kappa kappa~ H^4/(4pi)^4; x = y/4)."""
    R2 = assemble(corrected_inputs_dict('R2'))['rows']
    R3 = assemble(corrected_inputs_dict('R3'))['rows']
    CR = canonical_rows()
    s = lambda rows: {label(k): fmt(v) for k, v in sorted(rows.items(), key=lambda kv: all_keys(rows).index(kv[0]))}
    return {
        'closed_form': CLOSED_FORM,
        'canonical_form_units_N2': {k: str(v) for k, v in PHI_DIRECT.items()},
        'unit': 'kappa kappa~ H^4/(4pi)^4 (per prefactor; x kappa kappa~/kappa^2 = (D-2)/(8(D-1)) -> 1/12 for kappa^2 units)',
        'sign': '-iM~^2 = + kappa kappa~ sum_X X f_X + Table II (T20-1)',
        'R2': s(R2), 'R3': s(R3), 'canonical': s(CR),
        'pairing': 'R2 with T25 (3) [R2 local part incl. d7, d9]; R3 = canonical (as distributions) with T25 (4) [R3 local part]',
        'W2_entries': "the 1/x^2 entries of the (aa')^3 H^4 and (aa')^2(a^2+a'^2) H^4 rows are the h0 slot and must be kept "
                      "together: they combine to a multiple of (aa')^2 (a-a')^2 H^4 /x^2",
        'dropped_log': 'f_zeta > -(1/24)(H^4/pi^4) ln y (R2) -> (aa\') Lap^2 row: -(32/3) ln x',
        'eq158_R2': {label(k): fmt(v) for k, v in eq158_finite(corrected_inputs_dict('R2')).items()},
    }


def print_rows(rows, printed=PT.TABLE_X, title=''):
    if title:
        print(title)
    for i, k in enumerate(all_keys(rows, printed), 1):
        dv, pv = rows.get(k, 0), printed.get(k, 0)
        tag = 'agree' if sp.expand(dv - pv) == 0 else 'DIFFER'
        print('  R%-2d %-34s derived: %-46s printed: %-40s %s' % (i, label(k), fmt(dv), fmt(pv), tag))


def first_draft_sections():
    out = assemble()
    rows, byX = out['rows'], out['by_X']
    print('== FIRST DRAFT: Table X from the printed inputs (V0: printed Totals, (145)-(146), printed Table II, cN = +1) ==')
    print('-- D = 4 finite nonlocal representation of each printed Total, units U = H^4/(4pi)^4: sum_j Bx^j g_j --')
    G = nonlocal_D4()
    for X in PI.ORDER_X:
        rep = total_rep(PI.TOTALS[X], G)
        print('  %-7s ' % X + ('; '.join('Bx^%d[%s]' % (j, fmt(g)) for j, g in sorted(rep.items(), reverse=True)) or '0'))
    print('-- contributions by operator (row: coefficient function) --')
    for X, d in byX.items():
        for k in all_keys(d):
            if d.get(k, 0) != 0:
                print('  %-7s -> %-34s : %s' % (X, label(k), fmt(d[k])))
    print_rows(rows, title='-- V0 vs printed Table X (coefficients of kappa~^2 H^4/(4pi)^4, x = y/4) --')
    diff_B = [i for i, k in enumerate(PT.TABLE_X_ORDER, 1) if sp.expand(rows.get(k, 0) - PT.TABLE_X[k]) != 0]
    diff_C = [i for i, k in enumerate(PT.TABLE_X_ORDER, 1) if sp.expand(rows.get(k, 0) - PT.C_TABLE_III[k]) != 0]
    print('  rows differing from B Table X:', diff_B, '; from C Table III:', diff_C)
    print('-- finite part of (158) (beta1 alone, no Table II), unit H^4/(4pi)^4 --')
    e158 = eq158_finite()
    ok = all(sp.expand(e158.get(k, 0) - PT.EQ158_FINITE.get(k, 0)) == 0 for k in all_keys(e158, PT.EQ158_FINITE))
    for k in all_keys(e158, PT.EQ158_FINITE):
        if e158.get(k, 0) != 0 or PT.EQ158_FINITE.get(k, 0) != 0:
            print('  %-26s derived: %-28s printed: %s' % (label(k), fmt(e158.get(k, 0)), fmt(PT.EQ158_FINITE.get(k, 0))))
    print('  (158) finite part agrees (printed inputs):', ok)
    print('-- ln(x)/x-content test per family, Table II excluded --')
    for name, rr, ex in (('V0', rows, PI.TABLE_II), ('printed B Table X', PT.TABLE_X, PI.TABLE_II),
                         ('C Table III', PT.C_TABLE_III, PI.TABLE_II)):
        lc = lambda_content(rr, exclude_tableII=ex)
        print('  %-18s ' % name + '; '.join('%s Lap^%d: %s' % (PI.ASTRUCT_TEXT[a_], nl, v)
                                           for (a_, nl), v in sorted(lc.items(), key=str)))


def sequential_sections():
    print('\n== SEQUENTIAL PASS: corrected Table X (units kappa kappa~ H^4/(4pi)^4, x = y/4) ==')
    print('closed form of the kernel it must reproduce (check_06):', CLOSED_FORM)
    for rep in ('R2', 'R3'):
        print('-- D = 4 representation of each corrected Total (%s), units U: sum_j Bx^j g_j --' % rep)
        inp = corrected_inputs_dict(rep)
        G = nonlocal_D4(N0=inp['N0'])
        for X in PI.ORDER_X:
            r = total_rep(inp['totals'][X], G)
            if r:
                print('  %-7s ' % X + '; '.join('Bx^%d[%s]' % (j, fmt(g)) for j, g in sorted(r.items(), reverse=True)))
    for name, rows in (('R2 (PRIMARY; pairs with T25 R2 local part)', assemble(corrected_inputs_dict('R2'))['rows']),
                       ('R3 (pairs with T25 R3 local part)', assemble(corrected_inputs_dict('R3'))['rows']),
                       ('canonical (aa\')^3-only representation (= R3 as distributions)', canonical_rows())):
        print('-- corrected Table X, %s --' % name)
        for k in all_keys(rows):
            if rows.get(k, 0) != 0:
                print('  %-38s %s' % (label(k), fmt(rows[k])))
        print('  ln(x)/x content per family:', {('%s Lap^%d' % (PI.ASTRUCT_TEXT[a_], nl)): v
                                                for (a_, nl), v in lambda_content(rows, CI.TABLE_II_CORR).items()})
    print('-- row comparison: printed (B v3) / V0 (printed inputs) / corrected R2 / canonical; new = printed - V0, '
          'inherited = V0 - R2 --')
    for r in classify():
        tag = 'R%-2d' % r['row'] if r['row'] else 'new'
        print('  %s %-34s printed: %s' % (tag, label(r['key']), fmt(r['printed'])))
        print('        V0: %-44s R2: %s' % (fmt(r['V0']), fmt(r['R2'])))
        print('        canonical: %-37s new: %-34s inherited: %s' % (fmt(r['canonical']), fmt(r['new']), fmt(r['inherited'])))
    print('-- (158) finite part with corrected inputs (beta1 alone): --')
    for rep, over in (('R2', {}),):
        e = eq158_finite(corrected_inputs_dict(rep, **over))
        print('  %s: ' % rep + '; '.join('%s: %s' % (label(k), fmt(v)) for k, v in e.items()))
    import variants_inputs as VI  # noqa: F401  (R1 value: printed beta1 Total with the R1 1/y coefficient -3/4, T22)
    r1 = dict(PI.TOTALS)
    r1['beta1'] = dict(PI.TOTALS['beta1'], e=R(-3, 4))
    e = eq158_finite({'totals': r1})
    print('  R1 (paper\'s decomposition, 1/y coefficient -3/4 of T22): ' + '; '.join('%s: %s' % (label(k), fmt(v))
                                                                                  for k, v in e.items()))
    print('-- variants: rows differing from the printed Table X --')
    for name, inp in variants().items():
        rr = assemble(inp)['rows']
        nd = [i for i, k in enumerate(PT.TABLE_X_ORDER, 1) if sp.expand(rr.get(k, 0) - PT.TABLE_X[k]) != 0]
        extra = [label(k) for k in rr if k not in PT.TABLE_X_ORDER]
        print('  %-62s differ: %s; rows outside the printed set: %s' % (name, nd, extra))
    print('-- corrected outputs --')
    for k, v in corrected_outputs().items():
        print('  %s: %s' % (k, v))


def main():
    first_draft_sections()
    sequential_sections()


if __name__ == '__main__':
    main()
