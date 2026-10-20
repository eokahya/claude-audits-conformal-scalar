"""derived.py -- T12: finite nonlocal 3-point terms of Paper A (Table IV), the alpha example (120)-(122),
(114) recomposed from (106) and (113), and the assembly of (129).  Sequential pass: printed AND corrected inputs.

Paper A = arXiv:1409.7753v2.  Inputs: printed_inputs.PRINTED_INPUTS (Totals of Tables IX-XIX, nonlocal parts of
(112)-(114), (106), (113), (59), (80)-(91), (123)-(128)) and corrected_inputs.CORRECTED_INPUTS (ledger: T09-2,
T07-1/T08, T08-1, T04-1, T11, T10, T03).  Table IV, (120)-(122) and (129) are NOT inputs (they are targets; see
printed_targets.py, used only by compare()).

Method (D = 4 nonlocal part, x = y/4):
  1. For each external operator X of (80)-(90), (aa')^(D/2-1) X  ->  (aa') X  (D = 4).
     The a-structure (aa') * astruct_X is decomposed on
         p3 = (aa')^3, p2s = (aa')^2 (a^2+a'^2), p2 = (aa')^2, p1s = (aa')(a^2+a'^2), p1 = aa'.
     This splits gamma3 = 2 gamma1 + gamma2 and eps3 = 2 eps1 + eps2 automatically.
  2. f_X = p0 (1/y)^D + p1 (1/y)^(D-1) + p2 (1/y)^(D-2) + inv/y [+ extra non-analytic D=4 terms, T08-1].
     Each divergent power is replaced by the nonlocal part of its localization identity at D = 4, represented as
         NL_k = {n: h_n(y)}  <=>  sum_n (Box/H^2)^n h_n(y),
     and the extracted (Box/H^2)^n is composed with the Box's of X.  The finite 1/y part is added as is; an extra
     c ln y term is added as c ln x (the constant c ln 4 is annihilated: the operators carrying it contain Lap).
  3. Rows are labelled (astruct, nbox, nlap); the row operator is astruct Box^nbox Lap^nlap H^(4-2nbox-2nlap),
     as in Table IV.  Coefficients are in units U = H^4/(4 pi)^4 and multiply kappa_tilde^2 U, i.e. they are
     the nonlocal part of  kappa_tilde^2 (aa')^(D/2-1) sum_X X f_X  ("bracket coefficients", no prefactor of (91)).
  Versions of NL_0 = NL[(1/y)^D]:
     'recomposed' : (1/y)^D = (C106/4) (Box/H^2) (1/y)^(D-1), i.e. (106) applied to (113)  [derived];
     'corrected'  : the ledger form T09-2 (asserted equal to 'recomposed');
     'printed'    : the nonlocal part of (114) exactly as printed;
     'flipped'    : printed (114) with the signs of its Box^2/H^4 group and of its last group flipped
                    (= 'recomposed' with the operator Box/H^2 dropped from the last group; diagnostic).

Run `python3 derived.py`.  Expected:
  printed inputs:   'recomposed' -> rows 3, 4, 7, 8 differ from the printed table; 'flipped' -> 0 rows; 'printed'
                    -> rows 2, 4, 6, 8.
  corrected inputs: rows 3, 4, 7, 8 (T09-2), 9, 10 (T07-1, and T08-1 for the ln x of row 9) and 13 (T08-1) differ
                    from the printed table; rows 1, 2, 5, 6, 11, 12 agree.  The corrected rows sum to zero pointwise at
                    D = 4 (tested in check_02, check_03 and, independently, check_08).
  corrected_outputs(): machine-readable results for later tasks (T28-T32, G02, G06, G09, G11, G12).
Runtime ~5 s.
"""
from collections import OrderedDict
import sympy as sp
import printed_inputs as PI

D, H, y = PI.D, PI.H, PI.y
a, ap = PI.a, PI.ap
x = sp.Symbol('x', positive=True)
R = sp.Rational
UNIT = H**4/(256*sp.pi**4)          # H^4/(4 pi)^4
lx = sp.log(x)

BASIS = OrderedDict([('p3', (a*ap)**3), ('p2s', (a*ap)**2*(a**2 + ap**2)), ('p2', (a*ap)**2),
                     ('p1s', a*ap*(a**2 + ap**2)), ('p1', a*ap)])
BASIS_MONO = {'p3': a**3*ap**3, 'p2s': a**4*ap**2, 'p2': a**2*ap**2, 'p1s': a**3*ap, 'p1': a*ap}
ORDER_X = ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2', 'gamma3', 'delta', 'eps1', 'eps2', 'eps3', 'zeta']
ROW_ORDER = [('p3', 3, 0), ('p3', 2, 0), ('p3', 1, 0), ('p3', 0, 0),
             ('p2s', 3, 0), ('p2s', 2, 0), ('p2s', 1, 0), ('p2s', 0, 0),
             ('p2', 0, 1), ('p2', 1, 1), ('p1s', 0, 1), ('p1s', 1, 1), ('p1', 0, 2)]


def decompose_astruct(P):
    """Write the symmetric polynomial P(a, a') on BASIS; returns {label: coefficient}; asserts exactness."""
    P = sp.expand(P)
    poly = sp.Poly(P, a, ap)
    out = OrderedDict()
    for lab, mono in BASIS_MONO.items():
        c = poly.coeff_monomial(mono)
        if c != 0:
            out[lab] = c
    assert sp.expand(P - sum(c*BASIS[l] for l, c in out.items())) == 0, P
    return out


def at4(expr):
    """D = 4 value of a coefficient that is finite at D = 4."""
    return sp.simplify(sp.sympify(expr).subs(D, 4))


def nl_at4(nl):
    """{n: h_n(y, D)} -> {n: h_n at D = 4, as a function of x = y/4}"""
    return {n: sp.expand(sp.simplify(at4(h).subs(y, 4*x))) for n, h in nl.items()}


def nl0_versions(inputs):
    """The versions of NL[(1/y)^D] (D = 4, functions of x)."""
    c = at4(inputs['C106'])/4                       # (1/y)^D = (C106/4) (Box/H^2) (1/y)^(D-1)
    n113 = nl_at4(inputs['NL113'])
    recomposed = {n + 1: sp.expand(c*h) for n, h in n113.items()}
    printed = nl_at4(inputs['NL114_PRINTED'])
    flipped = {n: (-h if n in (2, 0) else h) for n, h in printed.items()}
    out = {'recomposed': recomposed, 'printed': printed, 'flipped': flipped}
    if 'NL114_CORRECTED' in inputs:
        corr = nl_at4(inputs['NL114_CORRECTED'])
        keys = set(corr) | set(recomposed)
        assert all(sp.simplify(corr.get(k, 0) - recomposed.get(k, 0)) == 0 for k in keys), 'T09-2 form != recomposed'
        out['corrected'] = corr
    return out


def assemble(inputs=None, version='recomposed', nl0=None, extras=True):
    """Recompute the finite nonlocal rows (Table IV) from an inputs dictionary.

    inputs  : dict with keys TOTALS, NL112, NL113, NL114_PRINTED, C106, OPERATORS [, EXTRA_D4, NL114_CORRECTED]
              (default: printed inputs).
    version : 'recomposed' | 'corrected' | 'printed' | 'flipped' (choice of NL[(1/y)^D]); ignored if nl0 is given.
    nl0     : optional explicit {n: h_n(x)} for NL[(1/y)^D] at D = 4.
    extras  : include the non-analytic D = 4 terms inputs['EXTRA_D4'] (T08-1) if present.
    Returns (rows, decomp, fine):
      rows   : OrderedDict (astruct, nbox, nlap) -> coefficient function of x, units kappa_tilde^2 H^4/(4pi)^4,
               nonlocal part of  (aa')^(D/2-1) sum_X X f_X  (bracket coefficients; no prefactor of (91));
      decomp : row -> {X: contribution};
      fine   : (X, k) -> {row: contribution}, k in {'p0','p1','p2','inv','lny'} (source of each piece).
    """
    if inputs is None:
        inputs = PI.PRINTED_INPUTS
    NL = {'p2': nl_at4(inputs['NL112']), 'p1': nl_at4(inputs['NL113'])}
    NL['p0'] = nl0 if nl0 is not None else nl0_versions(inputs)[version]
    rows, decomp, fine = OrderedDict(), OrderedDict(), OrderedDict()

    def add(key, X, k, val):
        val = sp.expand(val)
        if val == 0:
            return
        rows[key] = sp.expand(rows.get(key, 0) + val)
        decomp.setdefault(key, OrderedDict())
        decomp[key][X] = sp.expand(decomp[key].get(X, 0) + val)
        fine.setdefault((X, k), OrderedDict())
        fine[(X, k)][key] = sp.expand(fine[(X, k)].get(key, 0) + val)

    for X in ORDER_X:
        op = inputs['OPERATORS'][X]
        assert op['hpow'] + 2*op['nbox'] + 2*op['nlap'] == 4, X      # every X has mass dimension 4
        astr = decompose_astruct(a*ap*op['astruct'])                  # (aa')^(D/2-1) -> aa' at D = 4
        tot = inputs['TOTALS'][X]
        for k in ('p0', 'p1', 'p2'):
            if tot[k] == 0:
                continue
            ck = sp.nsimplify(at4(tot[k]/UNIT))                       # coefficient in units U
            for n, h in NL[k].items():
                for lab, cb in astr.items():
                    add((lab, op['nbox'] + n, op['nlap']), X, k, cb*ck*h)
        if tot['inv'] != 0:
            ci = sp.nsimplify(at4(tot['inv']/UNIT))
            for lab, cb in astr.items():
                add((lab, op['nbox'], op['nlap']), X, 'inv', cb*ci/(4*x))   # 1/y = 1/(4x)
        if extras and X in inputs.get('EXTRA_D4', {}):
            for kind, val in inputs['EXTRA_D4'][X].items():
                assert kind == 'lny'
                # c ln y = c ln x + c ln 4; the constant is annihilated because the operator contains Lap or Box
                assert op['nbox'] + op['nlap'] >= 1, X
                ce = sp.nsimplify(sp.simplify(val/UNIT))
                for lab, cb in astr.items():
                    add((lab, op['nbox'], op['nlap']), X, 'lny', cb*ce*lx)
    return rows, decomp, fine


def derive_114(inputs=None):
    """(114) recomposed from (106) and (113): (1/y)^D = (C106/4)(Box/H^2)(1/y)^(D-1), exact in D.
    Returns (local, nonlocal_D4): local = {n: coefficient of (Box/H^2)^n} multiplying P_LOC delta^D/a^D,
    nonlocal_D4 = {n: h_n(x)}."""
    if inputs is None:
        inputs = PI.PRINTED_INPUTS
    c = inputs['C106']/4
    local = {n + 1: sp.factor(c*v) for n, v in inputs['LOC113'].items()}
    return local, nl0_versions(inputs)['recomposed']


def alpha_example(inputs=None):
    """(120)-(122): alpha contribution, coefficients in units H^4/pi^4 (row operators as in Table IV)."""
    _, decomp, _ = assemble(inputs)
    return {key: sp.expand(d['alpha']*R(1, 256)) for key, d in decomp.items() if 'alpha' in d}


def compare(rows):
    """Difference (printed Table IV) - (rows), per row."""
    import printed_targets as PT
    return OrderedDict((k, sp.simplify(PT.TABLE_IV[k] - rows.get(k, 0))) for k in PT.ROW_ORDER)


def split_fn(e):
    """e = cg ln x/x + co/x + cl ln x (+ rest); returns (cg, co, cl, rest)."""
    e = sp.expand(e)
    if e == 0:
        return 0, 0, 0, 0
    cg = e.coeff(lx/x)
    e1 = sp.expand(e - cg*lx/x)
    co = e1.coeff(1/x)
    e2 = sp.expand(e1 - co/x)
    cl = e2.coeff(lx)
    rest = sp.simplify(e2 - cl*lx)
    return cg, co, cl, rest


def fmt(e):
    cg, co, cl, rest = split_fn(e)
    s = f"{str(cg):>8s} ln x/x {('+' if co >= 0 else '-')} {str(abs(co)):>7s}/x"
    if cl != 0:
        s += f" {'+' if cl >= 0 else '-'} {abs(cl)} ln x"
    return s + (f"  + [{rest}]" if rest != 0 else '')


def attribution():
    """Split (printed Table IV) - (corrected Table IV) into the ledger items that cause it.
    T09-2: missing Box/H^2 on the last group of (114) [printed Totals, flipped vs recomposed];
    T07-1: Table XVI Total [corrected minus printed Totals, both with the recomposed (114), no ln terms];
    T08-1: the dropped ln y terms.  Also checks that the printed table = assembly with the flipped (114) (no new
    assembly error)."""
    import corrected_inputs as CI
    P, C = PI.PRINTED_INPUTS, CI.CORRECTED_INPUTS
    printed_flip = assemble(P, 'flipped')[0]
    printed_rec = assemble(P, 'recomposed')[0]
    corr_noext = assemble(C, 'corrected', extras=False)[0]
    corr = assemble(C, 'corrected')[0]
    out = OrderedDict()
    for k in ROW_ORDER:
        t0 = sp.expand(printed_flip.get(k, 0))
        t9 = sp.expand(printed_rec.get(k, 0) - printed_flip.get(k, 0))      # effect of T09-2 (correct - used)
        t7 = sp.expand(corr_noext.get(k, 0) - printed_rec.get(k, 0))        # effect of T07-1
        t8 = sp.expand(corr.get(k, 0) - corr_noext.get(k, 0))               # effect of T08-1
        out[k] = dict(assembly_flipped=t0, T09_2=t9, T07_1=t7, T08_1=t8, corrected=sp.expand(corr.get(k, 0)))
        assert sp.expand(t0 + t9 + t7 + t8 - corr.get(k, 0)) == 0
    return out


def corrected_outputs():
    """Machine-readable corrected outputs of T12 (sequential pass), for T28-T32, G02, G06, G09, G11, G12."""
    import corrected_inputs as CI
    import printed_targets as PT
    rows_v5 = assemble(CI.CORRECTED_INPUTS, 'corrected')[0]
    rows_v5b = assemble(CI.V5B_INPUTS, 'corrected')[0]
    rows_draft = assemble(PI.PRINTED_INPUTS, 'recomposed')[0]
    lab = {k: PT.ROW_LABELS[k] for k in ROW_ORDER}
    return {
        'conventions': "rows: coefficient functions of x = y/4 multiplying kappa~^2 H^4/(4 pi)^4 and the row operator "
                       "astruct Box^nbox Lap^nlap H^(4-2nbox-2nlap) (bracket coefficients = nonlocal part of "
                       "kappa~^2 (aa')^(D/2-1) sum_X X f_X at D=4). Operators act distributionally on the locally "
                       "integrable functions ln x/x, 1/x, ln x. Rescaled frame (M~^2); physical frame M^2 = aa' M~^2 at D=4.",
        'table_IV_corrected_V5': OrderedDict((lab[k], str(rows_v5.get(k, 0))) for k in ROW_ORDER),
        'table_IV_corrected_V5b_crosscheck': OrderedDict((lab[k], str(rows_v5b.get(k, 0))) for k in ROW_ORDER),
        'table_IV_first_draft_printed_inputs': OrderedDict((lab[k], str(rows_draft.get(k, 0))) for k in ROW_ORDER),
        'pointwise_sum': 'sum_r O_r[g_r] = 0 identically for x != x\' at D = 4 (V5 and V5b): exact (y,u) test check_02, '
                         'exact coordinate jets check_08 (independent), 30-digit coordinates check_03; '
                         'direct bracket <R1 R1\'> = 0 at D = 4: check_07, check_09 (independent). Confirms T08-1.',
        'distributional_content': 'finite local distribution L_hid supported at x = x\'; by T11 (classification) it lies in '
                                  'span{V[P2] = H^2 d^2 delta^4, S3 = H^4 a^2 delta^4, S4 = H^2 Lap delta^4}; '
                                  'values not computed (G09). Absorbed by finite shifts of c2, c3, c4.',
        'factor_in_minus_iM2': '-4 kappa~^2 H^4/(4 pi)^4 x [Table IV]  (T04-1 factor 4, T11-5 sign); '
                               'kappa~^2 = kappa^2/144 at D=4, i.e. -kappa^2 H^4/(9216 pi^4) x [Table IV]',
        'eq129_corrected_vertices_added': '-iM~^2_ren = i kappa^2 [Dc1 (a^2 Box^2 + 2 H^2 a^2 Box + 4 H a d0 Box) '
                                          '+ Dc2 (H^2 a^2 Box + 2 H^3 a d0) + Dc3 H^4 a^2 + Dc4 H^2 Lap] delta^4, '
                                          'with the 4-point term, the finite local parts of T11 and L_hid absorbed in '
                                          'Dc2, Dc3, Dc4 (= T11 (A.129\')); no nonlocal term, no H^3 a d0 delta^4 term',
        'eq129_corrected_A_subtraction_unabsorbed': '-iM~^2_ren = -i kappa^2 [Dc1 V[P1] + Dc2 V[P2] + Dc3 S3 + Dc4 S4] delta^4 '
                                                    '+ 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4 '
                                                    '- 4 kappa~^2 H^4/(4 pi)^4 sum_r O_r[g_r] (= L_hid, local)',
        'fourpt_removal': 'Dc3 = +1/(8 pi^2) (subtraction, A (128)) or -1/(8 pi^2) (vertices added, T10-6)',
        'nabla4_row': '-8 ln x in the paper\'s booking (T08-1). Not a check (T12-1): the corrected table is itself a '
                      'pointwise-null representation with a nonzero nabla^4 row, and zeta[f] = gamma1[P^2 f] + '
                      'gamma2[QP f] + eps2[Q f] pointwise (P = 4(y-2)d^2 + 2(D-1)d, Q = 4 d^2).',
        'attribution': 'rows 3,4,7,8: T09-2 (only the missing Box/H^2 on the last group of (114) propagated; the two sign '
                       'slips of the printed (114) are print-only); rows 9,10: T07-1; +72 ln x in row 9 and -8 ln x in '
                       'row 13: T08-1; no new numerical error in the assembly (printed table = printed Totals + used form)',
        'paper_C': 'C Table I (= A Table IV): correct nonlocal content zero; the 13 corrected rows must not be used '
                   'individually or with rows dropped (their sum vanishes pointwise); A contributes to C only Dc shifts (T11).',
        'G06_leading_rows': '9/5 + 2*(-9/10) = 0 (rows 1 and 5 unchanged by the corrections)',
    }


if __name__ == '__main__':
    import printed_targets as PT
    import corrected_inputs as CI
    print('== T12 Table IV (units kappa_tilde^2 H^4/(4pi)^4; nonlocal part of kt^2 (aa\') sum_X X f_X) ==')
    print('-- printed inputs (first draft, re-run) --')
    results = {}
    for ver in ('recomposed', 'printed', 'flipped'):
        rows, decomp, fine = assemble(version=ver)
        results[ver] = (rows, decomp, fine)
        diff = compare(rows)
        bad = [ROW_ORDER.index(k) + 1 for k, v in diff.items() if v != 0]
        print(f"   NL[(1/y)^D] version '{ver}': rows differing from printed Table IV: {bad}")
    print('-- corrected inputs (ledger) --')
    cres = {}
    for name, inp, ver in (('V5 (corrected)', CI.CORRECTED_INPUTS, 'corrected'),
                           ('V5, flipped (114) [diagnostic]', CI.CORRECTED_INPUTS, 'flipped'),
                           ('V5b (cross-check booking)', CI.V5B_INPUTS, 'corrected')):
        rows, decomp, fine = assemble(inp, ver)
        cres[name] = (rows, decomp, fine)
        bad = [ROW_ORDER.index(k) + 1 for k, v in compare(rows).items() if v != 0]
        print(f"   {name:32s}: rows differing from printed Table IV: {bad}")

    rows, decomp, fine = cres['V5 (corrected)']
    rows_p = results['recomposed'][0]
    print('\n== Corrected Table IV (V5) vs printed; also the first-draft (printed-input, recomposed) rows ==')
    for i, k in enumerate(ROW_ORDER, 1):
        print(f"  row {i:2d} {PT.ROW_LABELS[k]:30s} corrected: {fmt(rows.get(k, 0))}")
        print(f"         {'':30s} printed  : {fmt(PT.TABLE_IV[k])}")
        print(f"         {'':30s} draft    : {fmt(rows_p.get(k, 0))}   printed-corrected: "
              f"{sp.simplify(PT.TABLE_IV[k] - rows.get(k, 0))}")
    print('\n== Decomposition of each corrected row by contributing operator (V5) ==')
    for i, k in enumerate(ROW_ORDER, 1):
        parts = '; '.join(f"{X}: {fmt(v).strip()}" for X, v in decomp.get(k, {}).items())
        print(f"  row {i:2d} {PT.ROW_LABELS[k]:30s} {parts if parts else '0'}")
    print('\n== Fine decomposition of the gamma1, gamma2 pieces by source power (printed inputs: recomposed / flipped) ==')
    for ver in ('recomposed', 'flipped'):
        fn = results[ver][2]
        for X in ('gamma1', 'gamma2'):
            for kk in ('p0', 'p1', 'p2', 'inv'):
                if (X, kk) in fn:
                    s = '; '.join(f"{PT.ROW_LABELS[r]}: {fmt(v).strip()}" for r, v in fn[(X, kk)].items())
                    print(f"  [{ver}] {X} {kk}: {s}")
    print('\n== eps1 pieces with corrected inputs (V5) by source ==')
    for kk in ('p2', 'inv', 'lny'):
        if ('eps1', kk) in fine:
            s = '; '.join(f"{PT.ROW_LABELS[r]}: {fmt(v).strip()}" for r, v in fine[('eps1', kk)].items())
            print(f"  eps1 {kk}: {s}")
    print('\n== Attribution of (printed - corrected) to ledger items ==')
    att = attribution()
    for i, k in enumerate(ROW_ORDER, 1):
        A = att[k]
        same = sp.simplify(A['assembly_flipped'] - PT.TABLE_IV[k]) == 0
        print(f"  row {i:2d} {PT.ROW_LABELS[k]:30s} printed == assembly with flipped (114): {same};"
              f"  T09-2: {A['T09_2']};  T07-1: {A['T07_1']};  T08-1: {A['T08_1']}")
    print('\n== V5b booking minus V5 booking, per row (cross-check; the sums agree pointwise, see check_02) ==')
    rows_b = cres['V5b (cross-check booking)'][0]
    for i, k in enumerate(ROW_ORDER, 1):
        dlt = sp.expand(rows_b.get(k, 0) - rows.get(k, 0))
        if dlt != 0:
            print(f"  row {i:2d} {PT.ROW_LABELS[k]:30s} V5b - V5 = {fmt(dlt)}")
    print('\n== (114) recomposed from (106) and (113) ==')
    loc, nl = derive_114()
    print('  local part: P_LOC x {', ', '.join(f"{v} (Box/H^2)^{n}" for n, v in sorted(loc.items(), reverse=True)),
          '} delta^D/a^D   [printed: 4/((D-2)(D-1)D) Box^2/H^2 (sic) - 4/((D-1)D) Box/H^2]')
    print('  nonlocal part (x = y/4):', {n: v for n, v in sorted(nl.items(), reverse=True)})
    print('  printed nonlocal part   :', {n: v for n, v in sorted(nl0_versions(PI.PRINTED_INPUTS)['printed'].items(), reverse=True)})
    print('\n== alpha example (120)-(122), units H^4/pi^4 (unchanged by the ledger) ==')
    for nm, inp in (('printed inputs', None), ('corrected inputs', CI.CORRECTED_INPUTS)):
        _, dcp, _ = assemble(inp, 'recomposed' if inp is None else 'corrected')
        ae = {key: sp.expand(d['alpha']*R(1, 256)) for key, d in dcp.items() if 'alpha' in d}
        for k, v in ae.items():
            print(f"  [{nm}] {PT.ROW_LABELS[k]:30s} derived: {v}   printed (122): {sp.expand(PT.EQ122[k])}"
                  f"   diff: {sp.simplify(PT.EQ122[k] - v)}")
    print('\n== short-distance check (rows 1 and 5 at a = a\'): 9/5 - 2*9/10 =',
          sp.simplify((rows[('p3', 3, 0)] + 2*rows[('p2s', 3, 0)])*x/lx), ' (corrected inputs)')
    print('\n== corrected_outputs() ==')
    for kk, vv in corrected_outputs().items():
        if isinstance(vv, dict):
            print(f"  {kk}:")
            for k2, v2 in vv.items():
                print(f"      {k2:30s} {v2}")
        else:
            print(f"  {kk}: {vv}")
