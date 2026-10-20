"""derived.py -- T23 derived targets, assemble(inputs) and corrected_outputs() (Paper B, arXiv:1704.05880v3).

Purpose
    assemble(inputs) recomputes every T23 target from an inputs dictionary:
      * PRINTED_INPUTS   (printed_inputs.DEFAULT_INPUTS): printed Totals of Tables XI-XX, printed (57), (67),
                          local part of (72).  This is the STEP CHECK: it shows which printed T23 numbers
                          do not follow from their own printed inputs (new errors of this step).
      * CORRECTED_INPUTS (corrected_inputs.CORRECTED_INPUTS): T17 corrected Totals, T13 4-point part,
                          T16-14 local addition, T15 local log part.  This is the SEQUENTIAL RESULT.
    Returned (both cases):
      rows        local part of X f_X for the ten kinetic operators, units U = i H^{D-4}Gamma(D/2)/
                  ((4pi)^{D/2}(D-4)(D-3)) (the unit of Tables III-V without kappa^2); structures
                  B2, HB, H4, L, dB, H3d, LB, Ld (printed_inputs.STRUCTS)
      rows_folded the same with gamma3 = 2 gamma1 + gamma2 eliminated (layout of the printed tables)
      totals      column sums over the ten operators
      brace[k]    curly bracket of d_k:  d_k = H^{D-4}/(4pi)^{D/2} brace[k],
                     brace[k] = Gamma(D/2)/((D-4)(D-3)) T_k + Gamma(D-1)/Gamma(D/2) s_k,
                  s_k = sum of the non-log local shares (units k') of the other parts
      laurent[k]  (pole residue, finite part) of brace[k] at D = 4 (finite part contains EulerGamma)
      log         ln(aa') coefficients, units i kappa^2 k'(4) = i kappa^2/(8 pi^2), at D = 4
      rowtest     d5 - 2(D-2) d1 and d6 - (D-2)(d2 - (D-2) d1), brace level (T10 row test)
      shift       pole of d3 (must vanish for the shift-symmetric kinetic sector, see check_shift.py)
      residual    what the counterterm vertices (corrected V[P_k], added) leave: S5, S6, LB, Ld coefficients
    corrected_outputs() returns the compact corrected results for later tasks.

Equations: inputs (57), (67), (72), (90)-(100), (145)-(150), Tables XI-XX Totals (printed) or the corrected
inputs of corrected_inputs.py; targets (151)-(157), Tables III-V.
Method: kinlib.localize (identities (148)-(150)), exact sympy rational functions; Laurent expansion with
sympy series in eps = D - 4 (cross-checked numerically in check_laurent.py).
Expected output: expected_output/derived.txt.   Runtime: about 1 min.
"""
import sympy as sp
from printed_inputs import D, STRUCTS, OPERATORS, DEFAULT_INPUTS
from kinlib import localize_all, column_sum, fold_gamma3_eps3
import corrected_inputs as CI

eps = sp.Symbol('epsilon')
Pc = sp.pi*sp.cot(sp.pi*D/2)
GA = sp.gamma(D/2)/((D - 4)*(D - 3))      # multiplies the Tables part
GB = sp.gamma(D - 1)/sp.gamma(D/2)         # multiplies shares in units k'
PRINTED_INPUTS = dict(DEFAULT_INPUTS)
CORRECTED_INPUTS = CI.CORRECTED_INPUTS


def laurent(expr):
    """(residue of 1/(D-4), finite part) of expr at D = 4, by sympy series."""
    s = sp.series(expr.subs(D, 4 + eps), eps, 0, 1).removeO()
    s = sp.expand(s)
    res = sp.nsimplify(sp.simplify(s.coeff(eps, -1)), rational=True)
    fin = sp.expand(sp.simplify(s.coeff(eps, 0)))
    return res, fin


def split_pc(expr):
    """expr = s0 + s1 * Pc  ->  (s0, s1), with Pc = pi cot(pi D/2)."""
    e = sp.expand(sp.sympify(expr))
    s1 = sp.simplify(e.coeff(Pc))
    s0 = sp.simplify(e - s1*Pc)
    return s0, s1


def laurent_formula(T, s):
    """Laurent of GA*T + GB*s by hand formula (T rational in D; s = s0 + s1 Pc with rational s0, s1):
    pole = T(4) + 4 s1(4);  finite = T'(4) - (1+g)/2 T(4) + 2 s0(4) + 4 s1'(4) + (4 - 2g) s1(4)."""
    g = sp.EulerGamma
    s0, s1 = split_pc(s)
    T4 = sp.limit(T, D, 4) if T != 0 else 0
    Tp = sp.limit(sp.diff(T, D), D, 4) if T != 0 else 0
    s04 = sp.limit(s0, D, 4) if s0 != 0 else 0
    s14 = sp.limit(s1, D, 4) if s1 != 0 else 0
    s1p = sp.limit(sp.diff(s1, D), D, 4) if s1 != 0 else 0
    pole = sp.nsimplify(T4 + 4*s14)
    fin = sp.expand(Tp - (1 + g)/2*T4 + 2*s04 + 4*s1p + (4 - 2*g)*s14)
    return pole, fin


def tables(totals):
    rows = localize_all(totals, operators=OPERATORS)
    rows_f = localize_all(fold_gamma3_eps3(totals), operators=OPERATORS)
    tot = column_sum(rows)
    return rows, rows_f, tot


def local_pieces_printed(inputs):
    """Printed inputs: a_k, c_k (shares s_k = a_k + c_k Pc, units k') and ln coefficients (units k'(4))."""
    a, c, lg = {}, {}, {}
    lit = inputs.get('a_reading', 'a2') == 'literal'
    for eq in ('eq57', 'eq67'):
        for k, (ck, ak, lk, apow) in inputs[eq].items():
            c[k] = c.get(k, 0) + ck
            a[k] = a.get(k, 0) + ak
            lg[k] = lg.get(k, 0) + lk
            if lit and sp.simplify(apow - sp.Integer(sp.simplify(apow.subs(D, 4)))) != 0:
                lg[k] += sp.simplify(ck.subs(D, 4))/2       # a^{D/2} Pc = a^2 [Pc + ln a + O(D-4)]
    for k, (ak, lk) in inputs['eq72'].items():
        a[k] = a.get(k, 0) + ak
        lg[k] = lg.get(k, 0) + lk
    s = {k: sp.simplify(a.get(k, 0) + c.get(k, 0)*Pc) for k in set(a) | set(c)}
    return s, {k: sp.nsimplify(v) for k, v in lg.items()}


def local_pieces_corrected(inputs):
    """Corrected inputs: non-log shares s_k (units k', exact D) and ln coefficients (exact D and D = 4)."""
    s, lg = {}, {}
    for name, sh in inputs['shares'].items():
        for k, v in sh['nonlog'].items():
            s[k] = s.get(k, 0) + v
        for k, v in sh['ln'].items():
            lg[k] = lg.get(k, 0) + v
    s = {k: sp.simplify(v) for k, v in s.items()}
    lg_exact = {k: sp.factor(sp.simplify(v)) for k, v in lg.items()}
    lg4 = {k: sp.nsimplify(sp.limit(v, D, 4)) for k, v in lg_exact.items()}
    return s, lg4, lg_exact


def assemble(inputs=None):
    inp = dict(PRINTED_INPUTS) if inputs is None else dict(inputs)
    corrected = 'shares' in inp
    sign = inp.get('tables_sign', 1)
    rows, rows_f, tot = tables(inp['totals'])
    if corrected:
        s, lg4, lg_exact = local_pieces_corrected(inp)
    else:
        s, lg4 = local_pieces_printed(inp)
        lg_exact = None
    brace, parts, laur = {}, {}, {}
    for k in STRUCTS:
        Tk = sp.factor(sp.simplify(sign*tot.get(k, 0)))
        sk = s.get(k, 0)
        parts[k] = (Tk, sk)
        brace[k] = GA*Tk + GB*sk
        laur[k] = laurent_formula(Tk, sk) if (Tk != 0 or sk != 0) else (0, 0)
    extra = {k: v for k, v in tot.items() if k not in STRUCTS}
    T = {k: parts[k][0] for k in STRUCTS}
    ss = {k: parts[k][1] for k in STRUCTS}
    rowtest = {'tables_S5': sp.factor(sp.simplify(T['dB'] - 2*(D - 2)*T['B2'])),
               'tables_S6': sp.factor(sp.simplify(T['H3d'] - (D - 2)*(T['HB'] - (D - 2)*T['B2']))),
               'shares_S5': sp.factor(sp.simplify(ss['dB'] - 2*(D - 2)*ss['B2'])),
               'shares_S6': sp.factor(sp.simplify(ss['H3d'] - (D - 2)*(ss['HB'] - (D - 2)*ss['B2'])))}
    left6 = brace['H3d'] - (D - 2)*(brace['HB'] - (D - 2)*brace['B2'])
    left5 = brace['dB'] - 2*(D - 2)*brace['B2']
    T6 = sp.simplify(T['H3d'] - (D - 2)*(T['HB'] - (D - 2)*T['B2']))
    s6 = sp.simplify(ss['H3d'] - (D - 2)*(ss['HB'] - (D - 2)*ss['B2']))
    T5 = sp.simplify(T['dB'] - 2*(D - 2)*T['B2'])
    s5 = sp.simplify(ss['dB'] - 2*(D - 2)*ss['B2'])
    residual = {'S6 (H^3 a d0) left by c1, c2': laurent_formula(T6, s6) if (T6 != 0 or s6 != 0) else (0, 0),
                'S5 (H a d0 Box) left by c1': laurent_formula(T5, s5) if (T5 != 0 or s5 != 0) else (0, 0),
                'LB': laur['LB'], 'Ld': laur['Ld']}
    return {'corrected': corrected, 'rows': rows, 'rows_folded': rows_f, 'totals': tot, 'extra': extra,
            'brace': brace, 'parts': parts, 'laurent': laur, 'log': lg4, 'log_exact': lg_exact,
            'eq151': rows['alpha'], 'rowtest': rowtest, 'shift_d3_pole': laur['H4'][0],
            'residual': residual, 'left6': left6, 'left5': left5}


NAMES = {'B2': 'd1 (a^2 Box^2)', 'HB': 'd2 (H^2 a^2 Box)', 'H4': 'd3 (H^4 a^2)', 'L': 'd4 (H^2 Lap)',
         'dB': 'd5 (H a d0 Box)', 'H3d': 'd6 (H^3 a d0, not in (152))', 'LB': 'Lap Box (not ct form)',
         'Ld': 'H a^-1 Lap d0 (not ct form)'}


def at4(x):
    x = sp.sympify(x)
    return sp.nsimplify(sp.limit(x, D, 4)) if x.has(D) else x


def corrected_outputs(R=None):
    """Compact corrected T23 results (sequential pass) for later tasks."""
    R = R or assemble(CORRECTED_INPUTS)
    out = {'rows_units_U': {Xn: {k: v for k, v in r.items()} for Xn, r in R['rows'].items()},
           'rows_D4': {Xn: {k: at4(v) for k, v in r.items()} for Xn, r in R['rows'].items()},
           'totals_units_U': {k: R['totals'].get(k, 0) for k in STRUCTS},
           'totals_D4': {k: at4(R['totals'].get(k, 0)) for k in STRUCTS},
           'd_brace_exact': {k: R['parts'][k] for k in STRUCTS},     # (T_k [Tables], s_k [units k'])
           'd_laurent': {k: R['laurent'][k] for k in STRUCTS},
           'ln_coefficients_D4_units_ikappa2_over_8pi2': R['log'],
           'ln_coefficients_exact_units_ikappa2_kprime': R['log_exact'],
           'rowtest': R['rowtest'], 'd3_pole': R['shift_d3_pole'], 'residual_after_ct': R['residual']}
    return out


def report(name, R, full=True):
    print('=' * 100)
    print('INPUTS:', name)
    if full:
        print('-- local part of X f_X, units U (rows of Tables III-V, ten operators, unfolded):')
        for Xn, r in R['rows'].items():
            if r:
                print(f'   {Xn:7s}', {k: r[k] for k in STRUCTS if k in r},
                      {k: v for k, v in r.items() if k not in STRUCTS} or '')
                print(f'   {"":7s} D=4:', {k: at4(r[k]) for k in STRUCTS if k in r})
        print('-- folded rows (gamma3 -> gamma1, gamma2), layout of the printed tables:')
        for Xn in ('gamma1', 'gamma2'):
            print(f'   {Xn:7s}', R['rows_folded'][Xn])
            print(f'   {"":7s} D=4:', {k: at4(v) for k, v in R['rows_folded'][Xn].items()})
    print('-- column totals (units U):')
    for k in STRUCTS:
        v = R['totals'].get(k, 0)
        print(f'   {k:4s} {v}    [D=4: {at4(v)}]')
    if R['extra']:
        print('   structures outside the basis:', R['extra'])
    print('-- d_k = H^{D-4}/(4pi)^{D/2} { Gamma(D/2)/((D-4)(D-3)) T_k + Gamma(D-1)/Gamma(D/2) s_k }:')
    for k in STRUCTS:
        Tk, sk = R['parts'][k]
        r, f = R['laurent'][k]
        print(f'   {NAMES[k]:30s} T = {Tk};  s = {sp.factor(sk) if sk != 0 else 0}')
        print(f'   {"":30s} Laurent: pole {r}/(D-4) ; finite {f} ; gamma coefficient {sp.expand(f).coeff(sp.EulerGamma)}')
    print('-- finite local ln(aa\') terms at D=4, units i kappa^2/(8 pi^2) [= 2 x units i kappa^2/(4pi)^2]:')
    print('   ', {k: v for k, v in R['log'].items() if v != 0} or 'none')
    if R['log_exact'] is not None:
        print('   exact in D (units i kappa^2 k\'):', R['log_exact'])
    print('-- row test (T10):', R['rowtest'])
    print('-- shift symmetry: pole of d3 =', R['shift_d3_pole'])
    print('-- left after the corrected counterterm vertices (Laurent):', R['residual'])


if __name__ == '__main__':
    Rp = assemble(PRINTED_INPUTS)
    report('PRINTED (step check: printed Totals, printed (57), (67), (72))', Rp)
    print('(151) local part (alpha on the Table XI Total), units U:', Rp['eq151'])
    # cross-check of the hand Laurent formula against sympy series for the printed inputs
    okL = True
    for k in ('HB', 'H4', 'L', 'H3d'):
        a1 = Rp['laurent'][k]
        a2 = laurent(Rp['brace'][k])
        okL &= (sp.simplify(a1[0] - a2[0]) == 0 and sp.simplify(a1[1] - a2[1]) == 0)
    print('Laurent formula = sympy series (printed inputs):', okL)
    Rc = assemble(CORRECTED_INPUTS)
    report('CORRECTED (sequential pass: T17 Totals, T13, T16-14, T15)', Rc)
    okL = True
    for k in ('HB', 'H4', 'L', 'H3d'):
        a1 = Rc['laurent'][k]
        a2 = laurent(Rc['brace'][k])
        okL &= (sp.simplify(a1[0] - a2[0]) == 0 and sp.simplify(a1[1] - a2[1]) == 0)
    print('Laurent formula = sympy series (corrected inputs):', okL)
    print('=' * 100)
    print('corrected_outputs():')
    for kk, vv in corrected_outputs(Rc).items():
        print(f'  {kk}: {vv}')
