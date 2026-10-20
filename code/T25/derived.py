"""
derived.py -- T25 (Paper B, arXiv:1704.05880v3): cross local terms, Tables VII-IX, (158), (159), (160)-(164).

Sequential pass.  assemble(inputs) recomputes every T25 target from an inputs dictionary:
  * the local part of every row X f_X (Tables VII-IX, extended by the columns the paper does not list),
  * the Totals of every structure, the x <-> x' row test (T10-5), the decomposition on the counterterm vertices,
  * the worked example (158) (beta1 row in the paper's normalization),
  * d_1 ... d_9 of (159)-(164) exactly in D and as Laurent series at D = 4 (pole, finite part, gamma_E).

Method (the paper's procedure, Sec. V.B-V.C, with the corrected inputs)
  1. f_X > U sum_k c_k (1/y)^(D-k), k = 2, 1, 0, -1  (divergent integer powers; U = H^(2D-4) pi^-D Gamma(D/2-1)^2).
  2. Local parts (145)-(147) (as printed, T09) and (1/y)^(D+1) = [Box/H^2 + D](1/y)^D/(2D(D+2)) (exact):
        f_X|loc = U_T sum_m P_m (Box/H^2)^m (delta^D/a^D),  U_T = i H^(D-4) Gamma(D/2)/((4pi)^(D/2)(D-4)(D-3)),
     with the factor K N/U_T = 4/(D-2)^2.
  3. X acts with the kernel rule (a' powers inside the x-derivatives, the paper's (151)); the result is decomposed
     exactly on S1..S9 (T10 notation) and the auxiliary structures Q1..Q3, R1..R4 (t25lib.py).
  4. Bookkeeping (L) (the paper's, p. 24; T23): the exact-D 1/y slot a3 y^(3-D) + b1 (G1/g) y^(1-D/2) and the
     half-integer slot h0 y^(-D/2) are locally integrable near D = 4 (h0 only in the gamma1 - gamma2/2 combination
     (a-a')^2 y^(-D/2)); they stay in Table X (T26) and give no explicit local term.
  5. -iM~^2_reg,cross > i kappa^2 sum_j d_j S_j delta^D with
        d_j = H^(D-4)/(4pi)^(D/2) { w Gamma(D/2)/((D-4)(D-3)) T_j + Gamma(D-1)/Gamma(D/2) s_j },
     w = weight of the cross part relative to kappa^2, T_j = sign * sum_X t_{X,j}, s_j = explicit local shares in
     units k/H^2 (k = H^(D-2) Gamma(D-1)/((4pi)^(D/2) Gamma(D/2))).

Variants (variant_inputs(name)):
  'printed'     printed Totals (Tables XXI-XXXI), weight (kappa~/kappa)^2, no extra shares: the step check
  'printed_kk'  printed Totals with the weight kappa kappa~/kappa^2 (isolates T18-1)
  'corrected'   R2 Totals (T22), weight kappa kappa~/kappa^2 (T18-1), sign + (T20-1), T19-3 local log share  [PRIMARY]
  'R3'          R3 Totals (T22), same weight and T19-3 share: independent representation (cross-check of the poles)
  'R3_full'     R3 Totals with T19-3 and T18's normal-part hidden delta explicit (complete R3 bookkeeping)
corrected_outputs() returns the corrected results for later tasks.
Expected result: expected_output/derived.txt and derived_targets.json.   Runtime: about 30 s.
Run:  python3 derived.py
"""
import json
import os
import sympy as sp

import t25lib as L
import printed_inputs as PI
import corrected_inputs as CI

D = L.D
eps = sp.Symbol('epsilon')
D_INDEX = {1: 'S1', 2: 'S2', 3: 'S3', 4: 'S4', 5: 'S5', 6: 'S6', 7: 'S7', 8: 'S8', 9: 'S9'}
WT_PRINTED = PI.KAPPA_TILDE_OVER_KAPPA**2
WT_KK = CI.WEIGHT_KK
GAM_T = sp.gamma(D / 2) / ((D - 4) * (D - 3))         # coefficient of the Table Totals
GAM_S = sp.gamma(D - 1) / sp.gamma(D / 2)              # coefficient of the shares in units k/H^2


def laurent(expr, order=1):
    """Laurent series of expr(D) at D = 4 + eps: returns (residue, finite part) with gamma_E kept symbolic."""
    ser = sp.series(expr.subs(D, 4 + eps), eps, 0, order).removeO()
    res = sp.nsimplify(sp.simplify(ser.coeff(eps, -1)))
    fin = sp.simplify(sp.expand(ser.coeff(eps, 0)))
    return res, fin


def assemble(inputs):
    """inputs: {'totals': {X: {k: c_k}}, 'weight': w, 'sign': +-1, 'shares': {S: s}, 'label': str}."""
    sign = inputs.get('sign', 1)
    rows = {}
    for X in L.OPNAMES:
        r = L.row(X, inputs['totals'][X])
        rows[X] = {k: sp.factor(sign * v) for k, v in r.items()}
    T = {k: sp.factor(sp.simplify(sum(rows[X][k] for X in L.OPNAMES))) for k in L.ORDER}
    sym_rows = {X: L.symmetry_residuals(rows[X]) for X in L.OPNAMES}
    sym_tot = L.symmetry_residuals(T)
    w = inputs['weight']
    shares = inputs.get('shares', {})
    d = {}
    for i, s in D_INDEX.items():
        closed = w * GAM_T * T[s] + GAM_S * shares.get(s, 0)
        res, fin = laurent(closed)
        d[i] = {'struct': s, 'table_total': T[s], 'bracket': sp.factor(w * T[s]), 'share': shares.get(s, 0),
                'residue': res, 'finite': fin, 'gamma_coeff': sp.simplify(sp.expand(fin).coeff(sp.EulerGamma)),
                'closed': closed}
    # decomposition on the counterterm vertices (T10): d1 V[P1] + (d2-(D-2)d1) V[P2] + d3 S3 + d4 S4 + leftovers
    t1 = T['S1']
    e2 = sp.factor(T['S2'] - (D - 2) * t1)
    vert = {'V[P1]': t1, 'V[P2]': e2, 'S3': T['S3'], 'S4': T['S4'],
            'left S5': sp.factor(T['S5'] - 2 * (D - 2) * t1), 'left S6': sp.factor(T['S6'] - (D - 2) * e2),
            'left S7': T['S7'], 'left S8': T['S8'], 'left S9': T['S9'],
            'left Q,R': [T[k] for k in ('Q1', 'Q2', 'Q3', 'R1', 'R2', 'R3', 'R4')]}
    # (158): the beta1 row in the paper's normalization -(i H^(D-4)/(4pi)^(D/2)) Gamma(D/2-1)/((D-4)(D-3)) {..}:
    #        U_T = i H^(D-4) Gamma(D/2-1) (D-2)/2 /(...)  ->  braces = -(D-2)/2 * entry
    eq158 = {k: sp.factor(-(D - 2) / 2 * v) for k, v in rows['beta1'].items() if v != 0}
    return {'label': inputs.get('label', ''), 'rows': rows, 'totals': T, 'sym_rows': sym_rows, 'sym_totals': sym_tot,
            'd': d, 'vertices': vert, 'eq158': eq158,
            'P': {X: L.P_of_totals(inputs['totals'][X]) for X in L.OPNAMES}}


def variant_inputs(name='corrected'):
    if name in ('printed', 'printed_kk'):
        tot = {X: {1: PI.TOTALS[X][0], 2: PI.TOTALS[X][1]} for X in PI.TOTALS}
        return {'totals': tot, 'weight': WT_PRINTED if name == 'printed' else WT_KK, 'sign': 1, 'shares': {},
                'label': name}
    if name == 'printed_XXV_plus304':
        tot = {X: {1: PI.TOTALS[X][0], 2: PI.TOTALS[X][1]} for X in PI.TOTALS}
        tot['gamma2'][2] = (D - 2) * (D**4 - 3 * D**3 + 4 * D**2 - 212 * D + 304) / 256
        return {'totals': tot, 'weight': WT_PRINTED, 'sign': 1, 'shares': {}, 'label': name}
    if name == 'corrected':
        return {'totals': CI.totals('R2'), 'weight': WT_KK, 'sign': CI.SIGN, 'shares': dict(CI.S_LOG),
                'label': 'corrected (R2, kappa kappa~, +, T19-3)'}
    if name == 'R3':
        return {'totals': CI.totals('R3'), 'weight': WT_KK, 'sign': CI.SIGN, 'shares': dict(CI.S_LOG),
                'label': 'R3 representation (cross-check; T19-3 share only)'}
    if name == 'R3_full':
        # R3 has no Box operator, so its reading-R delta content is zero; R2 = R3 + T18 hidden delta
        # (check_hidden_delta.py).  The complete R3 bookkeeping therefore adds T18's normal-part delta explicitly.
        return {'totals': CI.totals('R3'), 'weight': WT_KK, 'sign': CI.SIGN,
                'shares': {'S3': CI.S_LOG['S3'] + CI.HIDDEN_NORMAL_T18},
                'label': 'R3 bookkeeping, complete (T19-3 + T18 hidden delta explicit)'}
    raise ValueError(name)


def corrected_outputs():
    """Final corrected T25 results (bookkeeping (L); weight kappa kappa~; sign +)."""
    res = assemble(variant_inputs('corrected'))
    r3 = assemble(variant_inputs('R3_full'))
    out = {'convention': '-iM~^2_reg,cross > i kappa^2 sum_j d_j S_j delta^D; d_j = H^(D-4)/(4pi)^(D/2) {w Gamma(D/2)/'
                         '((D-4)(D-3)) T_j + Gamma(D-1)/Gamma(D/2) s_j}, w = (D-2)/(8(D-1)); S1..S9 as in T10',
           'rows_R2': {X: {k: v for k, v in res['rows'][X].items() if v != 0} for X in L.OPNAMES},
           'totals_R2': {k: v for k, v in res['totals'].items() if v != 0},
           'totals_R3': {k: v for k, v in r3['totals'].items() if v != 0},
           'd_R2': {i: {kk: res['d'][i][kk] for kk in ('struct', 'bracket', 'share', 'residue', 'finite')}
                    for i in res['d']},
           'd_R3': {i: {kk: r3['d'][i][kk] for kk in ('struct', 'bracket', 'share', 'residue', 'finite')}
                    for i in r3['d']},
           'eq158_R2': res['eq158'], 'vertices_R2': res['vertices'], 'vertices_R3': r3['vertices']}
    return out


def _fmt(res, lines, show_rows=True):
    lines.append('=' * 110)
    lines.append('VARIANT: %s' % res['label'])
    lines.append('=' * 110)
    if show_rows:
        lines.append('rows (unit U_T = i H^(D-4) Gamma(D/2)/((4pi)^(D/2)(D-4)(D-3)); sign included):')
        for X in L.OPNAMES:
            nz = {k: v for k, v in res['rows'][X].items() if v != 0}
            if nz:
                lines.append('  %-7s P_m = %s' % (X, res['P'][X]))
                for k, v in nz.items():
                    lines.append('            %-4s %-20s %s' % (k, L.NAMES[k], v))
                sr = res['sym_rows'][X]
                if any(v != 0 for v in sr['Q,R']):
                    lines.append('            row contains Q/R structures: the n<=4 row test does not apply; '
                                 'symmetric by check_symmetry.py')
                elif any(v != 0 for kk, v in sr.items() if kk != 'Q,R'):
                    lines.append('            row test residuals: %s' % sr)
                else:
                    lines.append('            row test (x<->x\'): passes')
    lines.append('Totals:')
    for k in L.ORDER:
        if res['totals'][k] != 0:
            lines.append('   %-4s %-20s %s   [D=4: %s]' % (k, L.NAMES[k], res['totals'][k],
                                                         sp.limit(res['totals'][k], D, 4)))
    lines.append('row test of the Totals: %s' % res['sym_totals'])
    lines.append('decomposition on the counterterm vertices: %s' % res['vertices'])
    lines.append('(158) braces (normalization -(i H^(D-4)/(4pi)^(D/2)) Gamma(D/2-1)/((D-4)(D-3))): %s' % res['eq158'])
    lines.append('d_j = H^(D-4)/(4pi)^(D/2) {residue/(D-4) + finite + O(D-4)} (H^(D-4)/(4pi)^(D/2) unexpanded):')
    for i, dd in res['d'].items():
        if dd['table_total'] != 0 or dd['share'] != 0:
            lines.append('   d%d [%s %s]: w T = %s ; share s = %s' % (i, dd['struct'], L.NAMES[dd['struct']],
                                                                   dd['bracket'], dd['share']))
            lines.append('        residue = %s ; finite = %s ; gamma_E coefficient = %s'
                         % (dd['residue'], dd['finite'], dd['gamma_coeff']))


def main():
    lines = []
    results = {}
    for name in ('printed', 'printed_XXV_plus304', 'printed_kk', 'corrected', 'R3', 'R3_full'):
        res = assemble(variant_inputs(name))
        results[name] = res
        _fmt(res, lines, show_rows=(name not in ('printed_kk', 'printed_XXV_plus304', 'R3_full')))
    # R2 - R3 (finite local parts are representation dependent; the poles are not)
    lines.append('=' * 110)
    lines.append('R2 - R3_full (corrected weight; d_j residues and finite parts; finite parts are bookkeeping dependent):')
    for i in range(1, 10):
        a, b = results['corrected']['d'][i], results['R3_full']['d'][i]
        lines.append('   d%d: residue %s - %s = %s ; finite difference = %s'
                     % (i, a['residue'], b['residue'], sp.simplify(a['residue'] - b['residue']),
                        sp.simplify(a['finite'] - b['finite'])))
    txt = '\n'.join(lines)
    print(txt)
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, 'expected_output', 'derived.txt'), 'w') as f:
        f.write(txt + '\n')
    js = {}
    for name, res in results.items():
        js[name] = {'rows': {X: {k: str(v) for k, v in e.items() if v != 0} for X, e in res['rows'].items()},
                    'totals': {k: str(v) for k, v in res['totals'].items() if v != 0},
                    'eq158': {k: str(v) for k, v in res['eq158'].items()},
                    'd': {str(i): {kk: str(vv) for kk, vv in dd.items() if kk != 'closed'} for i, dd in res['d'].items()},
                    'vertices': {k: str(v) for k, v in res['vertices'].items()}}
    with open(os.path.join(here, 'expected_output', 'derived_targets.json'), 'w') as f:
        json.dump(js, f, indent=1)
    co = corrected_outputs()
    with open(os.path.join(here, 'expected_output', 'corrected_outputs.json'), 'w') as f:
        json.dump(co, f, indent=1, default=str)
    return results


if __name__ == '__main__':
    main()
