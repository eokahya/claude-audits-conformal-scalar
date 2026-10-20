"""
derived.py -- T27 (sequential pass): every T27 target of Paper B (arXiv:1704.05880v3), recomputed
  (I)  from the PRINTED inputs with a correct step  ('P-step'; reference for NEW errors of this step), and
  (II) from OUR CORRECTED inputs (corrected outputs of T10, T13, T15, T18, T19, T23-T26; see corrected_inputs.py),
and the classification printed / P-step / corrected  ->  new (printed - P-step) and inherited (P-step - corrected).

Targets: (165) total regulated result (unit conversions, Table X weight); (166)-(170) total d_i (brackets, residues incl.
pi cot poles, gamma terms) and the H^3 a d0 coefficient d6 omitted by the paper; (171)-(172) counterterm choice;
(173) d5 = 2(D-2) d1; (174) renormalized result (local part, ln(aa') line, nonlocal part).

Method.  Every local coefficient is kept in the component form  d = K { G T + R (q + p Pc) }  (K = H^(D-4)/(4pi)^(D/2)
stripped; G = Gamma(D/2)/((D-4)(D-3)), R = Gamma(D-1)/Gamma(D/2), Pc = pi cot(pi D/2); T, q, p rational in D).
Exact Laurent data at D = 4 + eps follow from
     G T  = f(4)/eps + f'(4) - gamma f(4)/2 ,  f = (D-2) T/(2(D-3)) ,
     R (q + p Pc) = 4 p(4)/eps + [2 q(4) + 4 p'(4) + 4 p(4)] - 2 gamma p(4)
(no series expansion needed; check_02/check_03/check_09 confirm against sympy series and mpmath).
Symmetry relations and counterterm residuals are checked componentwise (exact in D).

Run:  python3 derived.py   (about 10 s)  -> expected_output/derived.txt
"""
import sympy as sp
from common import D, G, R, P, gE
import printed_inputs as PI
import printed_targets as PT
import corrected_inputs as CI

eps = sp.Symbol('epsilon')
Pc = sp.Symbol('Pc')                      # stands for pi cot(pi D/2) inside q + p Pc
S = CI.S_NAMES
Dc = sp.symbols('Dc1 Dc2 Dc3 Dc4')
CN = ['c1', 'c2', 'c3', 'c4']


# ------------------------------------------------------------------------------------------- component algebra
def comp(T=0, q=0, p=0):
    return (sp.sympify(T), sp.sympify(q), sp.sympify(p))


def split_pc(s):
    """s = q + p * pi cot(pi D/2)  ->  (q, p)."""
    e = sp.expand(sp.sympify(s).subs(P, Pc))
    e = sp.expand(e.subs(sp.pi*sp.cot(sp.pi*D/2), Pc))
    p = sp.simplify(e.coeff(Pc))
    q = sp.simplify(e - p*Pc)
    if q.has(Pc) or p.has(Pc) or q.has(sp.cot) or p.has(sp.cot):
        raise ValueError('not linear in pi cot: %s' % s)
    return q, p


def cadd(*cs):
    return tuple(sp.together(sum(c[i] for c in cs)) for i in range(3))


def cscale(c, f):
    return tuple(sp.together(f*c[i]) for i in range(3))


def cexpr(c):
    T, q, p = c
    return G*T + R*(q + p*P)


def czero(c):
    return all(sp.simplify(x) == 0 for x in c)


def laurent_GR(c):
    """(A, B, C): d = A/eps + B + C*gamma + O(eps), K unexpanded."""
    T, q, p = c
    f = sp.together((D - 2)*T/(2*(D - 3)))           # T, q, p are regular at D = 4 (checked by subs)
    f4 = sp.simplify(f.subs(D, 4))
    fp4 = sp.simplify(sp.diff(f, D).subs(D, 4))
    if any(z.has(sp.nan, sp.zoo, sp.oo) for z in (f4, fp4)):
        raise ValueError('bracket singular at D = 4: %s' % T)
    p4 = sp.simplify(p.subs(D, 4))
    pp4 = sp.simplify(sp.diff(p, D).subs(D, 4))
    q4 = sp.simplify(q.subs(D, 4))
    A = sp.nsimplify(f4 + 4*p4)
    B = sp.nsimplify(fp4 + 2*q4 + 4*pp4 + 4*p4)
    C = sp.nsimplify(-f4/2 - 2*p4)
    return A, B, C


def laurent_second(expr):
    """Laurent data of a printed 'second form': rational(D) + constant + C*gamma (O(D-4) dropped)."""
    e = sp.expand(expr)
    C = sp.nsimplify(e.coeff(gE))
    rest = sp.together(e - C*gE)
    s = sp.series(rest.subs(D, 4 + eps), eps, 0, 1).removeO()
    A = sp.nsimplify(sp.expand(s).coeff(eps, -1))
    B = sp.nsimplify(sp.expand(s - A/eps))
    return A, B, C


def fmt(t):
    A, B, C = t
    return 'A=%-9s B=%-12s C=%s' % (A, B, C)


# --------------------------------------------------------------------------- (I) printed inputs, correct step
def printed_components():
    DK = {i: comp(PI.DK_RATIONAL_BRACKET[i], *PI.DK_PICOT[i]) for i in range(1, 6)}
    DX = {i: comp(PI.DX_RATIONAL_BRACKET[i]) for i in range(1, 6)}
    TG = {i: comp(PT.DT_RATIONAL_BRACKET[i], *PI.DK_PICOT[i]) for i in range(1, 6)}     # printed first forms
    return DK, DX, TG


def pstep(cross_factor=1, d4X_from_tableIX=False):
    """Total d_i from the printed first forms of (153)-(164) with a correct step; d6 from x<->x' symmetry."""
    DK, DX, _ = printed_components()
    DX = dict(DX)
    if d4X_from_tableIX:
        DX[4] = comp(PI.KT_OVER_K**2*PI.TABLES_LOCAL['IX_H2Lap']['total'])
    tot = {i: cadd(DK[i], cscale(DX[i], cross_factor)) for i in range(1, 6)}
    tot[6] = cscale(cadd(tot[2], cscale(tot[1], -(D - 2))), D - 2)
    return tot


# ---------------------------------------------------------------------------- (II) corrected inputs
def corrected_components(rep='R3'):
    out = {}
    for nm in S:
        qK, pK = split_pc(CI.KIN_S[nm])
        qX, pX = split_pc(CI.CROSS_S[rep][nm])
        out[nm] = {'K': comp(CI.KIN_T[nm], qK, pK), 'X': comp(CI.CROSS_T[rep][nm], qX, pX)}
        out[nm]['tot'] = cadd(out[nm]['K'], out[nm]['X'])
    return out


def relations(d, key=lambda k: k):
    """componentwise d5 - 2(D-2) d1 and d6 - (D-2)[d2 - (D-2) d1] (both zero for a symmetric kernel)."""
    g = lambda k: d[key(k)]
    r5 = cadd(g(5), cscale(g(1), -2*(D - 2)))
    r6 = cadd(g(6), cscale(cadd(g(2), cscale(g(1), -(D - 2))), -(D - 2)))
    return czero(r5), czero(r6)


def renormalize(dcomp9, vertices):
    """Counterterms from finiteness of S1..S4 (vertices ADDED), residual of all nine rows.
    dcomp9: list of 9 components; vertices: dict c1..c4 -> 9-vectors.  Returns (c_symbolic, residual Laurent/D=4)."""
    M = sp.Matrix([[sp.sympify(vertices[c][m]) for c in CN] for m in range(9)])
    ds = sp.symbols('d1:10')
    csym = -M[:4, :].inv()*sp.Matrix(ds[:4]) + sp.Matrix(Dc)
    csym = [sp.expand(x) for x in csym]
    res = {}
    for m in range(9):
        # residual row m = d_m + sum_j M[m, j] c_j with c_j = csym_j(d) ; split into d-part (component) and Dc-part
        coeff_d = {}
        dcpart = 0
        row = sp.expand(ds[m] + sum(M[m, j]*csym[j] for j in range(4)))
        for i in range(9):
            coeff_d[i] = sp.simplify(row.coeff(ds[i]))
        for j in range(4):
            dcpart += sp.simplify(row.coeff(Dc[j]))*Dc[j]
        cc = cadd(*[cscale(dcomp9[i], coeff_d[i]) for i in range(9) if coeff_d[i] != 0]) if any(
            coeff_d[i] != 0 for i in range(9)) else comp()
        A, B, C = laurent_GR(cc)
        res[S[m]] = {'pole': A, 'finite': sp.expand(B + C*gE), 'Dc_D4': sp.expand(dcpart.subs(D, 4)),
                     'Dc_general': sp.factor(dcpart) if dcpart != 0 else 0}
    return {c: csym[j] for j, c in enumerate(CN)}, res


def assemble_corrected(rep='R3'):
    cc = corrected_components(rep)
    out = {'rep': rep, 'components': cc}
    out['laurent'] = {nm: {'K': laurent_GR(cc[nm]['K']), 'X': laurent_GR(cc[nm]['X']),
                           'tot': laurent_GR(cc[nm]['tot'])} for nm in S}
    out['gamma_rule'] = all(sp.simplify(t[2] + t[0]/2) == 0 for v in out['laurent'].values() for t in v.values())
    d = {i + 1: cc[nm]['tot'] for i, nm in enumerate(S)}
    out['relations_total'] = relations(d)
    out['relations_K'] = relations({i + 1: cc[nm]['K'] for i, nm in enumerate(S)})
    out['relations_X'] = relations({i + 1: cc[nm]['X'] for i, nm in enumerate(S)})
    dl = [cc[nm]['tot'] for nm in S]
    out['counterterms'], out['residual'] = renormalize(dl, CI.VERTICES_CORRECTED)
    _, out['residual_printed133'] = renormalize(dl, CI.VERTICES_PRINTED9)
    out['tableX_weight'] = CI.W_CROSS
    out['ln_line'] = CI.LN_LOCAL_CORRECTED
    return out


# ------------------------------------------------------------------------------------------ classification
def classify():
    """printed (first and second forms) vs P-step vs corrected (R3 finite parts; residues are representation free)."""
    _, _, TG = printed_components()
    ps = pstep()
    corr = assemble_corrected('R3')['laurent']
    rows = []
    for i in range(1, 7):
        nm = 'S%d' % i
        pr1 = laurent_GR(TG[i]) if i <= 5 else None
        pr2 = laurent_second(PT.DT_SECOND[i]) if i <= 5 else None
        rows.append((i, pr1, pr2, laurent_GR(ps[i]), corr[nm]['tot']))
    return rows


def corrected_outputs():
    R3 = assemble_corrected('R3')
    R2 = assemble_corrected('R2')
    out = {'d_total_R3': {nm: R3['laurent'][nm]['tot'] for nm in S},
           'd_total_R2': {nm: R2['laurent'][nm]['tot'] for nm in S},
           'd_brackets_R3': {nm: tuple(sp.factor(x) for x in R3['components'][nm]['tot']) for nm in S},
           'counterterms': R3['counterterms'],
           'renormalized_local_D4_R3': {nm: R3['residual'][nm]['Dc_D4'] + R3['residual'][nm]['finite'] for nm in S},
           'renormalized_local_D4_R2': {nm: R2['residual'][nm]['Dc_D4'] + R2['residual'][nm]['finite'] for nm in S},
           'left_pole_with_printed_133': {nm: R3['residual_printed133'][nm]['pole'] for nm in S},
           'ln_line': 'none (0 at D = 4)',
           'tableX_weight_kappa2_units': CI.W_CROSS,
           'nonlocal_closed_form': '-(kappa^2 H^8/(4pi)^4)[512 (aa\')^3/y^3 + 512 (aa\')^3/y^4 + 1920 (aa\')^2(a-a\')^2/y^4]'
                                   ' = -(kappa^2/(4pi)^4)[512 H^2/Dx^6 + 512/(aa\' Dx^8) + 1920 H^2 Deta^2/Dx^8]',
           'nonlocal_canonical': {'pp': '3328/y^4 - 512/y^3', 'ps': '-1920/y^4', 'ss': '0'}}
    return out


# ------------------------------------------------------------------------------------------------ main
if __name__ == '__main__':
    print('=' * 110)
    print('(I) STEP CHECK WITH THE PRINTED INPUTS (first draft re-checked)')
    DK, DX, TG = printed_components()
    print('  (165): Table X weight, kappa^2 units')
    print('     printed factor (8(D-1)/(D-2))^2 =', sp.factor(PT.TABLE_X_FACTOR_165), '->', PT.TABLE_X_FACTOR_165.subs(D, 4))
    print('     header conversion kappa~^2 -> kappa^2: ((D-2)/(8(D-1)))^2 ->', (PI.KT_OVER_K**2).subs(D, 4),
          '; with kappa kappa~ (T18-1): (D-2)/(8(D-1)) ->', PI.KT_OVER_K.subs(D, 4))
    print('     literal reading (Table X keeps its kappa~^2 header): printed / step =', PT.TABLE_X_FACTOR_165.subs(D, 4),
          '; common-unit reading: printed / step =', (PT.TABLE_X_FACTOR_165/PI.KT_OVER_K**2).subs(D, 4))
    print('     relative to the corrected weight (T18-1): literal', (PT.TABLE_X_FACTOR_165*PI.KT_OVER_K**2/PI.KT_OVER_K).subs(D, 4),
          '; common unit', (PT.TABLE_X_FACTOR_165/PI.KT_OVER_K).subs(D, 4))
    print('  (166)-(170): brackets of the totals (printed first form vs kinetic + cross)')
    for i in range(1, 6):
        dd = sp.factor(sp.together(TG[i][0] - DK[i][0] - DX[i][0]))
        print('     d%d: printed - (rK + rX) = %s ;  pi cot parts equal: %s' % (
            i, dd, sp.simplify(TG[i][1] - DK[i][1]) == 0 and sp.simplify(TG[i][2] - DK[i][2]) == 0))
    print('     d3: printed bracket = rK + (D-2) rX :', sp.simplify(TG[3][0] - DK[3][0] - (D - 2)*DX[3][0]) == 0)
    ps = pstep()
    print('  Laurent data (units K; d = A/eps + B + C gamma):')
    for i in range(1, 7):
        line = '     d%d  P-step %s' % (i, fmt(laurent_GR(ps[i])))
        if i <= 5:
            line += ' | printed 1st %s | printed 2nd %s' % (fmt(laurent_GR(TG[i])), fmt(laurent_second(PT.DT_SECOND[i])))
        print(line)
    print('  pi cot contributions R (q + p Pc) of the kinetic part:')
    for i in (2, 3, 4):
        print('     d%d: %s ;  G-part of the printed total: %s' % (i, fmt(laurent_GR(comp(0, *DK[i][1:]))),
                                                                fmt(laurent_GR(comp(TG[i][0])))))
    print('  gamma coefficients: printed total = sum of the printed parts\' second-form gammas?')
    for i in range(1, 6):
        cK = laurent_second(PI.DK_SECOND[i])[2] if i in (2, 3, 4) else 0
        cX = laurent_second(PI.DX_SECOND[i])[2]
        cX1 = laurent_GR(DX[i])[2]
        print('     d%d: C(K,2nd) + C(X,2nd) = %s ; C(K,2nd) + C(X,1st) = %s ; printed total C = %s' % (
            i, cK + cX, cK + cX1, laurent_second(PT.DT_SECOND[i])[2]))
    rel = relations({i: ps[i] for i in range(1, 7)})
    print('  (173) P-step: d5 = 2(D-2) d1 exactly:', rel[0], '; d6 (not printed) from symmetry:', fmt(laurent_GR(ps[6])))
    print('  variants of the P-step: V1 (163) rebuilt from Table IX; V2 kappa kappa~ (T18-1); V1+V2')
    for lab, kw in (('V1', dict(d4X_from_tableIX=True)), ('V2', dict(cross_factor=1/PI.KT_OVER_K)),
                    ('V1+V2', dict(cross_factor=1/PI.KT_OVER_K, d4X_from_tableIX=True))):
        v = pstep(**kw)
        print('     %-6s' % lab, '; '.join('d%d (%s, %s)' % ((i,) + laurent_GR(v[i])[:2]) for i in range(1, 7)))
    dl = [ps[i] for i in range(1, 7)] + [comp(), comp(), comp()]
    _, resP = renormalize(dl, CI.VERTICES_PRINTED9)
    _, resC = renormalize(dl, CI.VERTICES_CORRECTED)
    print('  (171)-(172) with the printed vertices: left poles', {k: v['pole'] for k, v in resP.items() if v['pole'] != 0},
          '; with V[P2] = H^2 d^2:', {k: v['pole'] for k, v in resC.items() if v['pole'] != 0} or 'none')
    print('  (174) local part at D = 4 from (171)-(172):', {k: v['Dc_D4'] for k, v in resC.items() if v['Dc_D4'] != 0})
    print('        printed (174): Dc1 S1 + Dc2 S2 + Dc3 S3 + Dc4 S4 + 4 Dc1 S5  (S2 lacks 2 Dc1; S6 lacks 2 Dc2)')

    print('=' * 110)
    print('(II) SEQUENTIAL PASS: CORRECTED INPUTS')
    for rep in ('R3', 'R2'):
        out = assemble_corrected(rep)
        print('  cross representation %s (kinetic: T23, bookkeeping (L))' % rep)
        for nm in S:
            L = out['laurent'][nm]
            if any(x != 0 for t in L.values() for x in t):
                print('     %-3s %-14s K: %s | X: %s | total: %s' % (nm, CI.S_LABEL[nm], fmt(L['K']), fmt(L['X']), fmt(L['tot'])))
        print('     gamma rule C = -A/2 for all parts:', out['gamma_rule'])
        print('     relations d5 = 2(D-2)d1, d6 = (D-2)[d2-(D-2)d1] exact in D: total', out['relations_total'],
              '; kinetic', out['relations_K'], '; cross', out['relations_X'])
        print('     counterterms:', out['counterterms'])
        print('     residual after renormalization (V[P2] = H^2 d^2):')
        for nm in S:
            r = out['residual'][nm]
            if r['pole'] != 0 or r['finite'] != 0 or r['Dc_general'] != 0:
                print('        %-3s pole %s ; finite (non-Dc) %s ; Dc part %s -> D=4: %s' % (
                    nm, r['pole'], r['finite'], r['Dc_general'], r['Dc_D4']))
        print('     with the printed (133): left poles',
              {nm: r['pole'] for nm, r in out['residual_printed133'].items() if r['pole'] != 0})
        print('     Table X weight (kappa^2 units):', out['tableX_weight'], '->', out['tableX_weight'].subs(D, 4),
              '; local ln(aa\') line: none')
    print('=' * 110)
    print('(III) CLASSIFICATION  (A, B, C) per d_i: printed 1st | printed 2nd | P-step | corrected (R3 finite parts)')
    for i, pr1, pr2, pst, cor in classify():
        print('  d%d' % i)
        if pr1 is not None:
            print('     printed 1st %s' % fmt(pr1))
            print('     printed 2nd %s' % fmt(pr2))
            print('     NEW (printed 1st - P-step):', tuple(sp.nsimplify(a - b) for a, b in zip(pr1, pst)),
                  '; NEW+ (printed 2nd - P-step):', tuple(sp.nsimplify(a - b) for a, b in zip(pr2, pst)))
        else:
            print('     printed: absent (not tabulated; omission inherited from T10-4/T10-5)')
        print('     P-step      %s' % fmt(pst))
        print('     corrected   %s' % fmt(cor))
        print('     INHERITED (P-step - corrected):', tuple(sp.nsimplify(a - b) for a, b in zip(pst, cor)))
    print('=' * 110)
    print('corrected_outputs():')
    for k, v in corrected_outputs().items():
        print('  %s: %s' % (k, v))
