"""derived.py -- T14 targets recomputed from an inputs dictionary (assemble).

Purpose
    Recompute, from the printed inputs of Paper B [(13), (21), (42)-(45), (49)-(51), (55), (58), (60)]
    collected in printed_inputs.INPUTS, the T14 targets:
      (22')  the four coefficients of the kinetic-kinetic 3-point expression (and hence A (30)),
      (62')  the coefficients of the nine terms after contraction with T^A, T^B, T^C, exact in D,
             plus the coefficient of the antisymmetric spatial pair (vanishes by homogeneity),
      (63')  C_A and C_C as read off from (62'),
      (64')-(66')  the local (inner-delta) parts of the 2nd, 8th and 9th terms, exact in D,
      (67')  their sum, exact in D, and its Laurent expansion in eps = D - 4,
      and, separately (hand-off to the logarithm task T15), the delta x k ln(aa') piece of the 2nd term.
    assemble(inputs) returns a dictionary, so a corrected input can be propagated by calling assemble()
    again, e.g. assemble(dict(INPUTS, C0_over_k=...)).

Method
    * Vertex from (21) and the definition (13): dS_K3/dphi(x) = -V_{mu nu} h^{mu nu} phi with
      V_{mu nu} = 2 cc P_(mu Q_nu) + 2 cd eta_{mu nu} (P.Q)   (P = outer derivative, acting on everything
      at the vertex; Q = inner derivative, acting on phi only).  Then
      -iM^2 = norm13 * i^2 * V_{mu nu} V'_{rho sigma} i[^{mu nu} Delta^{rho sigma}] (Q Q' i Delta_cf).
    * Contraction with (42)-(44) by exact time/space decomposition in general D (spatial trace D - 1).
    * Local part: the inner pair Q_0 Q'_0 is replaced by the delta term of (60) applied to F, times the
      prefactor (aa')^{D/2-1} of (58): c_delta * i * delta^D, c_delta = a^{2 cf_pow + loc_pow} -> 1.
      The outer propagator is set to its coincidence limit (49)-(51); the outer derivatives act on
      g(eta) delta^D(x-x'):  d_0 d'_0[g delta] = -g' d_0 delta - g d_0^2 delta,  d_i d'_i[g delta] = -g lap delta.
      d_0^2 is converted to Box with (55).
    * Units: local results are given as coefficients of the basis
      {H^2 a^2 Box, H^3 a d_0, H^4 a^2, H^2 lap} (and ln a times these) multiplying -i kappa^2 k' delta^D,
      k' = H^{D-4} Gamma(D-1)/((4 pi)^{D/2} Gamma(D/2)), so that k = H^2 k'.
    * Laurent expansion: Pc = pi cot(pi D/2) = 2/eps - pi^2 eps/6 + O(eps^3).

Expected result (with the printed inputs)
    (22') coefficients (1/2, -1, -1/4, 1/2) times kappa^2 in the printed order of (22);
    (62') -1, C_A, -1, -1, +1, +1, +1, +1, -C_C with C_A = (D-1)/(D-3), C_C = 2(D-2)/(D-3); antisym. pair +1 (dA);
    (64') -i k^2 k' Pc C_A {H^2 a^2 Box + (D-2) H^3 a d_0 - H^2 lap} delta^D   (exact, no H^4 term);
    (65') -i k^2 k' {-(1/(D-2)) H^2 lap} delta^D;
    (66') -i k^2 k' (2/(D-3)^2) {H^2 a^2 Box + (D-2) H^3 a d_0 - H^2 lap} delta^D;
    (67') -i k^2 k' {[Pc C_A + 2/(D-3)^2] H^2 a^2 Box + (D-2)[Pc C_A + 2/(D-3)^2] H^3 a d_0
                     - [Pc C_A + 2/(D-3)^2 + 1/(D-2)] H^2 lap} delta^D;
    log piece of term 2: -i k^2 k' C_A lnA {-ln a H^2 a^2 Box - (D-2) ln a H^3 a d_0 + ln a H^2 lap + H^3 a d_0}
    with lnA = 2.

Sequential pass
    CORRECTED_INPUTS (printed_inputs.py) equals INPUTS in value (no ledger entry changes a T14 input);
    __main__ verifies assemble(CORRECTED_INPUTS) == assemble(INPUTS). corrected_outputs() returns the
    machine-readable corrected outputs of T14 for later tasks: the local part exact in D, the d_j shares
    in the T10 basis with the row test, the counterterm shares, the classification of the printed extra
    terms, the delta x k ln(aa') piece of term 2 in two conventions, the hidden delta content of the
    normal parts, and two hand-off observations (verified in check_05_sequential.py (e), (f)).
    Resumed sequential pass: the hidden delta content now covers all nine terms (the first version listed
    only terms 2, 8, 9; terms 3-7 add i k [-2 Pc + 3/(D-2)] lap delta), together with the complete
    contribution of the constant coincident parts and its sum with T13 (check_06_delta_content_all_terms.py).

Runtime
    about 2 s.
"""
import sympy as sp
from printed_inputs import INPUTS, CORRECTED_INPUTS, D, H, kappa, Pc

eps = sp.Symbol('eps')
I = sp.I
# formal P/Q bookkeeping symbols (lower-index time components; spatial dot products)
p0, q0, pp0, qp0 = sp.symbols('p0 q0 pp0 qp0')
b, c, d, e, aa, ap = sp.symbols('b c d e aa ap')   # b=P.P', c=Q.Q', d=P.Q', e=Q.P', aa=P.Q, ap=P'.Q'
dA, dB, dC = sp.symbols('dA dB dC')

STRUCTURES = [  # name, monomial, description (outer | inner)
    ('Tii|jj', b*c, "d_i d'_i [ . d_j d'_j iDcf]"),
    ('T00|00', p0*q0*pp0*qp0, "d_0 d'_0 [ . d_0 d'_0 iDcf]"),
    ('Ti0|i0', aa*pp0*qp0, "d_i d'_0 [ . d_i d'_0 iDcf]"),
    ('T0i|0i', p0*q0*ap, "d_0 d'_i [ . d_0 d'_i iDcf]"),
    ('T00|ii', p0*pp0*c, "d_0 d'_0 [ . d_i d'_i iDcf]"),
    ('Ti0|0i', pp0*q0*d, "d_i d'_0 [ . d_0 d'_i iDcf]"),
    ('T0i|i0', p0*qp0*e, "d_0 d'_i [ . d_i d'_0 iDcf]"),
    ('Tii|00', b*q0*qp0, "d_i d'_i [ . d_0 d'_0 iDcf]"),
]
NINE_ORDER = [('Tii|jj', dA), ('T00|00', dA), ('Ti0|i0', dA), ('T0i|0i', dA),
              ('T00|ii', dB), ('Ti0|0i', dB), ('T0i|i0', dB), ('Tii|00', dB), ('T00|00', dC)]


def coeffs_22(inp):
    """(22'): coefficients/kappa^2 of the four terms in the printed order of (22):
       [ (c,d) type d_a d'^n[X^{ab}r_r ..], (c,c) d_a d'_r[X^{ab rs} ..], (d,d) d^m d'^n[X^a_a^r_r ..],
         (d,c) d^m d'_r[X^a_a^{rs} ..] ].
       From dS_K3c/dphi = -2cc d_mu(d_nu phi h^{mu nu}), dS_K3d/dphi = -2cd d_mu(d^mu phi h) and
       <i A i B> = -<A B>."""
    cc, cd, n13 = inp['cc21'], inp['cd21'], inp['norm13']
    w_cc = -n13*(2*cc)*(2*cc)
    w_cd = -n13*(2*cc)*(2*cd)
    w_dd = -n13*(2*cd)*(2*cd)
    return [sp.simplify(w_cd/kappa**2), sp.simplify(w_cc/kappa**2), sp.simplify(w_dd/kappa**2),
            sp.simplify(w_cd/kappa**2)]


def contraction(inp):
    """(62'): -iM^2/kappa^2 as a polynomial in the P/Q monomials, exact in D, with the propagator labels."""
    cc, cd, n13 = inp['cc21']/kappa, inp['cd21']/kappa, inp['norm13']
    tA0, tA1 = inp['tA']
    tB = inp['tB']
    tC0, tC1 = inp['tC']
    s, sp_ = -p0*q0 + aa, -pp0*qp0 + ap                       # P.Q and P'.Q' (eta = diag(-1,1,..))
    V00, Vp00 = 2*cc*p0*q0 - 2*cd*s, 2*cc*pp0*qp0 - 2*cd*sp_
    Vii, Vpii = 2*cc*aa + 2*cd*(D - 1)*s, 2*cc*ap + 2*cd*(D - 1)*sp_
    VijVij = 2*cc**2*(b*c + d*e) + 4*cc*cd*(sp_*aa + s*ap) + 4*cd**2*(D - 1)*s*sp_
    V0jV0j = cc**2*(p0*pp0*c + p0*qp0*e + q0*pp0*d + q0*qp0*b)
    XA = tA0*VijVij + tA1*Vii*Vpii
    XB = tB*V0jV0j
    XC = tC0*(tC1*V00 + Vii)*(tC1*Vp00 + Vpii)
    return sp.expand(-n13*(XA*dA + XB*dB + XC*dC))


def nine_terms(inp):
    """Split (62') into the eight structures + the crossed spatial pair; returns dicts."""
    poly = sp.Poly(contraction(inp), p0, q0, pp0, qp0, b, c, d, e, aa, ap, dA, dB, dC)
    out = {}
    for name, mono, _ in STRUCTURES:
        for lab in (dA, dB, dC):
            co = poly.coeff_monomial(mono*lab)
            if co != 0:
                out[(name, str(lab))] = sp.factor(sp.simplify(co))
    cross = {str(lab): (sp.simplify(poly.coeff_monomial(aa*ap*lab)), sp.simplify(poly.coeff_monomial(d*e*lab)))
             for lab in (dA, dB, dC)}
    return out, cross


def local_parts(inp, include_log=False):
    """(64')-(66'): local parts of terms 2, 8, 9 in units of -i kappa^2 k'.
       Returns dict term -> {basis: coeff}; basis keys 'H2 Box', 'H3 d0', 'H4', 'H2 lap'.
       For the log piece (include_log) the coefficients contain the symbol lna = ln a."""
    terms, _ = nine_terms(inp)
    k = inp['k']
    kp = sp.gammasimp(k/H**2)
    tt = sp.Symbol('tt', negative=True)                       # conformal time eta
    a = -1/(H*tt)
    lna = sp.Symbol('lna')                                    # ln a(eta);  d_0 ln a = H a
    c_delta = sp.simplify(inp['loc_coef60']*a**(2*inp['cf_pow58'] + inp['loc_pow60']))
    box0, box1, box2 = inp['box55']
    d0sq, d0, lap, one = sp.symbols('d0sq d0 lap one')       # d_0^2 delta, d_0 delta, lap delta, delta

    def deriv(g):        # d/d eta of g(eta, lna) with d lna/d eta = H a
        return sp.diff(g, tt) + sp.diff(g, lna)*H*a

    def outer00(g):      # d_0 d'_0 [g delta] = -g' d_0 delta - g d_0^2 delta
        return -deriv(g)*d0 - g*d0sq

    def outerii(g):      # d_i d'_i [g delta] = -g lap delta
        return -g*lap

    def to_basis(expr):
        """X d0sq + Y d0 + Z lap + W one  ->  basis {H2 Box, H3 d0, H2 lap, H4}, units -i kappa^2 k'."""
        expr = sp.expand(expr)
        X, Y, Z, W = [expr.coeff(sym) for sym in (d0sq, d0, lap, one)]
        cBox = X/box0                                         # d_0^2 = (a^2 Box - box1 H a d_0 - box2 lap)/box0
        cd0 = Y - X*box1*H*a/box0
        clap = Z - X*box2/box0
        res = {'H2 Box': cBox/H**2, 'H3 d0': cd0/(H**3*a), 'H2 lap': clap/H**2, 'H4': W/(H**4*a**2)}
        return {kk: sp.factor(sp.gammasimp(sp.simplify(vv/(-I*kp)))) for kk, vv in res.items()}

    out = {}
    co2 = terms[('T00|00', 'dA')]                             # C_A d_0 d'_0 [iDA d_0 d'_0 iDcf]
    out['term2'] = to_basis(co2*outer00(k*inp['A0_over_k']*c_delta*I))
    if include_log:
        out['term2_log'] = to_basis(co2*outer00(k*inp['lnA_over_k']*lna*c_delta*I))
    co8 = terms[('Tii|00', 'dB')]                             # d_i d'_i [iDB d_0 d'_0 iDcf]
    out['term8'] = to_basis(co8*outerii(k*inp['B0_over_k']*c_delta*I))
    co9 = terms[('T00|00', 'dC')]                             # -C_C d_0 d'_0 [iDC d_0 d'_0 iDcf]
    out['term9'] = to_basis(co9*outer00(k*inp['C0_over_k']*c_delta*I))
    tot = {}
    for t in ('term2', 'term8', 'term9'):
        for kk, vv in out[t].items():
            tot[kk] = sp.factor(sp.simplify(tot.get(kk, 0) + vv))
    out['total67'] = tot
    out['c_delta'] = c_delta
    return out


def laurent(expr, order=1):
    """Laurent expansion in eps = D-4 of an expression containing Pc = pi cot(pi D/2) (kept up to eps^0)."""
    pc_ser = 2/eps - sp.pi**2*eps/6
    ex = sp.sympify(expr).subs(Pc, pc_ser).subs(D, 4 + eps)
    return sp.series(sp.simplify(ex), eps, 0, order).removeO()


def assemble(inputs=None):
    inp = INPUTS if inputs is None else inputs
    res = {}
    res['B22'] = coeffs_22(inp)
    res['B62_terms'], res['B62_cross'] = nine_terms(inp)
    res['B62_ordered'] = [res['B62_terms'].get((nm, str(lab)), 0) for nm, lab in NINE_ORDER]
    res['B63'] = {'C_A': res['B62_terms'][('T00|00', 'dA')], 'C_C': -res['B62_terms'][('T00|00', 'dC')]}
    loc = local_parts(inp, include_log=True)
    res['B64'] = loc['term2']
    res['B65'] = loc['term8']
    res['B66'] = loc['term9']
    res['B67'] = loc['total67']
    res['term2_log'] = loc['term2_log']
    res['c_delta'] = loc['c_delta']
    res['B67_laurent'] = {kk: laurent(vv) for kk, vv in loc['total67'].items()}
    return res


def corrected_outputs(res=None):
    """Machine-readable corrected outputs of T14 (sequential pass), rescaled frame, exact in D.
    Units: local results multiply -i kappa^2 k' delta^D (k = H^2 k') in the basis
    {H^2 a^2 Box, H^3 a d0, H^4 a^2, H^2 lap}; d_j shares in the T10 convention
    -iM~^2 = i kappa^2 (k/H^2) sum_j d_j S_j delta^D, S2 = H^2 a^2 Box, S3 = H^4 a^2, S4 = H^2 lap,
    S6 = H^3 a d0 (S1 = a^2 Box^2, S5 = H a d0 Box absent). Pc = pi cot(pi D/2); C_A = (D-1)/(D-3)."""
    if res is None:
        res = assemble(CORRECTED_INPUTS)
    ksym = sp.Symbol('k')                                         # k = H^{D-2} Gamma(D-1)/((4pi)^{D/2} Gamma(D/2))
    CA = (D - 1)/(D - 3)
    X = sp.simplify(CA*Pc + 2/(D - 3)**2)
    b67 = res['B67']
    d = {'d1': 0, 'd2': sp.factor(-b67['H2 Box']), 'd3': sp.factor(-b67['H4']), 'd4': sp.factor(-b67['H2 lap']),
         'd5': 0, 'd6': sp.factor(-b67['H3 d0'])}
    row = (sp.simplify(d['d5'] - 2*(D - 2)*d['d1']), sp.simplify(d['d6'] - (D - 2)*(d['d2'] - (D - 2)*d['d1'])))
    return {
        'frame': "rescaled frame: kernel M~^2 of phi~ = a^(D/2-1) phi (T01 (1), (5)); physical M^2 = (aa')^(D/2-1) M~^2",
        'B22_coeffs': res['B22'],                                  # (1/2, -1, -1/4, 1/2): definition sign of B (13)
        'B62_coeffs': res['B62_ordered'],                         # -1, C_A, -1, -1, 1, 1, 1, 1, -C_C (= printed)
        'B63': res['B63'],
        'local_parts_exact_units_-ikappa2kprime': {'B64': res['B64'], 'B65': res['B65'], 'B66': res['B66'],
                                                   'B67': res['B67']},
        'local_kernel': "-iM~^2_3ptK,loc = i kappa^2 k {X d0^2 + lap/(D-2)} delta^D, X = C_A Pc + 2/(D-3)^2,"
                        " -d0^2 = a^2 Box + (D-2) H a d0 - lap; no H^4 a^2 term; powers a^2, a only",
        'X': X,
        'B67_laurent': res['B67_laurent'],
        'd_shares_units_k_over_H2': d,                            # d2 = -X, d6 = (D-2) d2, d4 = X + 1/(D-2), d3 = 0
        'row_test_T10': row,                                      # (0, 0) exactly in D
        'counterterm_shares_BC_convention': {'c2': sp.factor(-d['d2']), 'c4': sp.factor(-d['d4']), 'c3': 0},
        'after_counterterms': "nothing survives: with V[P2] = H^2 d^2 (T10-4) c2 removes d2 S2 + d6 S6 exactly;"
                              " with the printed B (133) the divergent d6 H^3 a d0 (-12/eps - 2) would survive",
        'printed_extra_H4': "B (64): -(D-2)(3D-8)/4 Pc C_A H^4 a^{D/2}; B (66): +8 H^2 a^2 (x i kappa^2 H^2/(4pi)^2);"
                            " B (67): -[Pc C_A (D-2)(3D-8)/4 + 4] H^4 a^{D/2}: spurious, S3 form, absorbable (T14-1);"
                            " at D = 4 equal to the outer-delta content -(D(D-2)/4) H^2 a^2 i A_c of groups 1, 2",
        'term2_log_inner_delta': {
            'operator_form': "2 i kappa^2 C_A k {ln a [a^2 Box + (D-2) H a d0 - lap] - H a d0} delta^D",
            'symmetric_form': "i kappa^2 C_A k {ln(aa') [a^2 Box + (D-2) H a d0 - lap] + H^2 a^2} delta^D,"
                              " ln(aa') O delta acting as L O f + O(L f)",
            'D4': "i kappa^2 k {3 ln(aa') (d^2 - lap) + 3 H^2 a^2} delta^4, d^2 = a^2 Box + 2 H a d0",
            'basis_units_-ikappa2kprime': res['term2_log']},
        'hidden_delta_normal_parts': {
            'convention': "canonical split: delta terms + terms with at most one time derivative on i Delta_cf;"
                          " constant coincident parts A_c = -k Pc, B_c = -k/(D-2), C_c = k/((D-2)(D-3));"
                          " coefficient of i kappa^2 lap delta^D (all hidden terms are S4, c4 form)",
            'per_term_symbolic': {'term1': 0, 'term2': '-C_A A_c', 'term3': 'A_c', 'term4': 'A_c', 'term5': '-B_c',
                                  'term6': '-B_c', 'term7': '-B_c', 'term8': 0, 'term9': 'C_C C_c'},
            'terms_2_8_9': sp.factor(CA*ksym*Pc + 2*ksym/(D - 3)**2),
            'terms_3_to_7': sp.factor(ksym*(-2*Pc + 3/(D - 2))),
            'total': sp.factor(ksym*((CA - 2)*Pc + 2/(D - 3)**2 + 3/(D - 2))),   # -> k (2/eps - 1/2)
            'note': "complete list; the first version of this hand-off listed only terms 2, 8, 9."
                    " Representation dependent: whoever localizes the normal parts adds only the delta content"
                    " that their representation does not already contain (T16, T17, T23)"},
        'constant_parts_3pt': "y^0 parts of A, B, C in all nine terms, exactly in D: i kappa^2 k {X (d0^2 + lap)"
                              " + [4/(D-2) - 2 Pc] lap} delta^D - kappa^2 k [(C_A - 3) Pc + 4/(D-2) + 2/(D-3)^2]"
                              " lap^2 i Delta_cf; the last coefficient is O(D-4), so this part is local at D = 4",
        'observation_constant_parts_with_T13': "T13 4-point non-log shares + complete constant-part delta content of"
                                               " the 3-point part, units k/H^2, D -> 4: d2 = 11/2, d6 = 11, d4 = -4,"
                                               " d3 = -3: no pole; finite and of counterterm form (row test holds)",
        'observation_log_canonical': "logarithm contributions (terms 1-4, i Delta_A -> k ln(aa')), canonical split:"
                                     " local i kappa^2 k {C_A [ln(aa') (d^2 - 2 lap) + H^2 a^2] + 2 ln(aa') lap} delta^D;"
                                     " nonlocal kappa^2 k {(C_A - 3) ln(aa') lap^2 + (C_A - 1) H (a - a') d0 lap} iDelta_cf"
                                     " -> 2 kappa^2 k H (a - a') d0 lap iDelta_cf at D = 4 (no ln(aa'));"
                                     " local + T13 corrected finite 4-point terms = O(D-4) (T15, G08)",
        'observation_local_poles_with_T13': "d_j(T13 4-pt) + d_j(T14 3-pt local), Laurent at D = 4: d2 = 11/2, d6 = 11,"
                                            " d4 = -2/eps - 7/2, d3 = -3 (units k/H^2): the d2 and d6 poles cancel (T23)",
    }


if __name__ == '__main__':
    r = assemble()
    print('(22\') coefficients / kappa^2 in the printed order of (22):', r['B22'])
    print('(62\') nine terms (coefficient / kappa^2):')
    for (nm, lab), val in zip(NINE_ORDER, r['B62_ordered']):
        desc = [s[2] for s in STRUCTURES if s[0] == nm][0].replace('.', 'iD' + str(lab)[1])
        print(f'   {desc:40s} : {val}')
    print('   crossed spatial pair  (coeff of (P.Q)(P\'.Q\'), coeff of (P.Q\')(Q.P\')) :', r['B62_cross'])
    print('(63\') C_A =', r['B63']['C_A'], ',  C_C =', r['B63']['C_C'])
    print('c_delta (coefficient of i delta^D in d_0 d\'_0 iDcf) =', r['c_delta'])
    for nm in ('B64', 'B65', 'B66', 'B67'):
        print(f'({nm[1:]}\') local part, units of -i kappa^2 k\' (exact D):')
        for kk, vv in r[nm].items():
            print(f'     {kk:7s}: {sp.factor(vv)}')
    print('(67\') Laurent expansion in eps = D-4 (units -i kappa^2 k\'):')
    for kk, vv in r['B67_laurent'].items():
        print(f'     {kk:7s}: {sp.expand(vv)}')
    print('log piece of term 2 (delta x k ln(aa\'), units -i kappa^2 k\', exact D):')
    for kk, vv in r['term2_log'].items():
        print(f'     {kk:7s}: {sp.factor(vv)}')
    # sequential pass
    rC = assemble(CORRECTED_INPUTS)
    keys = ('B22', 'B62_ordered', 'B64', 'B65', 'B66', 'B67', 'term2_log')

    def eqv(x, y):
        if isinstance(x, dict):
            return all(sp.simplify(sp.sympify(x[kk]) - sp.sympify(y[kk])) == 0 for kk in x)
        return all(sp.simplify(sp.sympify(u) - sp.sympify(v)) == 0 for u, v in zip(x, y))
    print('\nsequential pass: assemble(CORRECTED_INPUTS) == assemble(INPUTS):', all(eqv(rC[kk], r[kk]) for kk in keys))
    co = corrected_outputs(rC)
    print('corrected outputs:')
    for kk in ('X', 'd_shares_units_k_over_H2', 'row_test_T10', 'counterterm_shares_BC_convention'):
        print(f'   {kk}: {co[kk]}')
    print('   d_j Laurent (1/eps residue, finite):',
          {kk: tuple(sp.nsimplify(v) for v in (sp.expand(laurent(vv)).coeff(eps, -1), sp.expand(laurent(vv)).coeff(eps, 0)))
           for kk, vv in co['d_shares_units_k_over_H2'].items()})
    for kk in ('local_kernel', 'after_counterterms', 'printed_extra_H4', 'observation_log_canonical',
               'observation_local_poles_with_T13', 'constant_parts_3pt', 'observation_constant_parts_with_T13'):
        print(f'   {kk}: {co[kk]}')
    for kk, vv in co['hidden_delta_normal_parts'].items():
        print(f'   hidden_delta_normal_parts[{kk}]: {vv}')
    htot = sp.expand(laurent(co['hidden_delta_normal_parts']['total']/sp.Symbol('k')))
    print('   hidden total / k, Laurent (residue, finite):',
          (sp.nsimplify(htot.coeff(eps, -1)), sp.nsimplify(htot.coeff(eps, 0))))
    for kk, vv in co['term2_log_inner_delta'].items():
        if kk != 'basis_units_-ikappa2kprime':
            print(f'   term2_log_inner_delta[{kk}]: {vv}')
