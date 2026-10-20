"""derived.py -- T13 targets recomputed from an inputs dictionary (assemble).

Purpose
    Recompute, from the printed INPUTS of Paper B [(13), (14), (40)-(48), (55)]
    and the prior-audit Lemma A (KW07 audit, notes ch02, eq. t3-lemmaA), the T13
    targets:
      (17')  the four coefficients of the kinetic 4-point kernel,
      (49')-(51')  the coincident scalar propagators (units of k),
      (52')  the four coincident contractions, exactly in D (A part and B/C parts),
      (53')  the kernel before symmetrisation of ln a, exactly in D,
      (54')  the distributional identity for d^mu(ln a d_mu delta),
      (57')  the final local kernel in the basis
             {ln(aa') H^2 a^2 Box, ln(aa') H^3 a d_0, ln(aa') H^2 lap,
              H^2 a^2 Box, H^3 a d_0, H^2 lap, H^4 a^2} (times delta^D),
             exactly in D, plus its Laurent expansion in eps = D - 4.
    assemble(inputs) returns a dictionary, so a corrected input can be propagated
    by calling assemble() again (e.g. assemble(dict(INPUTS, q14={...}))).

Method
    * Kernel (Lemma A): for S = int K^{mu nu} d_mu phi d_nu phi,
      delta^2 S/delta phi(x) delta phi(x') = -d_mu[(K + K^T)^{mu nu}(x) d_nu delta^D(x-x')].
      With (13): -iM^2 = i sign13 <delta^2 S_K4>, K = pref14 kappa^2 Q^{mu nu}.
    * Contractions: exact symbolic tensor algebra in general D (common.py),
      X = T^A Lambda + T^B b + T^C c, Lambda = i Delta_A(x;x), b, c = i Delta_{B,C}(x;x).
    * Coincidence limits: dimensional regularisation keeps only the y^0 terms of
      (46)-(48) (every other power of y vanishes for Re D < 2, then continued);
      k ln(aa') -> 2 k ln a.
    * ln(aa') symmetrisation and the basis decomposition: action on a test
      function f(eta, x1) [nabla^2 -> d_1^2], exact in D, with a' = H a^2
      (a = -1/(H eta)); the operator a^2 Box of the basis is taken from input (55).
    * The reading of "i Delta_cf" in (47)-(48) (key 'iDcf_in_47_48') does not enter:
      its coincidence limit vanishes in either reading (check_02_coincidence.py).

Expected result (with the printed inputs)
    (17') (i/8, -i/4, -i/2, i);  Lambda/k = -Pc + 2 ln a, b/k = -1/(D-2), c/k = 1/((D-2)(D-3));
    (52') exact-D contractions of the KW07 audit (Task 4);
    (53') -i k^2 { D(D-1)/4 d^mu(Lambda d_mu delta) - D Lambda lap delta }
          + i k^2 k (D-4)/(2(D-2)(D-3)) { D d_0^2 + (D-2) lap } delta ;
    (54') d^mu(ln a d_mu delta) = (1/2) ln(aa') d^2 delta + (1/2) H^2 a^2 delta ;
    (57') i k^2 (k/H^2) { [D(D-1)/4 Pc - D(D-1)/4 ln(aa')] H^2 (a^2 Box + (D-2) H a d_0)
          - [D Pc - D ln(aa')] H^2 lap - D(D-1)/4 H^4 a^2 } delta + O(D-4).

Sequential pass
    CORRECTED_INPUTS (printed_inputs.py) equals INPUTS in value (no ledger entry changes a T13 input);
    __main__ verifies assemble(CORRECTED_INPUTS) == assemble(INPUTS). corrected_outputs() returns the
    machine-readable results that later tasks must use (rescaled frame, exact in D), including the shares
    of the kinetic 4-point part in the d_j of T10's basis S1..S6 and in the ln(aa') basis of B (152).

Runtime
    about 7 s (assemble is run twice by __main__).
"""
import sympy as sp
import common as C
from printed_inputs import INPUTS, CORRECTED_INPUTS, Pc

D, H, t, f, a, L = C.D, C.H, C.t, C.f, C.a_t, C.L_t
I = sp.I


def coincidence_limits(inp):
    """(49')-(51'): Lambda, b, c in units of k, from the y^0 terms of (45)-(48)."""
    k = inp['k']
    N = H**(D - 2)/(4*sp.pi)**(D/2)
    lam_const = sp.simplify(N*inp['A_y0_over_N']/k)            # -> -Pc
    lam_over_k = lam_const + 2*inp['lnaa_coeff_45']*sp.Symbol('lna')   # k ln(aa') -> 2k ln a
    b_over_k = sp.simplify(sp.gammasimp(N*inp['B_y0_over_N']/k))
    c_over_k = sp.simplify(sp.gammasimp(N*inp['C_y0_over_N']/k))
    return {'Lambda_over_k': lam_over_k, 'b_over_k': b_over_k, 'c_over_k': c_over_k}


def contractions(inp, Lam, b, c):
    """(52'): exact-D contractions.  Returns dict with
       X1, X2 (scalars); X3 = (coef etabar^{rs}, coef d^r_0 d^s_0);
       X4 = i[_{a r} D^{r s}] = (coef deltabar^s_a, coef d^0_a d^s_0);
       X4low = <h_m^r h_{r n}> as (coef etabar_{mn}, coef u_m u_n)."""
    TA, TB, TC = C.tensors_symbolic(D, inp['tA'], inp['tB'], inp['tC'])
    X = C.tadd(C.tscale(Lam, TA), C.tscale(b, TB), C.tscale(c, TC))     # X_{m n r s}
    X1 = C.canon0(C.contract(C.contract(X, 'm', 'n'), 'r', 's'))          # eta^{mn} eta^{rs}
    X2 = C.canon0(C.contract(C.contract(X, 'm', 'r'), 'n', 's'))          # eta^{mr} eta^{ns}
    X3 = C.canon2(C.contract(X, 'm', 'n'), 'r', 's')                       # eta^{mn} X_{mnrs}
    X4l = C.canon2(C.contract(X, 'n', 'r'), 'm', 's')                      # eta^{nr} X_{m n r s}
    # raising: etabar^{rs} <- etabar_{rs}; u^r u^s = d^r_0 d^s_0 <- u_r u_s  (two signs)
    X3up = (X3[0], X3[1])
    # one index raised (s): etabar_m^s = deltabar^s_m ; u_m u^s = -d^0_m d^s_0
    X4mix = (X4l[0], -X4l[1])
    return {'X1': sp.factor(X1), 'X2': sp.factor(X2),
            'X3': tuple(sp.factor(v) for v in X3up), 'X4': tuple(sp.factor(v) for v in X4mix),
            'X4low': X4l}


def kernel_Q(inp, con):
    """<Q_{mn}> = sum q_j <monomial_j>, decomposed as Q_ebar etabar_{mn} + Q_uu u_m u_n."""
    q = inp['q14']
    S_eta = q['eta_h2']*con['X1'] + q['eta_hh']*con['X2']          # times eta_{mn} = etabar - uu
    Q_ebar = S_eta + q['h_hmn']*con['X3'][0] + q['hmr_hrn']*con['X4low'][0]
    Q_uu = -S_eta + q['h_hmn']*con['X3'][1] + q['hmr_hrn']*con['X4low'][1]
    return sp.expand(Q_ebar), sp.expand(Q_uu)


def kernel_action(inp, Lam_t, b, c, g=f):
    """(-iM^2 g)(x) / (i kappa^2) for the given coincident limits (Lam_t may depend on t).
       -iM^2 = i sign13 * (-1) * 2 * pref14 * kappa^2 d_mu[<Q^{mn}> d_n delta]."""
    con = contractions(inp, Lam_t, b, c)
    Qe, Qu = kernel_Q(inp, con)
    s = inp['sign13']*(-1)*2*inp['pref14']
    return sp.expand(s*(Qe*C.lap(g) + C.d0(Qu*C.d0(g))))


def structure_coeffs_17(inp):
    """(17'): coefficients of (1) d^m[X1 d_m delta], (2) d^m[X2 d_m delta], (3) d_r[X3^{rs} d_s delta],
       (4) d^a[X4_a^s d_s delta] in -iM^2/kappa^2."""
    s = inp['sign13']*(-1)*2*inp['pref14']
    q = inp['q14']
    return tuple(sp.nsimplify(I*s*q[key]) for key in ('eta_h2', 'eta_hh', 'h_hmn', 'hmr_hrn'))


def basis_actions(g=f, box=None):
    """the seven basis kernels of (57') acting on g; a^2 Box is built from the input (55):
       a^2 Box = c_tt d_0^2 + c_t H a d_0 + c_xx lap."""
    box = box or INPUTS['box55']
    a2B = lambda G: box['c_tt']*C.d0(C.d0(G)) + box['c_t']*H*a*C.d0(G) + box['c_xx']*C.lap(G)
    return {
        'ln_a2Box': H**2*C.sym_ln(a2B, g),
        'ln_Had0': H**3*C.sym_ln(lambda G: a*C.d0(G), g),
        'ln_lap': H**2*C.sym_ln(C.lap, g),
        'a2Box': H**2*a2B(g),
        'Had0': H**3*a*C.d0(g),
        'lap': H**2*C.lap(g),
        'H4a2': H**4*a**2*g,
    }


def _eqs_from_coeffs(dif):
    """split coefficient expressions (in A_ = a, L_ = ln a) into independent equations."""
    eqs = []
    for v in dif.values():
        v = sp.expand(sp.simplify(v)*C.A_sym**8)
        if v == 0:
            continue
        poly = sp.Poly(v, C.L_sym, C.A_sym)
        eqs += [cf for cf in poly.coeffs() if cf != 0]
    return eqs


def decompose(expr_on_f, names=None, box=None):
    """decompose an action on f into the seven basis kernels (unique; checks the remainder)."""
    B = basis_actions(box=box)
    names = names or list(B)
    cs = sp.symbols('c0:%d' % len(names))
    trial = sum(ci*B[nm] for ci, nm in zip(cs, names))
    dif = C.coeffs(sp.expand(trial - expr_on_f))
    eqs = _eqs_from_coeffs(dif)
    sol = sp.solve(eqs, cs, dict=True)
    assert len(sol) == 1, (sol, eqs)
    sol = sol[0]
    out = {nm: sp.simplify(sol.get(ci, 0)) for ci, nm in zip(cs, names)}
    rec = sum(out[nm]*B[nm] for nm in names)
    chk = C.coeffs(sp.expand(rec - expr_on_f))
    assert all(sp.simplify(v) == 0 for v in chk.values()), chk
    return out


def identity_54b(box=None):
    """(54'): d^mu(ln a d_mu delta) in the symmetric basis (and in the paper's basis)."""
    lhs = -C.d0(L*C.d0(f)) + L*C.lap(f)                   # d^mu(L d_mu f), L = L(t)
    # ansatz alpha * ln(aa') d^2 delta + beta * H^2 a^2 delta
    al, be = sp.symbols('alpha beta')
    trial = al*C.sym_ln(C.flat_box) + be*H**2*a**2*f
    dif = C.coeffs(sp.expand(trial - lhs))
    sol = sp.solve(_eqs_from_coeffs(dif), [al, be], dict=True)[0]
    # coefficients of {ln(aa') a^2 Box, ln(aa') H a d_0, ln(aa') lap, a^2 Box, H a d_0, lap, H^2 a^2} delta
    paper_basis = {nm: sp.factor(v*H**2) for nm, v in decompose(sp.expand(lhs), box=box).items()}
    return {'alpha_lnaa_d2': sol[al], 'beta_H2a2': sol[be], 'paper_basis': paper_basis, 'lhs': lhs}


def assemble(inputs=None):
    inp = dict(INPUTS)
    if inputs:
        inp.update(inputs)
    out = {}
    out['eq17'] = structure_coeffs_17(inp)
    cl = coincidence_limits(inp)
    out['eq49_51'] = cl
    k = sp.Symbol('k', positive=True)                    # keep k as a symbol (common factor)
    b = cl['b_over_k']*k
    c = cl['c_over_k']*k
    Lam_sym = sp.Symbol('Lambda')
    con = contractions(inp, Lam_sym, b, c)
    out['eq52'] = con
    # split each contraction into (coefficient of Lambda, B/C remainder in units of k, its D=4 value in units of h)
    hh = sp.Symbol('h')                                   # h = H^2/(16 pi^2); k(D=4) = 2h
    split = {}
    for key in ('X1', 'X2'):
        e = sp.expand(con[key])
        A = sp.factor(e.coeff(Lam_sym))
        F = sp.factor(sp.simplify((e - A*Lam_sym)/k))
        split[key] = {'A': A, 'F_over_k': F, 'F_D4_over_h': sp.simplify(2*F.subs(D, 4))}
    for key in ('X3', 'X4'):
        parts = []
        for comp in con[key]:
            e = sp.expand(comp)
            A = sp.factor(e.coeff(Lam_sym))
            F = sp.factor(sp.simplify((e - A*Lam_sym)/k))
            parts.append({'A': A, 'F_over_k': F, 'F_D4_over_h': sp.simplify(2*F.subs(D, 4))})
        split[key] = {'bar': parts[0], 'd0d0': parts[1]}
    out['eq52_split'] = split
    # (53'): A part and B/C part, exact D, in terms of d^mu(Lambda d_mu) and Lambda lap
    Qe, Qu = kernel_Q(inp, con)
    s = inp['sign13']*(-1)*2*inp['pref14']
    QeA, QuA = sp.expand(Qe).coeff(Lam_sym), sp.expand(Qu).coeff(Lam_sym)
    QeF, QuF = sp.simplify(sp.expand(Qe) - QeA*Lam_sym), sp.simplify(sp.expand(Qu) - QuA*Lam_sym)
    # i kappa^2 s [Qe lap + d0(Qu d0)] with d0(G d0) = -d^mu(G d_mu) + G lap:
    out['eq53'] = {
        'coef_dmu_Lambda_dmu': sp.factor(-s*I*QuA),               # times kappa^2 d^mu(Lambda d_mu delta)
        'coef_Lambda_lap': sp.factor(s*I*(QeA + QuA)),             # times kappa^2 Lambda lap delta
        'BC_d0d0': sp.factor(s*I*QuF),                             # times kappa^2 d_0^2 delta
        'BC_lap': sp.factor(s*I*QeF),                              # times kappa^2 lap delta
    }
    # (54')
    out['eq54'] = identity_54b(box=inp['box55'])
    # (57'): full action with Lambda(t) = k(lam_const + 2 ln a), decomposition into the basis
    lam_const = cl['Lambda_over_k'].subs(sp.Symbol('lna'), 0)
    Lam_t = k*(lam_const + 2*inp['lnaa_coeff_45']*L)
    act = kernel_action(inp, Lam_t, b, c)                      # (-iM^2 f)/(i kappa^2)
    dec = decompose(act, box=inp['box55'])                     # coefficients (units: i kappa^2)
    # paper's normalisation: -iM^2 = i kappa^2 (k/H^2) * sum beta_n B_n  with the basis B_n carrying
    # H^2, H^3, H^4; act = sum c_n B_n (units i kappa^2)  ->  beta_n = c_n H^2 / k
    out['eq57'] = {nm: sp.factor(sp.simplify(v*H**2/k)) for nm, v in dec.items()}
    # Laurent parts of the bracket coefficients (common factor i kappa^2 k/H^2 kept exact)
    out['eq57_laurent'] = {nm: C.laurent_parts(v) for nm, v in out['eq57'].items()}
    out['action57'] = act
    return out


def corrected_outputs(res=None):
    """Machine-readable corrected outputs of T13 (sequential pass), rescaled frame, exact in D.
    Units: the 7 basis coefficients multiply i kappa^2 (k/H^2) [basis] delta^D(x-x'), with
    k = H^(D-2) Gamma(D-1)/((4 pi)^(D/2) Gamma(D/2)) (B (45)); Pc = pi cot(pi D/2).
    T10 basis: S2 = H^2 a^2 Box, S3 = H^4 a^2, S4 = H^2 Lap, S6 = H^3 a d0; ln(aa') O delta acts as L O f + O(L f)."""
    if res is None:
        res = assemble(CORRECTED_INPUTS)
    e57 = res['eq57']
    d = {'d1': 0, 'd2': e57['a2Box'], 'd3': e57['H4a2'], 'd4': e57['lap'], 'd5': 0, 'd6': e57['Had0']}
    row = (sp.simplify(d['d5'] - 2*(D - 2)*d['d1']), sp.simplify(d['d6'] - (D - 2)*(d['d2'] - (D - 2)*d['d1'])))
    lnc = {'ln S2': e57['ln_a2Box'], 'ln S6': e57['ln_Had0'], 'ln S4': e57['ln_lap']}
    return {
        'frame': "rescaled frame: kernel M~^2 of phi~ = a^(D/2-1) phi (T01 (1), (5)); physical M^2 = (aa')^(D/2-1) M~^2",
        'eq17_coeffs': res['eq17'],                                   # (i/8, -i/4, -i/2, i), definition sign of B (13)
        'coincidence_over_k': res['eq49_51'],                         # Lambda/k = -Pc + 2 ln a, b/k, c/k
        'kernel_exact': "-iM~^2_K4pt = i kappa^2 k{D(D-1)/4 [Pc - ln(aa')] d^2 - D [Pc - ln(aa')] Lap - D(D-1)/4 H^2 a^2}"
                        " delta^D + i kappa^2 k (D-4)/(2(D-2)(D-3)) {D d0^2 + (D-2) Lap} delta^D,"
                        " d^2 = a^2 Box + (D-2) H a d0",
        'basis57_exact': e57,                                         # units i kappa^2 k/H^2
        'basis57_laurent': res['eq57_laurent'],                       # (1/eps residue, finite part)
        'd_shares': d,                                                # T10 convention -iM~^2 = i kappa^2 sum d_j S_j delta
        'row_test_T10': row,                                          # (0, 0): passes exactly in D
        'ln_coefficients': lnc,                                       # finite, not of counterterm form
        'counterterm_shares_BC_convention': {'c2': sp.factor(-d['d2']), 'c3': sp.factor(-d['d3']),
                                             'c4': sp.factor(-d['d4'])},   # vertices added (T10-6); V[P2] = H^2 d^2 (T10-4)
        'after_counterterms': "only i kappa^2 (k/H^2){-D(D-1)/4 ln(aa') (S2 + (D-2) S6) + D ln(aa') S4} delta^D remains",
        'physical_finite_H3ad0': 0,                                   # no counterterm-independent H^3 a d0 term
        # k/H^2 = 1/(8 pi^2) = 2/(4 pi)^2 at D = 4; B (152) basis [ln H^2a^2Box, ln H^3 a d0, ln H^4 a^2, ln H^2 Lap]
        'B152_basis_D4_units_ikappa2_over_16pi2': {
            'ln': tuple(sp.nsimplify(2*sp.sympify(v).subs(D, 4)) for v in
                        (e57['ln_a2Box'], e57['ln_Had0'], 0, e57['ln_lap'])),
            'const_H4a2': sp.nsimplify(2*sp.sympify(e57['H4a2']).subs(D, 4))},
    }


if __name__ == '__main__':
    res = assemble()
    print("(17') coefficients [eta h^2, h.h, h h^mn, h^mr h_r^n]:", res['eq17'])
    print("(49'-51') :", res['eq49_51'])
    print("(52') contractions (exact D): coefficient of Lambda = i Delta_A(x;x); B/C part / k; D=4 B/C part / h")
    sp_ = res['eq52_split']
    for kk in ('X1', 'X2'):
        print("    %s : A %s ; BC/k %s ; BC(D=4)/h %s" % (kk, sp_[kk]['A'], sp_[kk]['F_over_k'], sp_[kk]['F_D4_over_h']))
    for kk, lab in (('X3', ('etabar^{rs}', 'd^r_0 d^s_0')), ('X4', ('deltabar^s_a', 'd^0_a d^s_0'))):
        for comp, name in zip(('bar', 'd0d0'), lab):
            v = sp_[kk][comp]
            print("    %s [%s] : A %s ; BC/k %s ; BC(D=4)/h %s" % (kk, name, v['A'], v['F_over_k'], v['F_D4_over_h']))
    print("(53'):", res['eq53'])
    e54 = res['eq54']
    print("(54'): d^mu(ln a d_mu delta) = %s ln(aa') d^2 delta + %s H^2 a^2 delta" %
          (e54['alpha_lnaa_d2'], e54['beta_H2a2']))
    print("       paper basis:", e54['paper_basis'])
    print("(57') bracket coefficients (prefactor i kappa^2 k/H^2), exact D:")
    for kk, vv in res['eq57'].items():
        print("   %-9s %s" % (kk, vv))
    print("(57') Laurent (pole coefficient of 1/eps, finite part):")
    for kk, vv in res['eq57_laurent'].items():
        print("   %-9s %s" % (kk, vv))
    # sequential pass: corrected inputs and corrected outputs
    resC = assemble(CORRECTED_INPUTS)
    same = all(sp.simplify(sp.sympify(resC['eq57'][kk]) - sp.sympify(res['eq57'][kk])) == 0 for kk in res['eq57'])
    same = same and resC['eq17'] == res['eq17'] and resC['eq53'] == res['eq53'] and resC['eq49_51'] == res['eq49_51']
    print("\nsequential pass: assemble(CORRECTED_INPUTS) == assemble(INPUTS):", same)
    co = corrected_outputs(resC)
    print("corrected outputs (units i kappa^2 k/H^2 unless stated):")
    for kk in ('d_shares', 'row_test_T10', 'ln_coefficients', 'counterterm_shares_BC_convention',
               'physical_finite_H3ad0', 'B152_basis_D4_units_ikappa2_over_16pi2'):
        print("   %-34s %s" % (kk, co[kk]))
    print("   kernel:", co['kernel_exact'])
