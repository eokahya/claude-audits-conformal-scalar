"""derived.py -- T04 derived targets and assemble(inputs).

Task T04 (Paper A arXiv:1409.7753v2): the conformal-conformal 3-point setup, Eqs. (23)-(27), (60)-(67), (134),
and Paper B (arXiv:1704.05880v3) Eq. (20).

Purpose
    Recompute every T04 target, at general D, from an inputs dictionary.  The default inputs are the printed
    inputs of printed_inputs.py (A (22) vertex and kappa_t, A (44)-(46) tensor factors).  A later correction of an
    input (vertex coefficient, kappa_t, tensor factors) is propagated by calling assemble() with a modified
    dictionary.  The printed targets are imported only for the comparison step at the end.

Method (the analytic derivation of the chapter, Sec. "Derivation", coded at general D)
    (i)   delta S_3/delta phi = 2 c3 phi Rhat for L_3pt = c3 phi^2 Rhat, Rhat = -d^2 h + d_mu d_nu h^{mu nu};
          -iM^2_3pt = < i dS/dphi(x) i dS/dphi(x') >_0 = i^2 (2 c3)^2 iDelta_cf <Rhat(x) Rhat(x')>_0 .
    (ii)  <Rhat Rhat'> = Pi_{mu nu}(d) i[^{mu nu} Delta^{rho sigma}] Pi_{rho sigma}(d'),
          Pi_{mu nu}(P) = P_mu P_nu - eta_{mu nu} P^2  (structure lemma).
    (iii) T^I written on the invariant basis built from u_mu = delta^0_mu and etabar (BASIS_DOC); each basis element
          contracted with Pi(P) Pi(P') in closed form at general D; then A (61) on functions of x-x'
          (nabla'^2 -> nabla^2, grad.grad' -> -nabla^2).
    (iv)  read off the seven coefficients of A (66), the flat relations implied by A (134), and the (60) grouping.

Expected result
    prefactor of (26) = -4 kappa_t^2 (printed -kappa_t^2);  (60) bracket identical to the printed bracket;
    C1a, C2a, C3a, Cb, C2c as printed; C1c = 2(D-1)^2/((D-3)(D-2)) and C3c = -2(D-1)/((D-3)(D-2))
    (printed 2(D-2)^2/((D-3)(D-2)) and (D-1)/((D-3)(D-2))); (134) holds; flat relations hold for the derived
    coefficients and fail for the printed C1c, C3c.

Sequential pass
    No ledger entry changes a T04 input value (printed_inputs.LEDGER_STATUS; ledger T01-1 ... T10-9, T03-1 ... T03-6,
    T13-1 ... T13-7c), so assemble(corrected) == assemble(printed) (checked below).  corrected_outputs() returns the
    machine-readable results later tasks must use: the prefactor -4 kappa_t^2 (ledger T04-1), the corrected seven
    coefficients (T04-2), the per-type brackets, the flat relations, the bookkeeping factors for the printed Tables I-IV
    / (123) (hand-off to T11/T12), the rescaled T10-4 residual of Paper A, and the propagation into Paper C (whose
    Table I is Paper A's Table IV with the same kappa_t^2 header).

Runtime  ~2 s.     Run:  python3 derived.py
"""
import sympy as sp
import printed_inputs as PI

D = PI.D
kappa = PI.kappa
# commuting placeholders for derivative monomials acting on ONE function of (x;x'):
#   t = d0^2, tp = d0'^2, s = nabla^2, sP = nabla'^2, q = d0 d0', w = grad.grad' (= sum_i d_i d'_i)
t, tp, s, sP, q, w = sp.symbols('t tp s sP q w')

BASIS = ('E1', 'E2', 'E3', 'E4a', 'E4b', 'E5')
BASIS_DOC = """invariant basis (u_mu = delta^0_mu, etabar = eta + u u), symmetric within the pairs (mu nu), (rho sigma):
  E1  = etabar_{mu rho} etabar_{nu sigma} + etabar_{mu sigma} etabar_{nu rho}
  E2  = etabar_{mu nu} etabar_{rho sigma}
  E3  = u_mu etabar_{nu rho} u_sigma + u_mu etabar_{nu sigma} u_rho + u_nu etabar_{mu rho} u_sigma + u_nu etabar_{mu sigma} u_rho
  E4a = u_mu u_nu etabar_{rho sigma}         E4b = etabar_{mu nu} u_rho u_sigma
  E5  = u_mu u_nu u_rho u_sigma"""


def T_basis(Dsym):
    """Basis coefficients of A (44)-(46) (derived rewriting; verified against T_components in verify_basis())."""
    return {'A': {'E1': sp.Integer(1), 'E2': -2 / (Dsym - 3)},
            'B': {'E3': sp.Integer(-1)},
            'C': {'E2': 2 / ((Dsym - 3) * (Dsym - 2)), 'E4a': 2 / (Dsym - 2), 'E4b': 2 / (Dsym - 2),
                  'E5': 2 * (Dsym - 3) / (Dsym - 2)}}


def flat_tensor_basis(Dsym):
    """2 eta_{mu(rho} eta_{sigma)nu} - 2/(D-2) eta_{mu nu} eta_{rho sigma} on the basis (eta = etabar - u u)."""
    return {'E1': sp.Integer(1), 'E3': sp.Integer(-1), 'E5': 2 - 2 / (Dsym - 2),
            'E2': -2 / (Dsym - 2), 'E4a': 2 / (Dsym - 2), 'E4b': 2 / (Dsym - 2)}


def basis_components(Dv):
    """Component arrays (lower indices) of the basis elements, for verify_basis()."""
    u = [1 if m == 0 else 0 for m in range(Dv)]
    eta = [[(-1 if m == 0 else 1) if m == n else 0 for n in range(Dv)] for m in range(Dv)]
    eb = [[eta[m][n] + u[m] * u[n] for n in range(Dv)] for m in range(Dv)]
    return {
        'E1': lambda m, n, r, s_: eb[m][r] * eb[n][s_] + eb[m][s_] * eb[n][r],
        'E2': lambda m, n, r, s_: eb[m][n] * eb[r][s_],
        'E3': lambda m, n, r, s_: (u[m] * eb[n][r] * u[s_] + u[m] * eb[n][s_] * u[r] + u[n] * eb[m][r] * u[s_]
                                   + u[n] * eb[m][s_] * u[r]),
        'E4a': lambda m, n, r, s_: u[m] * u[n] * eb[r][s_],
        'E4b': lambda m, n, r, s_: eb[m][n] * u[r] * u[s_],
        'E5': lambda m, n, r, s_: u[m] * u[n] * u[r] * u[s_]}


def verify_basis(dims=(4, 5, 6, 7)):
    """Check T_basis against the literal component transcription of A (44)-(46), exactly, for integer D."""
    ok = True
    for Dv in dims:
        Tc = PI.T_components(Dv)
        Ec = basis_components(Dv)
        Tb = T_basis(sp.Integer(Dv))
        idx = range(Dv)
        for I in 'ABC':
            for m in idx:
                for n in idx:
                    for r in idx:
                        for s_ in idx:
                            val = sum(c * Ec[e](m, n, r, s_) for e, c in Tb[I].items())
                            if sp.simplify(val - Tc[I](m, n, r, s_)) != 0:
                                ok = False
    return ok


def basis_contraction(Dsym):
    """Pi_{mu nu}(P) E^{mu nu rho sigma} Pi_{rho sigma}(P') for each basis element, closed form at general D.

    Indices raised with eta (u^mu = -delta^mu_0); Pi_{00}(P) = P_0^2 - eta_00 P^2 = s;
    etabar^{mu nu} Pi_{mu nu}(P) = s - (D-1) P^2;  Pi_{0j}(P) = P_0 P_j;  P^2 = -t + s,  P'^2 = -tp + sP.
    """
    P2, Pp2 = -t + s, -tp + sP
    trb, trbp = s - (Dsym - 1) * P2, sP - (Dsym - 1) * Pp2
    return {'E1': 2 * (w**2 - Pp2 * s - P2 * sP + (Dsym - 1) * P2 * Pp2),
            'E2': trb * trbp,
            'E3': 4 * q * w,
            'E4a': s * trbp,
            'E4b': trb * sP,
            'E5': s * sP}


def basis_traces(Dsym):
    """Traces of the basis elements used for the paper's grouping of (60).

    'tt'   : eta_{mu nu} eta_{rho sigma} E^{mu nu rho sigma}
    'R'    : eta_{rho sigma} E^{mu nu rho sigma} = alpha etabar^{mu nu} + beta u^mu u^nu   -> (alpha, beta)
    'L'    : eta_{mu nu} E^{mu nu rho sigma}     = alpha etabar^{rho sigma} + beta u^rho u^sigma
    """
    return {'tt': {'E1': 2 * (Dsym - 1), 'E2': (Dsym - 1)**2, 'E3': 0, 'E4a': -(Dsym - 1), 'E4b': -(Dsym - 1),
                   'E5': 1},
            'R': {'E1': (2, 0), 'E2': (Dsym - 1, 0), 'E3': (0, 0), 'E4a': (0, Dsym - 1), 'E4b': (-1, 0),
                  'E5': (0, -1)},
            'L': {'E1': (2, 0), 'E2': (Dsym - 1, 0), 'E3': (0, 0), 'E4a': (-1, 0), 'E4b': (0, Dsym - 1),
                  'E5': (0, -1)}}


def _coeff_table(poly_expr):
    P = sp.Poly(sp.expand(poly_expr), t, tp, s, q)
    return {m: sp.factor(c) for m, c in zip(P.monoms(), P.coeffs())}


STRUCT = {(1, 1, 0, 0): 'd0^2 d0p^2', (0, 0, 2, 0): 'nabla^4', (1, 0, 1, 0): 'nabla^2 d0^2',
          (0, 1, 1, 0): 'nabla^2 d0p^2', (0, 0, 1, 1): 'nabla^2 d0 d0p'}


def assemble(inputs=None):
    """Recompute the T04 targets from an inputs dictionary.

    inputs (all optional; defaults = printed inputs):
      'D'                 sympy symbol for the dimension
      'kappa_t'           kappa-tilde (A (19), (22))
      'vertex_coeff'      c3 in L_3pt = c3 phi^2 Rhat  (printed A (22): -kappa_t)
      'T'                 dict I -> {basis element: coefficient}   (printed A (44)-(46): T_basis(D))
      'prefactor_printed' printed overall factor of (26)/(60)/(66) (printed: -kappa_t^2); used for C_eff only
    returns a dict (see the keys below).
    """
    inputs = dict(inputs or {})
    Dsym = inputs.get('D', D)
    kt = inputs.get('kappa_t', PI.kappa_t)
    c3 = inputs.get('vertex_coeff', -kt)
    Tb = inputs.get('T', T_basis(Dsym))
    pref_printed = inputs.get('prefactor_printed', -kt**2)

    out = {}
    out['dS_dphi_coeff'] = sp.simplify(2 * c3)                     # (24)-(25): dS/dphi = 2 c3 phi Rhat
    out['dS3a_coeff_phi_box_h'] = sp.simplify(-2 * c3)             # coefficient of phi d^2 h  (Rhat = -d^2 h + ...)
    out['dS3b_coeff_phi_ddh'] = sp.simplify(2 * c3)                # coefficient of phi d_mu d_nu h^{mu nu}
    out['prefactor_26'] = sp.simplify(sp.I**2 * (2 * c3)**2)       # (26): i^2 (2 c3)^2
    out['ratio_printed_to_derived'] = sp.simplify(pref_printed / out['prefactor_26'])

    con = basis_contraction(Dsym)
    out['bracket'] = {I: sp.expand(sum(c * con[e] for e, c in Tb[I].items())) for I in Tb}
    hom = {sP: s, w: -s}                                            # A (61) on functions of x - x'
    out['bracket_hom'] = {I: sp.expand(v.subs(hom)) for I, v in out['bracket'].items()}

    tabs = {I: _coeff_table(v) for I, v in out['bracket_hom'].items()}
    out['coeff_tables'] = tabs
    g = lambda I, m: tabs[I].get(m, sp.Integer(0))
    C = {'C1a': g('A', (1, 1, 0, 0)), 'C2a': g('A', (0, 0, 2, 0)), 'C3a': g('A', (1, 0, 1, 0)),
         'Cb': g('B', (0, 0, 1, 1)),
         'C1c': g('C', (1, 1, 0, 0)), 'C2c': g('C', (0, 0, 2, 0)), 'C3c': g('C', (1, 0, 1, 0))}
    out['C'] = {k: sp.factor(v) for k, v in C.items()}
    extra = {}
    for I in Tb:
        for m, c in tabs[I].items():
            used = (I in 'AC' and m in [(1, 1, 0, 0), (0, 0, 2, 0), (1, 0, 1, 0), (0, 1, 1, 0)]) or \
                   (I == 'B' and m == (0, 0, 1, 1))
            if not used and c != 0:
                extra[(I, STRUCT.get(m, str(m)))] = c
        if I in 'AC':
            asym = sp.simplify(g(I, (1, 0, 1, 0)) - g(I, (0, 1, 1, 0)))
            if asym != 0:
                extra[(I, 'nabla^2 d0^2 minus nabla^2 d0p^2')] = asym
    out['extra_structures'] = extra                                 # must be empty for the 7-structure form (66)
    out['C_eff_with_printed_prefactor'] = {k: sp.factor(v / out['ratio_printed_to_derived'])
                                           for k, v in out['C'].items()}

    # paper's grouping of (60): trace-trace, single traces, double contraction
    tr = basis_traces(Dsym)
    grp = {}
    for I, cI in Tb.items():
        grp[I] = dict(
            trtr=sp.factor(sum(c * tr['tt'][e] for e, c in cI.items())),
            R_alpha=sp.factor(sum(c * tr['R'][e][0] for e, c in cI.items())),
            R_beta=sp.factor(sum(c * tr['R'][e][1] for e, c in cI.items())),
            L_alpha=sp.factor(sum(c * tr['L'][e][0] for e, c in cI.items())),
            L_beta=sp.factor(sum(c * tr['L'][e][1] for e, c in cI.items())))
    out['grouping_60'] = grp

    # flat relations (A (134)): equal functions, d'_0 = -d0 on functions of x - x'
    flat = sp.expand(sum(out['bracket_hom'].values()).subs({tp: t, q: -t}))
    target = sp.expand(-2 * (Dsym - 1) / (Dsym - 2) * (t - s)**2)
    out['flat_sum'] = sp.factor(flat)
    out['flat_residual'] = sp.simplify(flat - target)
    Cd = out['C']
    out['flat_relations'] = {
        'R1: C1a+C1c+2(D-1)/(D-2)': sp.simplify(Cd['C1a'] + Cd['C1c'] + 2 * (Dsym - 1) / (Dsym - 2)),
        'R2: C2a+C2c+2(D-1)/(D-2)': sp.simplify(Cd['C2a'] + Cd['C2c'] + 2 * (Dsym - 1) / (Dsym - 2)),
        'R3: 2(C3a+C3c)-Cb-4(D-1)/(D-2)': sp.simplify(2 * (Cd['C3a'] + Cd['C3c']) - Cd['Cb'] - 4 * (Dsym - 1) / (Dsym - 2))}
    Tsum = {e: sp.simplify(sum(Tb[I].get(e, 0) for I in Tb) - flat_tensor_basis(Dsym).get(e, 0)) for e in BASIS}
    out['T_sum_minus_flat_134'] = Tsum
    out['k_ln_aa_annihilated'] = True   # every term of (26) has >=1 d and >=1 d' (see check_klog_contact.py)
    return out


def flat_relations_of(Cdict, Dsym=D):
    """The three flat relations evaluated on any set of seven coefficients (used for the printed (67))."""
    return {'R1': sp.simplify(Cdict['C1a'] + Cdict['C1c'] + 2 * (Dsym - 1) / (Dsym - 2)),
            'R2': sp.simplify(Cdict['C2a'] + Cdict['C2c'] + 2 * (Dsym - 1) / (Dsym - 2)),
            'R3': sp.simplify(2 * (Cdict['C3a'] + Cdict['C3c']) - Cdict['Cb'] - 4 * (Dsym - 1) / (Dsym - 2))}


def printed60_to_tsq(expr):
    """Map the printed (60) placeholders (d0, d0p, L) to the monomials (t, tp, s, q) used here."""
    e = sp.Poly(sp.expand(expr), PI.d0, PI.d0p, PI.L)
    res = 0
    for (a, b, c), cf in zip(e.monoms(), e.coeffs()):
        if a % 2 == 0 and b % 2 == 0:
            res += cf * t**(a // 2) * tp**(b // 2) * s**c
        elif a % 2 == 1 and b % 2 == 1:
            res += cf * q * t**((a - 1) // 2) * tp**((b - 1) // 2) * s**c
        else:
            raise ValueError('odd single time derivative in printed (60)')
    return sp.expand(res)


def inputs_from(indict):
    """Map a printed-input dictionary (printed_inputs.as_dict(...)) to the parameters of assemble()."""
    return {'kappa_t': indict['kappa_t']['expr'], 'vertex_coeff': indict['22']['coeff'], 'T': T_basis(D)}


def corrected_outputs():
    """T04 corrected outputs (sequential pass), machine-readable, for later tasks (T05-T08, T11, T12, T18, T28, G01, G02).

    All in the rescaled frame (ledger T01-2c) and in the definition sign of A (13).
    """
    R = assemble(inputs_from(PI.as_dict('corrected')))
    kt = PI.kappa_t
    xi = (D - 2) / (4 * (D - 1))
    H = PI.H
    mult_I_III = H**(D - 4) / (4 * sp.pi)**(D / 2) * sp.gamma(D / 2) / ((D - 4) * (D - 3))
    return {
        'definition': "-iM~^2_3pt = < i dS3/dphi~(x) i dS3/dphi~(x') >_0,  L_3pt = -kappa_t phi~^2 R1,  R1 = d.d.h - d^2 h",
        'prefactor': R['prefactor_26'],                                  # -4 kappa_t^2   (printed -kappa_t^2: ledger T04-1)
        'prefactor_xi_form': sp.simplify(-xi**2 * kappa**2),            # equal to -4 kappa_t^2
        'scalar_line': '(aa\')^(D/2-1) F(y)  (F = A (34); ledger T02-2: (aa\')^(D/2-1) on the scalar line only)',
        'C': dict(R['C']),                                              # corrected seven coefficients (ledger T04-2)
        'C_D4': {k_: v.subs(D, 4) for k_, v in R['C'].items()},
        'C_eff_with_printed_prefactor': dict(R['C_eff_with_printed_prefactor']),   # = 4 C, if -kappa_t^2 is kept
        'bracket_per_type_after_61': {I: sp.factor(v) for I, v in R['bracket_hom'].items()},   # t=d0^2,tp=d0'^2,s=nabla^2,q=d0 d0'
        'flat_relations_zero': R['flat_relations'],
        'k_ln_aa': 'annihilated exactly by every term (two d and two d\' per term)',
        'contact_terms': 'multiply F(y); vanish in dimensional regularization -> no local term at the stage of (66)',
        'table_multiplier_I_III_corrected': sp.factor(-4 * sp.I * kt**2 * mult_I_III),
        'table_multiplier_I_III_printed': sp.factor(+sp.I * kt**2 * mult_I_III),
        'table_IV_multiplier_corrected': sp.factor(-4 * kt**2 * H**4 / (4 * sp.pi)**4),
        'table_IV_multiplier_printed_in_123': sp.factor(+kt**2 * H**4 / (4 * sp.pi)**4),
        'factor_on_printed_123_terms_if_entries_right': {'d_i (as -i kappa^2 a^2 d_i)': 4,
                                                        '9 i kappa^2/40 H^3 a d0 delta^4 term': -4,
                                                        'Table IV': -4},
        # T10-4 (i) residual of Paper A, recomputed with the T04 normalization and the definition sign
        # (D = 4; units i kappa^2 S delta^4/(16 pi^2), S = H^2 a^2 Box or H^3 a d0; printed table entries; see
        # check_seq_T04.py (E)):
        'T10_4_residual_paper_A': {'X2 (H^2 a^2 Box)': sp.Rational(-7, 20), 'X6 (H^3 a d0)': sp.Rational(-9, 10),
                                   'X6 - 2 X2': sp.Rational(-1, 5),
                                   'X6 - 2 X2 with the T10-5 gamma2 correction': sp.Integer(0)},
        'paper_C': ('C Table I = A Table IV row by row (C p. 10; header kappa_t^2 = ((D-2)/(8(D-1)))^2 kappa^2, kept by '
                    'Erratum E item 3) and enters C (11), (34), (43) as "+Table I": the corrected CC-CC nonlocal part is '
                    '-4 x Table I (after the T12 corrections of the entries).  The 9/40 H^3 a d0 term of C (11)/(34)/(43) '
                    'is A\'s (same correction as in A (123), subject to T10-4/T10-5/T11).  A\'s share of the d_i of C '
                    '(35)-(39) scales by 4 (absorbed by the counterterms).'),
        'physical_frame': '-iM^2_phys,3pt = (aa\')^(D/2-1) (-iM~^2_3pt) = -4 kappa_t^2 (aa\')^(D-2) F(y) <R1 R1\'>_0',
    }


DERIVED = assemble()

if __name__ == '__main__':
    R = DERIVED
    print('T04 derived targets (general D), from the printed inputs A (22), (19), (44)-(46), (13), (63)')
    print(BASIS_DOC)
    print('basis decomposition of A (44)-(46) equals the literal components (D=4..7):', verify_basis())
    print()
    p24, p25 = PI.PRINTED_TARGETS['24']['coeff_phi_box_h'], PI.PRINTED_TARGETS['25']['coeff_phi_ddh']
    print('(24): coefficient of phi d^2 h in dS3a/dphi:  derived =', sp.factor(R['dS3a_coeff_phi_box_h']),
          '  printed =', sp.factor(p24), '  equal:', sp.simplify(R['dS3a_coeff_phi_box_h'] - p24) == 0)
    print('(25): coefficient of phi d_mu d_nu h^{mu nu}:  derived =', sp.factor(R['dS3b_coeff_phi_ddh']),
          '  printed =', sp.factor(p25), '  equal:', sp.simplify(R['dS3b_coeff_phi_ddh'] - p25) == 0)
    print('(26): overall factor  derived =', sp.factor(R['prefactor_26']), ' = -4 kappa_t^2;  printed =',
          sp.factor(PI.PRINTED_TARGETS['26']['prefactor']), ' = -kappa_t^2;  printed/derived =',
          R['ratio_printed_to_derived'])
    Rv = assemble({'vertex_coeff': -PI.kappa_t / 2})
    print('      diagnostic variant: dropping the factor 2 of d(phi^2)/dphi at both vertices gives the prefactor',
          sp.factor(Rv['prefactor_26']), '(= printed:', sp.simplify(Rv['prefactor_26'] - PI.PRINTED_TARGETS['26']['prefactor']) == 0, ')')
    print()
    print('(60) bracket per I after A (61):  derived - printed')
    for I in 'ABC':
        diff = sp.simplify(R['bracket_hom'][I] - printed60_to_tsq(PI.P60[I]))
        print('   %s : derived = %s' % (I, sp.factor(R['bracket_hom'][I])))
        print('       difference to printed (60) = %s' % diff)
    print()
    print('(60) grouping (trace-trace; single traces alpha etabar + beta u u; per I):')
    for I in 'ABC':
        print('   %s : %s' % (I, R['grouping_60'][I]))
    print()
    print('(67) seven coefficients (w.r.t. the derived prefactor -4 kappa_t^2):')
    for k_ in ['C1a', 'C2a', 'C3a', 'Cb', 'C1c', 'C2c', 'C3c']:
        dv, pv = R['C'][k_], PI.P67[k_]
        print('   %-4s derived = %-28s printed = %-28s equal: %s   (D=4: %s vs %s)' % (
            k_, dv, sp.factor(pv), sp.simplify(dv - pv) == 0, dv.subs(D, 4), sp.simplify(pv).subs(D, 4)))
    print('   structures outside the seven of (66):', R['extra_structures'] or 'none')
    print('   coefficients to be used with the PRINTED prefactor -kappa_t^2 (= 4 x derived C):')
    print('     ', {k_: v for k_, v in R['C_eff_with_printed_prefactor'].items()})
    print()
    print('(134): T^A+T^B+T^C minus flat tensor, basis coefficients:', R['T_sum_minus_flat_134'])
    print('flat check: sum of brackets with A=B=C, d0p=-d0  =', R['flat_sum'],
          '  residual vs -2(D-1)/(D-2) d^4:', R['flat_residual'])
    print('flat relations, derived (67):', R['flat_relations'])
    print('flat relations, printed (67):', flat_relations_of(PI.P67))
    print()
    print('SEQUENTIAL PASS')
    Rp = assemble(inputs_from(PI.as_dict('printed')))
    Rc = assemble(inputs_from(PI.as_dict('corrected')))
    same = all(sp.simplify(Rp['C'][k_] - Rc['C'][k_]) == 0 for k_ in Rp['C']) and \
        sp.simplify(Rp['prefactor_26'] - Rc['prefactor_26']) == 0
    print('   assemble(corrected inputs) == assemble(printed inputs):', same)
    CO = corrected_outputs()
    print('   corrected prefactor:', CO['prefactor'], '  = -xi^2 kappa^2:', sp.simplify(CO['prefactor'] - CO['prefactor_xi_form']) == 0)
    print('   corrected C:', CO['C'])
    print('   corrected C at D=4:', CO['C_D4'])
    print('   Table I-III multiplier: corrected', CO['table_multiplier_I_III_corrected'], ';  printed', CO['table_multiplier_I_III_printed'])
    print('   Table IV multiplier   : corrected', CO['table_IV_multiplier_corrected'], ';  printed (+Table IV in (123))', CO['table_IV_multiplier_printed_in_123'])
    print('   factors on the printed (123) terms (if the table entries are right):', CO['factor_on_printed_123_terms_if_entries_right'])
    print('   T10-4 residual of Paper A with the T04 normalization (D=4, units i kappa^2 S delta^4/(16 pi^2)):',
          CO['T10_4_residual_paper_A'])
    print('   Paper C:', CO['paper_C'])
    print()
    print('VERDICTS (ledger labels of new errors: T04-1 factor, T04-2 C1c/C3c, T04-3 index placement)')
    rows = [
        ('A (23)', 'confirmed', 'four products of dS3a, dS3b at x and x\''),
        ('A (24)-(25)', 'confirmed', 'explicit factors 2 from d(phi^2)/dphi'),
        ('A (26) structure, signs, sign vs definition', 'confirmed', 'definition sign; all d act on the graviton'),
        ('A (26) overall factor [T04-1]', 'substantive', 'derived -4 kappa_t^2, printed -kappa_t^2 (1/4); carried to (60),(66),(91), Tables I-IV, d_i, (123) [V3, V4]'),
        ('A (26) index placement [T04-3]', 'convention', 'harmless: T^I pair-symmetric'),
        ('A (27)', 'confirmed', 'flat propagator of the rescaled field = (aa\')^(D/2-1) F(y); double meaning of iDcf = ledger T02-2 (inherited)'),
        ('A (60) bracket, every coefficient', 'confirmed', 'term by term'),
        ('A (60) prefactor [T04-1]', 'substantive', 'same item as (26)'),
        ('A (61)', 'confirmed', 'valid on functions of x-x\''),
        ('A (64) drop of k ln(aa\')', 'confirmed', 'exact: annihilated by every term; label = ledger T02-4 (inherited)'),
        ('A (64) contact terms', 'confirmed', 'F x (delta terms) = 0 in dim. reg. (T02 delta rule; analytic argument)'),
        ('A (65)', 'confirmed', 'four structure types'),
        ('A (66) structures', 'confirmed', ''),
        ('A (66) prefactor [T04-1]', 'substantive', 'same item as (26)'),
        ('A (67) C1a C2a C3a Cb C2c', 'confirmed', ''),
        ('A (67) C1c [T04-2]', 'typo', 'WRONG as printed; derived 2(D-1)^2/((D-3)(D-2)); Tables IX, X, XI, XV, XIX use the corrected value [V3]'),
        ('A (67) C3c [T04-2]', 'typo', 'WRONG as printed; derived -2(D-1)/((D-3)(D-2)); Tables XV, XIX use the corrected value [V3]'),
        ('A (134)', 'confirmed', 'identity holds; implies flat relations R1-R3'),
        ('B (20) [T04-1, T04-3]', 'substantive', 'same as A (26) (quotation); not used further inside Paper B'),
    ]
    for r in rows:
        print('   %-48s %-12s %s' % r)
