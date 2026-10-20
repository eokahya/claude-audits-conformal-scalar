"""printed_inputs.py -- printed INPUTS of task T18, as sympy objects with their source.

Task T18: Paper B (S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3, "... II: kinetic-conformal cross terms"),
the kinetic-conformal cross part of the 3-point self-mass-squared: normalization, contraction and local part.
Targets (NOT in this file, see printed_targets.py): B (23)-(28), (104)-(108), (113)-(120) and Paper A (29).

Every entry carries its source (paper, equation, arXiv version, PDF page).  Values were read from page renders
at 200 and 300 dpi (pdftoppm), not from the pdftotext dump.  Allowed inputs (task plan): B (13), (19), (21),
(40)-(51), (58)-(60); the prior 3-point derivative rule (KW07 audit, Ch. 3 Task 6).  B (31) (definition of y)
and B (36)-(38) (the operators D_I that appear in (41)) are used only as definitions/context.

Contents
    INPUTS                  dictionary: equation label -> dict(src=..., expr=..., [coefficient data])
    E-basis                 T^I = sum_k c_{Ik}(D) E_k with D-independent integer tensors E1..E5 (see derived.py)
    T_components(Dv)        literal component transcription of B (42)-(44) (all indices down)
    A_coeffs / B_coeffs / C_coeffs   coefficients of the series (46)-(48) (integer and D-dependent powers)
    LEDGER_EFFECTS          sequential pass (resumed; ledger up to T17): the ledger entries of earlier tasks that
                            touch a T18 input, and how; the later entries (T05-T07, T09, T10, T13-T17) are listed
                            with the statement that they touch no T18 input
    CORRECTED_INPUTS        sequential pass: the inputs with our corrected values (equal in value to INPUTS for every
                            T18 derivation input; the Weyl-mode CHECK uses the corrected CC-CC prefactor of T04-1)
    COINCIDENCE_T03         sequential pass: coincidence data of T03 (corrected output (5)), used only as an
                            independent route in check_seq_hidden_delta.py

Run `python3 printed_inputs.py` to print the table.   Runtime: < 1 s.
"""
import sympy as sp

D, kappa, H = sp.symbols('D kappa H', positive=True)
a = sp.Symbol('a', positive=True)
y = sp.Symbol('y', positive=True)
n = sp.Symbol('n', integer=True, nonnegative=True)

kappa_t = (D - 2) / (8 * (D - 1)) * kappa           # B (19): kappa~ == (D-2)/(8(D-1)) x kappa
Nrm = H**(D - 2) / (4 * sp.pi)**(D / 2)              # common prefactor of (45)-(48), (58)

# ----------------------------------------------------------------------------------------------------------
# coefficients of the series (46)-(48):  f(y) = Nrm * [ sum_n c_int(n) (y/4)^n + sum_n c_frac(n) (y/4)^(n-D/2+2) ]
# plus the leading term Gamma(D/2-1) (4/y)^(D/2-1) (written separately: 'lead')
# ----------------------------------------------------------------------------------------------------------
def A_coeffs():
    """B (46), p. 6: A(y) = Nrm { Gamma(D/2-1)(4/y)^(D/2-1) + Gamma(D/2+1)/(D/2-2) (4/y)^(D/2-2)
       - pi cot(pi D/2) Gamma(D-1)/Gamma(D/2) + sum_{n>=1} [ (1/n) Gamma(n+D-1)/Gamma(n+D/2) (y/4)^n
       - 1/(n-D/2+2) Gamma(n+D/2+1)/Gamma(n+2) (y/4)^(n-D/2+2) ] }."""
    lead = sp.gamma(D / 2 - 1)                                       # coefficient of (4/y)^(D/2-1)
    sub = sp.gamma(D / 2 + 1) / (D / 2 - 2)                          # coefficient of (4/y)^(D/2-2)
    const = -sp.pi * sp.cot(sp.pi * D / 2) * sp.gamma(D - 1) / sp.gamma(D / 2)
    c_int = lambda m: sp.gamma(m + D - 1) / (m * sp.gamma(m + D / 2))          # (y/4)^m, m >= 1
    c_frac = lambda m: -sp.gamma(m + D / 2 + 1) / ((m - D / 2 + 2) * sp.gamma(m + 2))   # (y/4)^(m-D/2+2), m>=1
    return dict(lead=lead, sub=sub, const=const, c_int=c_int, c_frac=c_frac, nmin=1)


def B_coeffs():
    """B (47), p. 7: i Delta_B = 'i Delta_cf' - Nrm sum_{n>=0} { Gamma(n+D-2)/Gamma(n+D/2) (y/4)^n
       - Gamma(n+D/2)/Gamma(n+2) (y/4)^(n-D/2+2) }.  Here 'i Delta_cf' must be the y-function F(y) of (58)
       (as in KW07 (I.27)); its leading coefficient is Gamma(D/2-1)."""
    lead = sp.gamma(D / 2 - 1)
    c_int = lambda m: -sp.gamma(m + D - 2) / sp.gamma(m + D / 2)
    c_frac = lambda m: sp.gamma(m + D / 2) / sp.gamma(m + 2)
    return dict(lead=lead, c_int=c_int, c_frac=c_frac, nmin=0)


def C_coeffs():
    """B (48), p. 7: i Delta_C = 'i Delta_cf' + Nrm sum_{n>=0} { (n+1) Gamma(n+D-3)/Gamma(n+D/2) (y/4)^n
       - (n-D/2+3) Gamma(n+D/2-1)/Gamma(n+2) (y/4)^(n-D/2+2) }  ('i Delta_cf' = F(y), leading Gamma(D/2-1))."""
    lead = sp.gamma(D / 2 - 1)
    c_int = lambda m: (m + 1) * sp.gamma(m + D - 3) / sp.gamma(m + D / 2)
    c_frac = lambda m: -(m - D / 2 + 3) * sp.gamma(m + D / 2 - 1) / sp.gamma(m + 2)
    return dict(lead=lead, c_int=c_int, c_frac=c_frac, nmin=0)


# ----------------------------------------------------------------------------------------------------------
# tensor factors (42)-(44) in the D-independent basis E1..E5 (defined in derived.py, all indices down,
# u_mu = delta^0_mu, etabar = eta + u u):
#   E1 = etabar_{mr} etabar_{ns} + etabar_{ms} etabar_{nr}          (= 2 etabar_{m(r} etabar_{s)n})
#   E2 = etabar_{mn} etabar_{rs}
#   E3 = u_m u_n etabar_{rs} + etabar_{mn} u_r u_s
#   E4 = u_m u_n u_r u_s
#   E5 = u_m etabar_{nr} u_s + u_m etabar_{ns} u_r + u_n etabar_{mr} u_s + u_n etabar_{ms} u_r   (= 4 u_(m etabar_n)(r u_s))
# ----------------------------------------------------------------------------------------------------------
T_COEFFS = {
    'A': {'E1': sp.Integer(1), 'E2': -2 / (D - 3)},                                  # B (42)
    'B': {'E5': sp.Integer(-1)},                                                     # B (43)
    'C': {'E4': 2 * (D - 3)**2 / ((D - 3) * (D - 2)), 'E3': 2 * (D - 3) / ((D - 3) * (D - 2)),
          'E2': 2 / ((D - 3) * (D - 2))},                                            # B (44)
}


def T_components(Dv):
    """Literal component transcription of B (42)-(44) at integer D = Dv (all four indices down).
    Returns dict I -> function (m, n, r, s) -> sympy number.  eta = diag(-1, 1, ..., 1)."""
    d = sp.Integer(Dv)
    eta = [[(-1 if (m == 0 and q == 0) else (1 if m == q else 0)) for q in range(Dv)] for m in range(Dv)]
    u = [1 if m == 0 else 0 for m in range(Dv)]
    eb = [[eta[m][q] + u[m] * u[q] for q in range(Dv)] for m in range(Dv)]          # B (30)
    TA = lambda m, q, r, s: eb[m][r] * eb[s][q] + eb[m][s] * eb[r][q] - 2 / (d - 3) * eb[m][q] * eb[r][s]
    TB = lambda m, q, r, s: -(u[m] * eb[q][r] * u[s] + u[q] * eb[m][r] * u[s]
                              + u[m] * eb[q][s] * u[r] + u[q] * eb[m][s] * u[r])
    fT = lambda m, q: (d - 3) * u[m] * u[q] + eb[m][q]
    TC = lambda m, q, r, s: 2 / ((d - 3) * (d - 2)) * fT(m, q) * fT(r, s)
    return {'A': TA, 'B': TB, 'C': TC}


INPUTS = {
    '13': dict(src='B (13), p. 3', kind='definition',
               expr="-i M^2_3pt(x;x') == < i dS[phi,h]/dphi(x) * i dS[phi,h]/dphi(x') >_0  (free theory)",
               norm=sp.Integer(1)),
    '19': dict(src='B (19), p. 4', kind='vertex',
               expr="L_3pt = -(D-2)/(8(D-1)) kappa phi^2 (-h_{,mu}^{,mu} + h^{mu nu}_{,mu nu})"
                    " = -kappa~ phi^2 (...) == L_3a + L_3b",
               coeff=-kappa_t, kappa_t=kappa_t),
    '21': dict(src='B (21), p. 4', kind='vertex',
               expr="L_K3pt = -1/2 kappa d_mu phi d_nu phi (-h^{mu nu} + 1/2 eta^{mu nu} h) == L_K3c + L_K3d",
               coeff=-kappa / 2),
    '31': dict(src='B (31), p. 5 (definition)', expr="y = a a' H^2 { |x-x'|^2 - (|eta-eta'| - i delta)^2 }"),
    '36_38': dict(src='B (36)-(38), p. 6 (context for (41))',
                  expr="D_A = d_mu(sqrt(-ghat) ghat^{mu nu} d_nu);  D_B, D_C = D_A - (const) Rhat sqrt(-ghat)",
                  note="only the common principal part of D_A, D_B, D_C is used (local part)"),
    '40': dict(src='B (40), p. 6', expr="i[_{mu nu} Delta_{rho sigma}](x;x') = sum_I [_{mu nu} T^I_{rho sigma}] i Delta_I"),
    '41': dict(src='B (41), p. 6', expr="D_I x i Delta_I(x;x') = i delta^D(x-x'),  I = A, B, C"),
    '42': dict(src='B (42), p. 6', expr="T^A = 2 etabar_{mu(rho} etabar_{sigma)nu} - 2/(D-3) etabar_{mu nu} etabar_{rho sigma}",
               basis=T_COEFFS['A']),
    '43': dict(src='B (43), p. 6', expr="T^B = -4 delta^0_(mu etabar_nu)(rho delta^0_sigma)", basis=T_COEFFS['B']),
    '44': dict(src='B (44), p. 6',
               expr="T^C = 2/((D-3)(D-2)) [(D-3) d^0_mu d^0_nu + etabar_{mu nu}][(D-3) d^0_rho d^0_sigma + etabar_{rho sigma}]",
               basis=T_COEFFS['C']),
    '45': dict(src='B (45), p. 6', expr="i Delta_A = A(y) + k ln(a a')",
               k=Nrm * sp.gamma(D - 1) / sp.gamma(D / 2)),
    '46': dict(src='B (46), p. 6', expr='A(y) series', data=A_coeffs()),
    '47': dict(src='B (47), p. 7', expr='i Delta_B series (leading term F(y))', data=B_coeffs()),
    '48': dict(src='B (48), p. 7', expr='i Delta_C series (leading term F(y))', data=C_coeffs()),
    '49': dict(src='B (49), p. 7', expr=Nrm * sp.gamma(D - 1) / sp.gamma(D / 2)
               * (-sp.pi * sp.cot(sp.pi * D / 2) + 2 * sp.log(a)), note='lim_{x->x} i Delta_A'),
    '50': dict(src='B (50), p. 7', expr=-Nrm * sp.gamma(D - 1) / sp.gamma(D / 2) / (D - 2), note='lim i Delta_B'),
    '51': dict(src='B (51), p. 7', expr=Nrm * sp.gamma(D - 1) / sp.gamma(D / 2) / ((D - 2) * (D - 3)),
               note='lim i Delta_C'),
    '58': dict(src='B (58), p. 8 (= (32), p. 5)',
               expr="i Delta_cf = Gamma(D/2-1)/(4 pi)^(D/2) (4/Dx^2)^(D/2-1) = (a a')^(D/2-1) F(y)",
               F=Nrm * sp.gamma(D / 2 - 1) * (4 / y)**(D / 2 - 1)),
    '59': dict(src='B (59), p. 8', expr="i Delta_{A,B,C}(x;x') == A(y), B(y), C(y)"),
    '60': dict(src='B (60), p. 8',
               expr="d_mu d'_nu i Delta_A = delta^0_mu delta^0_nu i/a^(D-2) delta^D + A'' d_mu y d'_nu y + A' d_mu d'_nu y",
               delta_mixed=sp.I * a**(2 - D)),
    'rule_3pt': dict(src='prior KW07 audit, Ch. 3 Task 6 (check_45_46.py)',
                     expr="outer-leg derivative -> -d acting on everything at its vertex; inner-leg derivative "
                          "acts only on the scalar propagator; normalization of <i dS/dphi i dS/dphi> is 1"),
}

# ----------------------------------------------------------------------------------------------------------
# SEQUENTIAL PASS: ledger entries of earlier tasks that touch a T18 input
# ----------------------------------------------------------------------------------------------------------
LEDGER_EFFECTS = {
    'T01-2c': "frame: every kernel here is the rescaled-frame M~^2 of phi~ = a^(D/2-1) phi (vertices from "
              "g~ = eta + kappa h). No value changes; the physical kernel is (a a')^(D/2-1) M~^2.",
    'T02-1':  "B (29): background is ghat = a^2 eta, Rhat = D(D-1)H^2 (printed eta, 0). Used only as context: "
              "the common principal part -a^(D-2) d_0^2 of D_A, D_B, D_C in (41). No value changes.",
    'T02-2':  "B (47)-(48): 'i Delta_cf' must be F(y). Hence the leading singular coefficient of i Delta_B, "
              "i Delta_C is that of F, and the unmixed delta of d_0^2 i Delta_{A,B,C} is -i a^(2-D) delta^D for all "
              "three. This is the reading used in INPUTS (key 'lead'); it makes the A-C cancellation of (106)-(107) "
              "exact. The literal reading is kept as a variant in derived.py.",
    'T02-3':  "B (18): the propagator has free indices, first pair at x. Fixes the slot convention used to "
              "judge the printed index slots of the 3K half of (28). No value changes.",
    'T02-4':  "i Delta_A = A(y) + k ln(a a'): in (104) the log part stays inside i Delta_A; it matters only for the "
              "hidden delta content (hand-off to T19).",
    'T03(5)': "coincidence data S^I_ab = P (s_I eta_ab + delta_IA u_a u_b), P = k H^2 a^2: used as an independent "
              "route for the hidden delta content (check_seq_hidden_delta.py).",
    'T04-1':  "CC-CC prefactor of A (26) = B (20) is -4 kappa~^2 (printed -kappa~^2). Enters only the Weyl-mode "
              "CHECK of the cross normalization.",
    'T14(1)': "B (22) (kinetic-kinetic, prefactor kappa^2, definition sign) confirmed. Enters only the Weyl-mode "
              "CHECK.",
    # resumed sequential pass: the later ledger entries were examined; none touches a T18 input
    'T14(7),T16-14': "canonical split of the kinetic part (delta terms + at most one time derivative on i Delta_cf) and "
                     "the representation dependence of the delta bookkeeping (reading R). Not a T18 input; it fixes the "
                     "convention of the hidden-delta hand-off (same split: d'_0^2 iDcf = nabla'^2 iDcf - i delta^D).",
    'T13,T15,T16,T17': "B (17), (52)-(57) (kinetic 4-point), (69)-(72) and Table I (kinetic log part), (80)-(103) and "
                       "Tables XI-XX (kinetic normal part). Not T18 inputs; no value changes.",
    'T05,T06,T07,T09,T10': "Paper A tables and identities, localization formulas, counterterms. Not T18 inputs; T10-4/"
                           "T10-5 matter only downstream (cross d_i, T25/T27).",
}

# corrected inputs: identical values for every T18 derivation input (the corrections above are readings, not
# value changes); the Weyl-mode check uses the corrected CC-CC prefactor.
CORRECTED_INPUTS = dict(INPUTS)
CORRECTED_INPUTS['20_CC_prefactor'] = dict(src='A (26) = B (20), corrected by T04-1', expr=-4 * kappa_t**2,
                                           note='used only in the Weyl-mode check')
CORRECTED_INPUTS['22_KK_prefactor'] = dict(src='B (22), confirmed by T14 (1)', expr=kappa**2,
                                           note='used only in the Weyl-mode check')

# coincidence data of T03 (corrected output (5)); units P = k H^2 a^2, k = Nrm Gamma(D-1)/Gamma(D/2).
# S^I_ab = lim d_a d_b i Delta_I = P (s_I eta_ab + delta_IA u_a u_b); the u u term is the k ln(a a') part of i Delta_A.
COINCIDENCE_T03 = dict(src='T03 corrected output (5)', s_A=(D - 1) / D, s_B=-1 / D, s_C=2 / (D * (D - 2)),
                       log_uu=sp.Integer(1), P_over_kH2a2=sp.Integer(1))


if __name__ == '__main__':
    print('T18 printed inputs (Paper B = arXiv:1704.05880v3)')
    print('kappa~ (B (19)) =', sp.simplify(kappa_t))
    for k, v in INPUTS.items():
        line = '%-9s %-38s %s' % (k, v['src'], v['expr'] if isinstance(v['expr'], str) else sp.sstr(v['expr']))
        print(line)
        for key in ('coeff', 'norm', 'basis', 'k', 'delta_mixed', 'F'):
            if key in v:
                print('%-9s %-38s   %s = %s' % ('', '', key, sp.sstr(v[key])))
    print()
    print('Series data (46)-(48): leading coefficients of (4/y)^(D/2-1):',
          [sp.sstr(INPUTS[e]['data']['lead']) for e in ('46', '47', '48')])
    print('T_components(4) sample: T^A_{1111} =', T_components(4)['A'](1, 1, 1, 1),
          ', T^B_{0101} =', T_components(4)['B'](0, 1, 0, 1), ', T^C_{0000} =', T_components(4)['C'](0, 0, 0, 0))
    print()
    print('SEQUENTIAL PASS: ledger entries that touch a T18 input')
    for k, v in LEDGER_EFFECTS.items():
        print('  %-7s %s' % (k, v))
    same = all(CORRECTED_INPUTS[k] is INPUTS[k] for k in INPUTS)
    print('CORRECTED_INPUTS equal INPUTS for every T18 derivation input:', same)
    print('Weyl-check-only corrected inputs: CC prefactor =', sp.sstr(sp.factor(CORRECTED_INPUTS['20_CC_prefactor']['expr'])),
          '; KK prefactor =', sp.sstr(CORRECTED_INPUTS['22_KK_prefactor']['expr']))
    print('T03 coincidence data (units P = k H^2 a^2): s_A, s_B, s_C =',
          [sp.sstr(COINCIDENCE_T03[s]) for s in ('s_A', 's_B', 's_C')])
