"""printed_inputs.py -- printed inputs and printed targets of task T04, as sympy objects.

Task T04: Paper A (arXiv:1409.7753v2, PDF built 8 Nov 2018), the 3-point (conformal-conformal) setup:
normalization, sign and graviton contraction, Eqs. (23)-(27), (60)-(67), (134); and Paper B
(arXiv:1704.05880v3) Eq. (20), which quotes A (26).

Every entry carries its source (paper, equation, arXiv version, PDF page).  The values were read from page
renders at 200 and 400 dpi (pdftoppm), not from the pdftotext dump.

    INPUTS          the printed equations the derivation is allowed to use (task plan: A (13), (16), (22),
                    (31)-(50), (63) or (34)).
    PRINTED_TARGETS the printed values the derivation is compared with.  They are NEVER used as inputs; derived.py
                    and the check scripts import them only for the comparison step.

Operator symbols used for the printed (60) and (66):  d0 = d_0,  d0p = d'_0,  L = nabla^2 (unprimed spatial
Laplacian, after A (61)),  box_x = d^2 = -d0^2 + L,  box_xp = d'^2 = -d0p^2 + L  (A (61)).

Sequential pass
    LEDGER_STATUS records, for every entry of the corrections ledger handed to T04 (T01-1 ... T10-9, T03-1 ... T03-6,
    T13-1 ... T13-7c, and the corrected outputs of T01, T02, T09, T10, T03, T13), its effect on the T04 inputs.  No entry
    changes an input VALUE; four fix how an input is READ (T01-2c frame, T01 output 4 definition, T02-2 meaning of
    i Delta_cf in (49)-(50), T02-4 the k ln(aa') term).  The T13 entries (Paper B kinetic 4-point part) touch no T04
    input.  CORRECTED_INPUTS = INPUTS plus these reading notes; as_dict() strips them.
    DOWNSTREAM_PRINTED holds two printed items used only to state where the T04 corrections propagate (Paper A Table IV
    and Paper C Table I, re-typed from the renders); they are not T04 inputs or targets.

Run `python3 printed_inputs.py` to print both tables.
"""
import sympy as sp

D, kappa, H = sp.symbols('D kappa H', positive=True)
d0, d0p, L = sp.symbols('d0 d0p L')          # d_0, d'_0, nabla^2  (commuting placeholders, act on one function)
box_x = -d0**2 + L                           # d^2 (flat d'Alembertian at x), A (61)
box_xp = -d0p**2 + L                         # d'^2 at x', after nabla'^2 = nabla^2, A (61)

# ----------------------------------------------------------------------------------------------------------
# INPUTS
# ----------------------------------------------------------------------------------------------------------
kappa_t = (D - 2) / (8 * (D - 1)) * kappa    # A (19) definition, used in A (22); = B (19)

INPUTS = {
    '13': dict(src='A (13), p. 3', kind='definition',
               expr="-i M^2_3pt(x;x') == < i dS/dphi(x) * i dS/dphi(x') >_0   (free-theory expectation value)"),
    '16': dict(src='A (16), p. 3', kind='notation',
               expr="g~_{mu nu} = eta_{mu nu} + kappa h_{mu nu},  phi~ == phi  (all fields are the rescaled ones)"),
    '22': dict(src='A (22), p. 4', kind='vertex',
               expr="L_3pt = -kappa_t phi^2 ( -h^{,mu}_{,mu} + h^{mu nu}_{,mu nu} ) == L_3a + L_3b",
               coeff=-kappa_t,                       # coefficient c3 in L_3pt = c3 * phi^2 * Rhat
               note="Rhat == -d^2 h + d_mu d_nu h^{mu nu} = R~^(1)/kappa; kappa_t = (D-2) kappa/(8(D-1)) (A (19))"),
    'kappa_t': dict(src='A (19) (definition after it), p. 4; B (19), p. 4', expr=kappa_t),
    '31': dict(src='A (31), p. 5', expr="ghat_{mu nu} = a^2 eta_{mu nu},  Rhat = D(D-1)H^2"),
    '32': dict(src='A (32), p. 5', expr="etabar_{mu nu} = eta_{mu nu} + delta^0_mu delta^0_nu,"
                                        "  deltabar^mu_nu = delta^mu_nu - delta^mu_0 delta^0_nu"),
    '33': dict(src='A (33), p. 5', expr="y = a a' H^2 { |x-x'|^2 - (|eta-eta'| - i delta)^2 },  a = -1/(H eta)"),
    '34': dict(src='A (34), p. 5', expr=H**(D - 2) / (4 * sp.pi)**(D / 2) * sp.gamma(D / 2 - 1)
               * (4 / sp.Symbol('y'))**(D / 2 - 1),
               note='de Sitter CC propagator of the un-rescaled field; called F(y) in (63)'),
    '41_43': dict(src='A (41)-(43), p. 6',
                  expr="i[_{mu nu} Delta_{rho sigma}](x;x') = sum_{I=A,B,C} [_{mu nu} T^I_{rho sigma}] i Delta_I(x;x'),"
                       "  D_I i Delta_I = i delta^D"),
    '44': dict(src='A (44), p. 6', expr="T^A_{mu nu rho sigma} = 2 etabar_{mu(rho} etabar_{sigma)nu}"
                                        " - 2/(D-3) etabar_{mu nu} etabar_{rho sigma}"),
    '45': dict(src='A (45), p. 6', expr="T^B_{mu nu rho sigma} = -4 delta^0_(mu etabar_nu)(rho delta^0_sigma)"),
    '46': dict(src='A (46), p. 6', expr="T^C_{mu nu rho sigma} = 2/((D-3)(D-2)) [(D-3) delta^0_mu delta^0_nu"
                                        " + etabar_{mu nu}] [(D-3) delta^0_rho delta^0_sigma + etabar_{rho sigma}]"),
    '47': dict(src='A (47), p. 6', expr="i Delta_A(x;x') = A(y) + k ln(a a')",
               k=H**(D - 2) / (4 * sp.pi)**(D / 2) * sp.gamma(D - 1) / sp.gamma(D / 2)),
    '48_50': dict(src='A (48)-(50), p. 6',
                  expr="A(y), i Delta_B = B(y), i Delta_C = C(y): functions of y only (series in y);"
                       " only this property is used in T04"),
    '63': dict(src='A (63), p. 8', kind='input (allowed)',
               expr="i Delta_cf = Gamma(D/2-1)/(4 pi)^(D/2) (4/Dx^2)^(D/2-1) = (a a')^(D/2-1) F(y)",
               F=H**(D - 2) / (4 * sp.pi)**(D / 2) * sp.gamma(D / 2 - 1) * (4 / sp.Symbol('y'))**(D / 2 - 1)),
}


def T_components(Dv):
    """Literal transcription of A (32) and (44)-(46) as component arrays with LOWER indices, eta = diag(-1,1,...).

    Returns dict I -> function (m, n, r, s) -> exact sympy number, for integer dimension Dv >= 4.
    """
    d = sp.Integer(Dv)
    u = [1 if m == 0 else 0 for m in range(Dv)]                  # delta^0_mu
    eta = [[(-1 if m == 0 else 1) if m == n else 0 for n in range(Dv)] for m in range(Dv)]
    eb = [[eta[m][n] + u[m] * u[n] for n in range(Dv)] for m in range(Dv)]   # A (32)

    def TA(m, n, r, s):   # 2 etabar_{m(r} etabar_{s)n} - 2/(D-3) etabar_{mn} etabar_{rs}
        return eb[m][r] * eb[s][n] + eb[m][s] * eb[r][n] - sp.Rational(2) / (d - 3) * eb[m][n] * eb[r][s]

    def TB(m, n, r, s):   # -4 delta^0_(m etabar_n)(r delta^0_s): symmetrize over (m n) and over (r s)
        return -(u[m] * eb[n][r] * u[s] + u[m] * eb[n][s] * u[r] + u[n] * eb[m][r] * u[s] + u[n] * eb[m][s] * u[r])

    def TC(m, n, r, s):
        f = lambda a, b: (d - 3) * u[a] * u[b] + eb[a][b]
        return sp.Rational(2) / ((d - 3) * (d - 2)) * f(m, n) * f(r, s)

    return {'A': TA, 'B': TB, 'C': TC}


# ----------------------------------------------------------------------------------------------------------
# PRINTED TARGETS (comparison only; never used as inputs)
# ----------------------------------------------------------------------------------------------------------
P60 = {   # printed A (60), p. 8, the bracket {...} per scalar propagator type I (after A (61))
    'A': -4 * (D - 1) / (D - 3) * box_x * box_xp
         - 4 / (D - 3) * (-L * box_xp - L * box_x)
         + 2 * (D - 4) / (D - 3) * L**2,
    'B': 4 * L * d0 * d0p,
    'C': 8 / ((D - 3) * (D - 2)) * box_x * box_xp
         - 4 / (D - 3) * (1 / (D - 2) * ((D - 3) * d0**2 + L) * box_xp + 1 / (D - 2) * ((D - 3) * d0p**2 + L) * box_x)
         + 2 / ((D - 3) * (D - 2)) * ((D - 3)**2 * d0**2 * d0p**2 + (D - 3) * L * (d0p**2 + d0**2) + L**2),
}

P67 = {   # printed A (67), p. 9
    'C1a': -4 * (D - 1) / (D - 3),
    'C2a': -2 * (D - 2) / (D - 3),
    'C3a': 4 * (D - 2) / (D - 3),
    'Cb': sp.Integer(4),
    'C1c': 2 * (D - 2)**2 / ((D - 3) * (D - 2)),
    'C2c': 2 / ((D - 3) * (D - 2)),
    'C3c': (D - 1) / ((D - 3) * (D - 2)),
}

PRINTED_TARGETS = {
    '23': dict(src='A (23), p. 4',
               expr="-iM^2_3pt = < i dS3a/dphi(x) i dS3a/dphi(x') + i dS3a(x) i dS3b(x') + i dS3b(x) i dS3a(x')"
                    " + i dS3b(x) i dS3b(x') >_0"),
    '24': dict(src='A (24), p. 4', expr="dS_3a/dphi(x) = -kappa_t [ -2 phi(x) d_mu d^mu h(x) ]",
               coeff_phi_box_h=2 * kappa_t),          # coefficient of phi * d^2 h
    '25': dict(src='A (25), p. 4', expr="dS_3b/dphi(x) = -kappa_t [ 2 phi(x) d_mu d_nu h^{mu nu}(x) ]",
               coeff_phi_ddh=-2 * kappa_t),           # coefficient of phi * d_mu d_nu h^{mu nu}
    '26': dict(src='A (26), p. 4',
               expr="-iM^2_3pt = -kappa_t^2 i Delta_cf { d^2 d'^2 i[^a_a Delta^b_b]"
                    " - [d_mu d_nu d'^2 + d'_mu d'_nu d^2] i[^a_a Delta^{mu nu}] + d_mu d_nu d'_a d'_b i[^{mu nu} Delta^{ab}] }",
               prefactor=-kappa_t**2,
               placement="both members of the middle bracket act on i[^a_a Delta^{mu nu}] (trace on the x pair)"),
    '27': dict(src='A (27), p. 5', expr="i Delta_cf(x;x') = < phi(x) phi(x') >_0"),
    '60': dict(src='A (60), p. 8', prefactor=-kappa_t**2, bracket=P60,
               note='"= -kappa_t^2 i Delta_cf {...}", left-hand side omitted (continuation of (26))'),
    '61': dict(src='A (61), p. 8', expr="d'_i = -d_i,  nabla'^2 = nabla^2,  d^2 = -d_0^2 + nabla^2"),
    '64': dict(src='A (64), p. 8 and text', expr="i Delta_{A,B,C} == A(y), B(y), C(y)  (de Sitter breaking term of"
                                                 " i Delta_A dropped)"),
    '65': dict(src='A (65), p. 8', expr="F d0^2 d0'^2 A,  F nabla^4 A,  F nabla^2 [d0^2 + d0'^2] A,  F nabla^2 d0 d0' A"),
    '66': dict(src='A (66), p. 9', prefactor_without_aa=-kappa_t**2, aa_power=D / 2 - 1,
               expr="-iM^2_3pt = -kappa_t^2 (aa')^(D/2-1) { C1a F d0^2 d0'^2 A + C2a F nabla^4 A + C3a F nabla^2"
                    " [d0^2+d0'^2] A + Cb F nabla^2 d0 d0' B + C1c F d0^2 d0'^2 C + C2c F nabla^4 C"
                    " + C3c F nabla^2 [d0^2+d0'^2] C }"),
    '67': dict(src='A (67), p. 9', C=P67),
    '134': dict(src='A (134), p. 18',
                expr="T^A + T^B + T^C = 2 eta_{mu(rho} eta_{sigma)nu} - 2/(D-2) eta_{mu nu} eta_{rho sigma}"),
    'B20': dict(src='B (20), p. 4 (arXiv:1704.05880v3)', prefactor=-kappa_t**2,
                expr='identical to A (26), including the prefactor -kappa_t^2 and the index placement'),
    'B24_25': dict(src='B (24)-(25), p. 5', expr='identical to A (24)-(25) (explicit factors 2)'),
    'B28': dict(src='B (28), p. 5', expr="cross part: kappa_t^2 { 2 d'_mu[ d'_nu iDcf d_rho d^rho i[^{mu nu} Delta^g_g] ] - ... }",
                note='observation only: the factor 2 of the conformal-vertex variation (24)-(25) is kept here'),
}

# ----------------------------------------------------------------------------------------------------------
# SEQUENTIAL PASS: ledger entries handed to T04 and their effect on the T04 inputs
# ----------------------------------------------------------------------------------------------------------
# Corrections ledger handed to T04: T01-1, T01-2a/b/c, T02-1..4, T09-1..2, T10-1..9, T03-1..6, T13-1..7c, plus the
# corrected outputs of T01, T02, T09, T10, T03, T13.  None of them changes the VALUE of a T04 input; four fix how an
# input is READ.
LEDGER_STATUS = {
    'T01-1':   'A (12) label (sqrt(-g~)R~, not R~): not a T04 input; the linear term kappa R1 of (15)/(22) is confirmed',
    'T01-2a':  'A (2)/B (1) curvature term: not a T04 input',
    'T01-2b':  'B (1) index: not a T04 input',
    'T01-2c':  'READING: (26)/(66) is the rescaled-frame kernel M~^2 of phi~ = a^(D/2-1) phi; '
               'physical M^2 = (aa\')^(D/2-1) M~^2 (no value change)',
    'T01-out4': 'READING: definition -iM~^2 = <i dS3/dphi~(x) i dS3/dphi~(x\')>_0 (= A (13)); T01 already states the '
                'CC-CC exchange is -4 kappa_t^2 <phi~phi~\'>_0 <R1 R1\'>_0 (hand-off to T04, not a ledger entry)',
    'T02-1':   'B (29) background: not a T04 input (A (31) is used)',
    'T02-2':   'READING: in A (49)-(50) i Delta_cf means F(y); T04 uses only that A, B, C are functions of y with the '
               'leading term F(y) -- true only in this reading; (aa\')^(D/2-1) multiplies the scalar line only',
    'T02-3':   'B (18)/A (20) trace notation: A (20) used only as <h h\'> = i[Delta] (no value change)',
    'T02-4':   'READING: i Delta_A = A(y) + k ln(aa\'); the label of A (64) is the inherited item T02-4; '
               'dropping k ln(aa\') in the 3-pt part is exact (T04 target, confirmed)',
    'T02-out5': 'delta rule [d0 d0\' G]_sing = i a^(2-D) delta^D for G = A, B, C: hand-off "contact terms of A (60)" '
                'ruled on in T04 (they multiply F(y) and vanish in dim. reg.)',
    'T03-1..6': '4-point part: not T04 inputs',
    'T03-out7': 'frame split of the 4-point vertex: pointer only; the cubic split into kinetic and conformal parts is '
                'frame dependent in the same way (A (66) is the rescaled-frame CC-CC part)',
    'T09-1..2': 'A (114): downstream of T04 (T11/T12), not T04 inputs',
    'T10-1..9': 'counterterms: downstream of T04, not T04 inputs; T10-4/T10-5 hand-off numbers for Paper A scale with '
                'the T04-1 factor (X6 - 2 X2 = -1/5, or 0 with the corrected gamma2 entry)',
    'T13-1..7c': 'Paper B kinetic 4-point part (B (17), (52)-(57)): not T04 inputs',
    'T13-out': 'coincidence limits and the ln(aa\') delta rule (Lemma B): not used; in T04 k ln(aa\') is annihilated '
               'before any delta function appears, and no delta term survives multiplication by F(y)',
}

# ----------------------------------------------------------------------------------------------------------
# DOWNSTREAM PRINTED ITEMS (used only to state where the T04 corrections propagate; not inputs, not targets)
# ----------------------------------------------------------------------------------------------------------
# rows: (operator, coefficient of ln(x)/x, coefficient of 1/x), x = y/4
_TAB_IV_ROWS = [
    ("(aa')^3 Box^3/H^2", sp.Rational(9, 5), 0),
    ("(aa')^3 Box^2", 9, sp.Rational(-21, 5)),
    ("(aa')^3 H^2 Box", sp.Rational(-267, 5), 51),
    ("(aa')^3 H^4", sp.Rational(258, 5), sp.Rational(-549, 5)),
    ("(aa')^2 (a^2+a'^2) Box^3/H^2", sp.Rational(-9, 10), 0),
    ("(aa')^2 (a^2+a'^2) Box^2", sp.Rational(-99, 10), sp.Rational(-9, 10)),
    ("(aa')^2 (a^2+a'^2) H^2 Box", 36, sp.Rational(-51, 2)),
    ("(aa')^2 (a^2+a'^2) H^4", sp.Rational(-108, 5), sp.Rational(174, 5)),
    ("(aa')^2 H^2 nabla^2", sp.Rational(128, 5), sp.Rational(166, 5)),
    ("(aa')^2 nabla^2 Box", sp.Rational(-64, 5), 0),
    ("(aa') (a^2+a'^2) H^2 nabla^2", -4, -2),
    ("(aa') (a^2+a'^2) nabla^2 Box", 2, 2),
    ("(aa') nabla^4", 0, 0),
]
DOWNSTREAM_PRINTED = {
    'A_TableIV': dict(src='A Table IV, p. 16 (arXiv:1409.7753v2), re-typed from a 150 dpi render',
                      header='Coef. of kappa_t^2 H^4/(4 pi)^4,  kappa_t = (D-2) kappa/(8(D-1))',
                      rows=_TAB_IV_ROWS, enters='"+Table IV" in A (123), (129)'),
    'C_TableI': dict(src='C Table I, p. 10 (arXiv:1708.01831v3), re-typed separately from a 130 dpi render',
                     header='Coeff. of kappa_t^2 H^4/(4 pi)^4, with kappa_t^2 = ((D-2)/(8(D-1)))^2 kappa^2 (C, Appendix A '
                            'sentence; Erratum E, item 3, keeps this for Table I)',
                     rows=[("(aa')^3 Box^3/H^2", sp.Rational(9, 5), 0),
                           ("(aa')^3 Box^2", 9, sp.Rational(-21, 5)),
                           ("(aa')^3 H^2 Box", sp.Rational(-267, 5), 51),
                           ("(aa')^3 H^4", sp.Rational(258, 5), sp.Rational(-549, 5)),
                           ("(aa')^2 (a^2+a'^2) Box^3/H^2", sp.Rational(-9, 10), 0),
                           ("(aa')^2 (a^2+a'^2) Box^2", sp.Rational(-99, 10), sp.Rational(-9, 10)),
                           ("(aa')^2 (a^2+a'^2) H^2 Box", 36, sp.Rational(-51, 2)),
                           ("(aa')^2 (a^2+a'^2) H^4", sp.Rational(-108, 5), sp.Rational(174, 5)),
                           ("(aa')^2 H^2 nabla^2", sp.Rational(128, 5), sp.Rational(166, 5)),
                           ("(aa')^2 nabla^2 Box", sp.Rational(-64, 5), 0),
                           ("(aa') (a^2+a'^2) H^2 nabla^2", -4, -2),
                           ("(aa') (a^2+a'^2) nabla^2 Box", 2, 2),
                           ("(aa') nabla^4", 0, 0)],
                     enters='"+Table I" in C (11), (34), (43)'),
}

CORRECTED_INPUTS = {k_: dict(v) for k_, v in INPUTS.items()}     # no value changes (see LEDGER_STATUS)
CORRECTED_INPUTS['48_50']['reading'] = 'i Delta_cf in (49)-(50) = F(y) (ledger T02-2)'
CORRECTED_INPUTS['47']['reading'] = 'k ln(aa\') kept in i Delta_A (ledger T02-4)'
CORRECTED_INPUTS['13']['reading'] = 'rescaled-frame kernel of phi~ (ledger T01-2c; T01 corrected output 4)'


def as_dict(which='printed'):
    """The input values (without the reading notes) as a plain dict: which = 'printed' or 'corrected'."""
    src = INPUTS if which == 'printed' else CORRECTED_INPUTS
    return {k_: {kk: vv for kk, vv in v.items() if kk != 'reading'} for k_, v in src.items()}


if __name__ == '__main__':
    print('INPUTS (Paper A arXiv:1409.7753v2 unless stated)')
    for k_, v in INPUTS.items():
        print('  %-8s %-46s %s' % (k_, v['src'], v['expr']))
    print('\nT^I component arrays: T_components(Dv) (literal transcription of A (32), (44)-(46)).')
    print('\nPRINTED TARGETS (comparison only)')
    for k_, v in PRINTED_TARGETS.items():
        print('  %-8s %-40s %s' % (k_, v['src'], v.get('expr', '')))
    print('\n  printed (26)/(60)/(66)/B(20) prefactor :', PRINTED_TARGETS['26']['prefactor'])
    print('  printed (67):')
    for k_, v in P67.items():
        print('     %-4s = %s' % (k_, v))
    print('  printed (60) bracket (per I, operator placeholders d0, d0p, L):')
    for k_, v in P60.items():
        print('     %s : %s' % (k_, sp.factor(sp.expand(v))))
    print('\nSEQUENTIAL PASS: ledger status of the T04 inputs')
    for k_, v in LEDGER_STATUS.items():
        print('  %-9s %s' % (k_, v))
    pr, co = as_dict('printed'), as_dict('corrected')
    same = set(pr) == set(co) and all(str(pr[k_]) == str(co[k_]) for k_ in pr)
    print('  CORRECTED_INPUTS equal the printed INPUTS in value:', same)
    for k_, v in CORRECTED_INPUTS.items():
        if 'reading' in v:
            print('     reading of %-6s: %s' % (k_, v['reading']))
    print('\nDOWNSTREAM PRINTED ITEMS (propagation statements only)')
    for k_, v in DOWNSTREAM_PRINTED.items():
        print('  %-10s %s;  %s;  enters as %s;  %d rows' % (k_, v['src'], v['header'], v['enters'], len(v['rows'])))
