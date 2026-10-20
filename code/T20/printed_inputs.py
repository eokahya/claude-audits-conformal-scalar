"""printed_inputs.py -- printed inputs and printed targets of task T20, as sympy objects.

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3, read from 300 dpi page renders
(pp. 5, 7, 8, 11-18 and the Appendix-B tables on pp. 37-44).
Task T20: identity (B.121), worked example (B.122)-(B.129), form and sign of (B.130),
rows f(1A), f(2A), f(7A), f(B) of Tables XXI-XXXI with their header coefficients.

INPUTS          equations the derivation may use (with source).
PRINTED_TARGETS printed values that are compared with; NEVER used in the derivation.

Row format (see pslib.py):  (coef, l, n, j, k, m, X)  ==  coef * y^l I^n[ y^j F^(k) X^(m) ].
Run `python3 printed_inputs.py` to print everything.
"""
import sympy as sp

D = sp.Symbol('D')
C1 = sp.Integer(4)
C2 = 4 * (D - 2) / (D - 3)
C3 = 4 / (D - 3)
C4 = 4 * (D - 1) / (D - 3)

INPUTS = {
    'B58': dict(src='B (58) = (32), p. 8', expr="iDcf = (aa')^(D/2-1) F(y), F = H^(D-2) Gamma(D/2-1)/(4pi)^(D/2) (4/y)^(D/2-1)"),
    'B59': dict(src='B (59), p. 8', expr='iDelta_{A,B,C} = A(y), B(y), C(y) (normal parts)'),
    'B31': dict(src='B (31), p. 5', expr="y = aa'H^2 (|Dx|^2 - (|Deta| - i delta)^2)"),
    'B55': dict(src='B (55), p. 7', expr="Box = -a^-2 d_0^2 - (D-2) H a^-1 d_0 + a^-2 Lap"),
    'B56': dict(src='B (56), p. 8', expr="d'_i = -d_i, Lap' = Lap"),
    'B84': dict(src='B (84), p. 12', expr="I[f](y) = int^y dy' f(y')"),
    'B85': dict(src='B (85), p. 12 (= KW07 (I.70))',
                expr="f{A'' y_r y_s' + A' y_rs'} = d_r d'_s I^2[fA''] + y_rs' I[f'A']"),
    'B86': dict(src='B (86), p. 12', expr="f Lap A = Lap I^2[fA''] + 2(D-1)H^2 aa' I[f'A']"),
    'B89': dict(src='B (89), p. 12', expr="f d'_i d'_j A = d'_i d'_j I^2[fA''] + 2H^2 aa' eta_ij I[f'A']"),
    'B90_100': dict(src='B (90)-(100), p. 12', expr={
        'alpha': "(aa')^(D/2+1) Box^2", 'beta1': "(aa')^(D/2+1) H^2 Box",
        'beta2': "(aa')^(D/2) (a^2+a'^2) H^2 Box", 'gamma1': "(aa')^(D/2+1) H^4",
        'gamma2': "(aa')^(D/2) (a^2+a'^2) H^4", 'gamma3': "(aa')^(D/2) (a+a')^2 H^4",
        'delta': "(aa')^(D/2-1) (a^2+a'^2) Lap Box", 'eps1': "(aa')^(D/2) H^2 Lap",
        'eps2': "(aa')^(D/2-1) (a^2+a'^2) H^2 Lap", 'eps3': "(aa')^(D/2-1) (a+a')^2 H^2 Lap",
        'zeta': "(aa')^(D/2-1) Lap^2"}),
    # (104): prefactors (after kappa~^2) of the terms audited here
    'B104': dict(src='B (104), p. 13', expr={
        '1A': ('C1', "d_i[d_i iDcf (Lap + Lap') iDA]"),
        '2A': ('-C1', "d_i[d_i iDcf (d_0^2 + d'_0^2) iDA]"),
        '7A': ('-C1', "d_i[d_j iDcf d'_i d'_j iDA] + d'_i[d'_j iDcf d_i d_j iDA]"),
        'B': ('+C1', "d_0[d_i iDcf d'_i d'_0 iDB] + d'_0[d'_i iDcf d_i d_0 iDB] + "
                     "d_i[d_0 iDcf d'_i d'_0 iDB] + d'_i[d'_0 iDcf d_i d_0 iDB]")}),
    'B105': dict(src='B (105), p. 13', expr=dict(C1=C1, C2=C2, C3=C3, C4=C4)),
    'A127': dict(src="B (127) = A (79) = KW07 (I.74)",
                 expr="aa'H^2 |Dx|^2 f = -(D-1)/2 I[f] - grad.grad' I^2[f]/(4aa'H^2)"),
    'B124': dict(src='B (124), p. 17 (derivatives of y; derived from (31) in T20 too)', expr=
                 "y_i = 2H^2aa'Dx_i, y_j' = -2H^2aa'Dx_j, y_ij = 2H^2aa' eta_ij, y_ij' = -2H^2aa' eta_ij"),
}


def r(*t):
    return tuple(t)


# ------------------------------------------------------------------ printed rows
P = {}
# (1A), (7A)   Tables XXVIII (p. 42), XXXI (p. 44)
P[('eps1', '1A')] = [r(4 * (D - 1), 0, 1, 0, 1, 1, 'A'), r(-4 * (D + 1), 0, 2, 0, 1, 2, 'A')]
P[('zeta', '1A')] = [r(-2, 0, 3, 0, 0, 3, 'A'), r(2, 0, 2, 0, 0, 2, 'A')]
P[('eps1', '7A')] = [r(4, 0, 1, 0, 1, 1, 'A'), r(-4 * (D + 1), 0, 2, 0, 1, 2, 'A')]
P[('zeta', '7A')] = [r(-2, 0, 3, 0, 0, 3, 'A'), r(2, 0, 2, 0, 0, 2, 'A')]
# (2A)
P[('gamma1', '2A')] = [r(-16 * (D - 1), 1, 1, 0, 1, 2, 'A'), r(-48 * (D - 1), 0, 2, 0, 1, 2, 'A'),
                       r(16 * (D - 1), 0, 1, 1, 1, 2, 'A')]                                  # p. 38
P[('gamma2', '2A')] = [r(-8 * (D - 1), 1, 1, 0, 1, 2, 'A'), r(8 * (D - 1), 0, 2, 0, 1, 2, 'A'),
                       r(8 * (D - 1), 0, 1, 1, 1, 2, 'A')]                                   # p. 39
P[('delta', '2A')] = [r(1, 0, 3, 0, 0, 3, 'A'), r(-1, 0, 2, 0, 0, 2, 'A')]                     # p. 41
P[('eps1', '2A')] = [r(4, 1, 1, 0, 1, 1, 'A'), r(2 * (D - 1), 0, 2, 0, 1, 1, 'A'), r(-4, 0, 1, 0, 1, 1, 'A'),
                     r(-8, 0, 2, 1, 1, 2, 'A'), r(-4 * (D - 5), 0, 3, 0, 1, 2, 'A'), r(4, 0, 2, 0, 1, 2, 'A'),
                     r((D - 2) * (D - 1), 0, 3, 0, 0, 3, 'A'), r(-(D - 2) * (D - 1), 0, 2, 0, 0, 2, 'A')]  # p. 42
P[('eps2', '2A')] = [r(2, 1, 1, 0, 1, 1, 'A'), r(-2, 0, 2, 0, 1, 1, 'A'), r(-6, 0, 3, 0, 1, 2, 'A'),
                     r(-4, 0, 2, 1, 1, 2, 'A')]                                              # p. 43
P[('eps3', '2A')] = [r(D - 2, 1, 2, 0, 0, 3, 'A'), r(-(D - 2), 1, 1, 0, 0, 2, 'A')]            # p. 43
P[('zeta', '2A')] = [r(-1, 0, 3, 0, 1, 1, 'A'), r(2, 0, 4, 0, 1, 2, 'A'),
                     r(-(D - 2) / 2, 0, 4, 0, 0, 3, 'A'), r((D - 2) / 2, 0, 3, 0, 0, 2, 'A'),
                     r(-2, 0, 3, 0, 0, 3, 'A'), r(2, 0, 2, 0, 0, 2, 'A')]                     # p. 44
# (B)
P[('gamma1', 'B')] = [r(-60 * (D - 1), 0, 2, 0, 1, 2, 'B'), r(-4 * (D - 1), 1, 1, 0, 1, 2, 'B'),
                      r(4 * (D - 1), 0, 1, 1, 1, 2, 'B'), r(-(D - 1) * (D * (D - 1) - 4), 0, 1, 0, 1, 1, 'B'),
                      r(2 * (D - 1) * (2 * D - 23), 0, 2, 0, 1, 2, 'B'), r((D - 2) * (D - 1)**2, 0, 2, 0, 2, 1, 'B'),
                      r(2 * (D**2 - 1), 1, 1, 0, 1, 2, 'B'), r(8 * D * (D - 1), 0, 1, 0, 1, 2, 'B'),
                      r(2 * (D - 2) * (D - 1), 0, 1, 0, 1, 1, 'B')]                           # p. 38
P[('gamma3', 'B')] = [r(4 * (D - 1), 1, 0, 0, 1, 2, 'B')]                                       # p. 40
P[('delta', 'B')] = [r(2, 0, 3, 0, 0, 3, 'B'), r(-2, 0, 2, 0, 0, 2, 'B')]                       # p. 41
P[('eps1', 'B')] = [r((D - 2) * (D - 1) / 2, 0, 2, 0, 0, 2, 'B'), r(3, 0, 2, 0, 1, 1, 'B'),
                    r(-4 * (D - 7), 0, 3, 0, 1, 2, 'B'), r(-2, 0, 2, 1, 1, 2, 'B'), r(4, 0, 2, 0, 1, 2, 'B'),
                    # 2nd printed line begins without an explicit sign; read as '+'
                    r((D - 1) * (D + 2) / 2, 0, 2, 0, 1, 1, 'B'),
                    r((2 * (D - 2) * (D - 5) + 64) / sp.Integer(4), 0, 3, 0, 1, 2, 'B'),
                    r(-(D - 2) * (D - 1) / 2, 0, 3, 0, 2, 1, 'B'),
                    r(D - 1, 0, 2, 1, 1, 2, 'B'), r(-4 * (D - 1), 0, 2, 0, 1, 2, 'B'), r(D - 2, 0, 2, 0, 1, 1, 'B'),
                    r(4, 1, 2, 0, 0, 3, 'B'), r(-4, 1, 1, 0, 0, 2, 'B'),
                    r(2 * (D - 2) * (D - 1), 0, 3, 0, 0, 3, 'B'), r(-2 * (D - 2) * (D - 1), 0, 2, 0, 0, 2, 'B')]  # p. 42
P[('eps2', 'B')] = [r(4, 1, 2, 0, 0, 3, 'B'), r(-4, 1, 1, 0, 0, 2, 'B')]                         # p. 43
P[('eps3', 'B')] = [r(2, 2, 1, 0, 0, 3, 'B'), r(-2, 2, 0, 0, 0, 2, 'B'),
                    r(2 * (D - 2), 1, 2, 0, 0, 3, 'B'), r(-2 * (D - 2), 1, 1, 0, 0, 2, 'B')]       # p. 43
P[('zeta', 'B')] = [r(-(D - 2) / 4, 0, 3, 0, 0, 2, 'B'), r(-sp.Rational(1, 2), 0, 3, 0, 1, 1, 'B'),
                    r(2, 0, 4, 0, 1, 2, 'B'), r(-(D - 2) / 4, 0, 4, 0, 1, 2, 'B'),
                    r(-sp.Rational(1, 2), 0, 3, 0, 1, 1, 'B'), r(1, 0, 4, 0, 1, 2, 'B'),
                    r(-(D - 2), 0, 4, 0, 0, 3, 'B'), r(D - 2, 0, 3, 0, 0, 2, 'B'),
                    r(-4, 0, 3, 0, 0, 3, 'B'), r(4, 0, 2, 0, 0, 2, 'B')]                       # p. 44

# printed header coefficients multiplying each row (Tables XXIV-XXXI, top box)
HEAD = {
    '1A': dict(eps1=C1, zeta=C1),
    '7A': dict(eps1=-C1, zeta=-C1),
    '2A': dict(gamma1=-C1, gamma2=-C1, delta=-C1, eps1=-C2, eps2=-C1, eps3=-C1, zeta=-C1),
    'B': dict(gamma1=C1, gamma3=C1, delta=C1, eps1=C1, eps2=C1, eps3=C1, zeta=C1),
}

PRINTED_TARGETS = {
    'rows': P,
    'headers': HEAD,
    'B121': "F d_a d'_r d'_s A = d_a d'_r d'_s I^3[FA'''] + d^3y (I[F'A'] + I^2[F'A'']) "
            "+ (y_a y_r's' + 2 y_(r' y_s')a) I[F'A'']",
    'B122': "2C1 k~^2 d_i[d_i iDcf Lap iDA] = 8k~^2 (aa')^(D/2-1) (d_i d_i[F Lap A] - d_i[F d_i Lap A])",
    'B125': "F d_i Lap' A = d_i Lap' I^3[FA'''] + (4H^4(aa')^2 Dx_i (D-1) + 8H^4(aa')^2 Dx_j eta_ij) I[F'A'']",
    'B126': "8k~^2(aa')^(D/2-1)(Lap^2 I^2[FA''] + 2(D-1)H^2aa' Lap I[F'A'] - Lap^2 I^3[FA'''] "
            "- 4(D-1)(D+1)H^4(aa')^2 I[F'A''] - 8(D+1)H^6(aa')^3 |Dx|^2 F'A'')",
    'B128': "8k~^2(aa')^(D/2-1)(Lap^2 I^2[FA''] + 2(D-1)H^2aa' Lap I[F'A'] - Lap^2 I^3[FA'''] "
            "- 2(D+1)H^2 aa' Lap I^2[F'A''])",
    # (129): -k~^2 { eps1 16((D+1) I^2[F'A''] - (D-1) I[F'A']) + zeta 8 (I^3[FA'''] - I^2[FA'']) }
    'B129': dict(eps1=[r(-16 * (D + 1), 0, 2, 0, 1, 2, 'A'), r(16 * (D - 1), 0, 1, 0, 1, 1, 'A')],
                 zeta=[r(-8, 0, 3, 0, 0, 3, 'A'), r(8, 0, 2, 0, 0, 2, 'A')]),   # already includes the leading minus
    'B130_sign': -1,     # -iM^2_3ptcross = -k~^2 sum op_i f_i
    'XXVII_header_delta': "(aa')^(D/2-1)(a^2+a'^2) H^2 Lap Box   [differs from (96) by H^2]",
}


# ------------------------------------------------------------------ sequential pass: corrected inputs
# Ledger entries that touch a T20 input (CORRECTIONS LEDGER, sequential pass):
#   T18-1  the prefactor of (B.104) [and hence of (B.122)-(B.130)] is kappa*kappa~ = (D-2) kappa^2/(8(D-1)),
#          not kappa~^2.  The rows are coefficients relative to this prefactor and do not change.
#   T02-2  i Delta_A, i Delta_B inside the series are functions of y (A(y), B(y)); used as such.
#   T18-(8) (B.104) carries +kappa*kappa~ in the definition sign of (B.13).
# No ledger entry changes a row-level input (C1..C4, operators, identities), so the derivation is
# unchanged; only the overall prefactor of (B.130) is replaced.
CORRECTED_INPUTS = dict(INPUTS)
CORRECTED_INPUTS['B104_prefactor'] = dict(src='B (104) with T18-1', expr="kappa*kappa~ = (D-2)kappa^2/(8(D-1)) (printed: kappa~^2)")
PREFACTOR_PRINTED = 'kappa~^2'
PREFACTOR_CORRECTED = (D - 2) / (8 * (D - 1))    # in units of kappa^2


if __name__ == '__main__':
    print('C1..C4 =', C1, C2, C3, C4)
    for k, v in INPUTS.items():
        print(k, '|', v['src'], '|', v['expr'])
    print()
    for (op, term), row in P.items():
        print('printed f_%s(%s) * header %s :' % (op, term, HEAD[term][op]))
        for t in row:
            print('    ', t)
    print('(129) as printed (with the leading minus absorbed):', PRINTED_TARGETS['B129'])
    print('(130) sign:', PRINTED_TARGETS['B130_sign'])
    print('sequential pass: corrected prefactor of (104)/(130) =', CORRECTED_INPUTS['B104_prefactor']['expr'])
