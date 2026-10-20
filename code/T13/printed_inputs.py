"""printed_inputs.py -- the printed inputs used by task T13, as SymPy objects with sources.

Purpose
    Collect, in one place, every printed equation of Paper B (S. Boran, E. O. Kahya,
    S. Park, arXiv:1704.05880v3) that T13 uses as an INPUT, transcribed from page
    renders (200-400 dpi) of PAPERS/P2_1704.05880v3.pdf.  The dictionary INPUTS is
    what derived.assemble() consumes; a corrected input can be propagated by editing
    a copy of INPUTS and calling assemble() again.

    The printed TARGETS of T13 are kept separately in printed_targets.py and are
    never used by derived.py.

Equations (all Paper B, arXiv v3, page numbers of the PDF)
    (13) p.3  definition  -iM^2_4pt(x;x') = < i delta^2 S[phi,h] / delta phi(x) delta phi(x') >_0
    (14) p.3  L_K = -1/2 d_mu phi d_nu phi { eta^{mu nu} + kappa(eta^{mu nu} h/2 - h^{mu nu})
                    + kappa^2( eta^{mu nu} h^2/8 - eta^{mu nu} h^{rho sigma} h_{rho sigma}/4
                               - h h^{mu nu}/2 + h^{mu rho} h_rho^nu ) + O(kappa^3) }
    (32) p.5  i Delta_cf(x;x') = (a a')^{D/2-1} F(y),  F = H^{D-2} Gamma(D/2-1) (4/y)^{D/2-1}/(4 pi)^{D/2}
              (needed only to read the symbol "i Delta_cf" in (47)-(48))
    (40) p.6  i[_{mu nu} Delta_{rho sigma}] = sum_{I=A,B,C} [_{mu nu} T^I_{rho sigma}] i Delta_I
    (42) p.6  [T^A] = 2 etabar_{mu(rho} etabar_{sigma)nu} - 2/(D-3) etabar_{mu nu} etabar_{rho sigma}
    (43) p.6  [T^B] = -4 delta^0_{(mu} etabar_{nu)(rho} delta^0_{sigma)}
    (44) p.6  [T^C] = 2/((D-3)(D-2)) [(D-3) d^0_mu d^0_nu + etabar_{mu nu}][(D-3) d^0_rho d^0_sigma + etabar_{rho sigma}]
    (45) p.6  i Delta_A = A(y) + k ln(a a'),  k = H^{D-2} Gamma(D-1) / ((4 pi)^{D/2} Gamma(D/2))
    (46) p.6  A(y) = H^{D-2}/(4pi)^{D/2} { Gamma(D/2-1)(4/y)^{D/2-1} + Gamma(D/2+1)/(D/2-2) (4/y)^{D/2-2}
                    - pi cot(pi D/2) Gamma(D-1)/Gamma(D/2)
                    + sum_{n>=1} [ (1/n) Gamma(n+D-1)/Gamma(n+D/2) (y/4)^n
                                   - 1/(n-D/2+2) Gamma(n+D/2+1)/Gamma(n+2) (y/4)^{n-D/2+2} ] }
    (47) p.7  i Delta_B = i Delta_cf - H^{D-2}/(4pi)^{D/2} sum_{n>=0} { Gamma(n+D-2)/Gamma(n+D/2) (y/4)^n
                    - Gamma(n+D/2)/Gamma(n+2) (y/4)^{n-D/2+2} }
    (48) p.7  i Delta_C = i Delta_cf + H^{D-2}/(4pi)^{D/2} sum_{n>=0} { (n+1) Gamma(n+D-3)/Gamma(n+D/2) (y/4)^n
                    - (n-D/2+3) Gamma(n+D/2-1)/Gamma(n+2) (y/4)^{n-D/2+2} }
    (55) p.7  Box = (1/sqrt(-g^)) d_mu(sqrt(-g^) g^{mu nu} d_nu) = -a^-2 d_0^2 - (D-2) H a^-1 d_0 + a^-2 nabla^2
    (4)  p.2  a(eta) = -1/(H eta)
    (30) p.5  etabar_{mu nu} = eta_{mu nu} + d^0_mu d^0_nu,  deltabar^mu_nu = d^mu_nu - d^mu_0 d^0_nu

Notes on the reading of the inputs (see the T13 chapter)
    * (47)-(48) write "i Delta_cf"; in KW07 (I.27)-(I.28) this symbol is the de Sitter
      CC propagator F(y), whereas Paper B's (32) defines i Delta_cf = (aa')^{D/2-1}F(y).
      Sequential pass: ledger T02-2 fixes the reading F(y) inside the series (key
      'iDcf_in_47_48' = 'F'). In dimensional regularization the coincidence limit of
      either reading is 0, so no T13 target depends on the choice.
    * (29) prints g^_{mu nu} = eta_{mu nu}, R^ = 0, which contradicts (55); ledger T02-1
      gives g^ = a^2 eta, R^ = D(D-1)H^2, the background with which (55) holds. (55) is used.

Sequential pass (corrected inputs)
    LEDGER_STATUS records, for every input, which ledger entry (if any) touches it.
    No ledger entry changes the value of a T13 input: CORRECTED_INPUTS == INPUTS.
    The earlier corrected outputs used by T13 are: T01 (1), (3), (4) [rescaled frame,
    B (14) confirmed, definition of -iM~^2]; T02 (1)-(4) [graviton sector = KW07, series
    with F(y), Box of (55), B (29) and (18) readings]; T10 (1), (2), (4), (5) [insertion
    sign, corrected vertices, allowed local divergences, renormalized-family convention],
    the last ones only in the classification of the discrepancies.

Runtime
    < 1 s (definitions only; running the file prints the dictionary).
"""
import sympy as sp

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
Pc = sp.Symbol('Pc')                     # pi*cot(pi*D/2)
n = sp.Symbol('n', integer=True, nonnegative=True)
N = H**(D - 2)/(4*sp.pi)**(D/2)          # common prefactor of (46)-(48)

INPUTS = {
    # (13): -iM^2_4pt = + i < delta^2 S / delta phi delta phi' >_0   (sign of the definition)
    'sign13': sp.Integer(1),
    # (14): overall factor of L_K and the four O(kappa^2) coefficients
    'pref14': sp.Rational(-1, 2),
    'q14': {'eta_h2': sp.Rational(1, 8),          # eta^{mu nu} h^2
            'eta_hh': sp.Rational(-1, 4),         # eta^{mu nu} h^{rho sigma} h_{rho sigma}
            'h_hmn': sp.Rational(-1, 2),          # h h^{mu nu}
            'hmr_hrn': sp.Integer(1)},            # h^{mu rho} h_rho^nu
    # (42)-(44)
    'tA': (sp.Integer(2), -2/(D - 3)),
    'tB': -4,
    'tC': (2/((D - 3)*(D - 2)), D - 3),
    # (45): k, and the y^0 term of (46)
    'k': H**(D - 2)*sp.gamma(D - 1)/((4*sp.pi)**(D/2)*sp.gamma(D/2)),
    'A_y0_over_N': -Pc*sp.gamma(D - 1)/sp.gamma(D/2),
    'lnaa_coeff_45': sp.Integer(1),               # i Delta_A = A + (this) * k ln(aa')
    # (47), (48): the y^0 (n = 0, first sum) terms, divided by N, with their printed signs
    'B_y0_over_N': -sp.gamma(D - 2)/sp.gamma(D/2),
    'C_y0_over_N': +sp.Integer(1)*sp.gamma(D - 3)/sp.gamma(D/2),
    # full series terms (for the numerical coincidence check), as functions of n
    'A_series': {'lead1': sp.gamma(D/2 - 1), 'lead2': sp.gamma(D/2 + 1)/(D/2 - 2),
                 'pos': lambda nn: sp.gamma(nn + D - 1)/(nn*sp.gamma(nn + D/2)),
                 'shift': lambda nn: -sp.gamma(nn + D/2 + 1)/((nn - D/2 + 2)*sp.gamma(nn + 2))},
    'B_series': {'pos': lambda nn: -sp.gamma(nn + D - 2)/sp.gamma(nn + D/2),
                 'shift': lambda nn: +sp.gamma(nn + D/2)/sp.gamma(nn + 2)},
    'C_series': {'pos': lambda nn: +(nn + 1)*sp.gamma(nn + D - 3)/sp.gamma(nn + D/2),
                 'shift': lambda nn: -(nn - D/2 + 3)*sp.gamma(nn + D/2 - 1)/sp.gamma(nn + 2)},
    'iDcf_in_47_48': 'F',                          # or "(aa')^(D/2-1) F"  (no effect at coincidence)
    # (55): a^2 Box = c_tt d_0^2 + c_t (H a) d_0 + c_xx nabla^2
    'box55': {'c_tt': sp.Integer(-1), 'c_t': -(D - 2), 'c_xx': sp.Integer(1)},
}

SOURCES = {
    'sign13': 'B (13), p.3', 'pref14': 'B (14), p.3', 'q14': 'B (14), p.3',
    'tA': 'B (42), p.6', 'tB': 'B (43), p.6', 'tC': 'B (44), p.6',
    'k': 'B (45), p.6', 'A_y0_over_N': 'B (46), p.6', 'lnaa_coeff_45': 'B (45), p.6',
    'B_y0_over_N': 'B (47), p.7', 'C_y0_over_N': 'B (48), p.7',
    'A_series': 'B (46)', 'B_series': 'B (47)', 'C_series': 'B (48)',
    'iDcf_in_47_48': 'B (47)-(48) with (32)', 'box55': 'B (55), p.7',
}

LEDGER_STATUS = {
    'sign13': 'T01-2c / T01 (4): the definition is for phi~ and M~^2 (rescaled frame); value +1 unchanged',
    'pref14': 'no ledger entry; T01 (3) confirms B (14) as printed',
    'q14': 'no ledger entry; T01 (3) confirms B (14) as printed',
    'tA': 'no ledger entry; T02 (1): tensor factors = KW07 (I.22)-(I.24), they invert the kinetic operator',
    'tB': 'no ledger entry; T02 (1)',
    'tC': 'no ledger entry; T02 (1)',
    'k': 'no ledger entry; T02-4 concerns the label A(y) of iDelta_A in B (59), not B (45) used here',
    'A_y0_over_N': 'no ledger entry; T02 (2): series (46)-(48) solve D_I iDelta_I = i delta',
    'lnaa_coeff_45': 'no ledger entry (B (45) carries k ln(aa\') explicitly; cf. T02-4)',
    'B_y0_over_N': 'no ledger entry',
    'C_y0_over_N': 'no ledger entry',
    'A_series': 'no ledger entry', 'B_series': 'T02-2 (reading of iDelta_cf only)', 'C_series': 'T02-2 (reading only)',
    'iDcf_in_47_48': 'T02-2: iDelta_cf = F(y) inside the series; value "F" (no effect at coincidence)',
    'box55': 'T02-1 (B (29) must read g^ = a^2 eta, R^ = D(D-1)H^2) and T02 (3): (55) confirmed; value unchanged',
}
CORRECTED_INPUTS = dict(INPUTS)          # identical values (see LEDGER_STATUS)
CORRECTED_INPUTS['iDcf_in_47_48'] = 'F'  # ledger T02-2 (already the value used in INPUTS)
CORRECTED_SOURCES = dict(SOURCES)
CORRECTED_SOURCES['sign13'] = 'B (13) for phi~; T01 corrected output (4) (rescaled frame)'
CORRECTED_SOURCES['box55'] = 'B (55) with g^ = a^2 eta (ledger T02-1); T02 corrected output (3)'
CORRECTED_SOURCES['iDcf_in_47_48'] = 'B (47)-(48) with iDelta_cf = F(y) (ledger T02-2)'
# Ledger entries that are T13 targets or classification inputs, not value inputs:
#   T02-3 (B (18) is a nu-trace, convention): B (18) is a T13 target; ruled there, not counted again in T13.
#   T10-4 (c2 vertex = H^2 d^2), T10-5 (allowed structures), T10-6 (insertion sign), T10-8 ((135) lacks c4):
#   used only to classify the T13 discrepancies (absorbable or not) and in check_10_sequential.py.


if __name__ == '__main__':
    for key, val in INPUTS.items():
        if key.endswith('_series'):
            print(f"{key:15s} [{SOURCES[key]}]: series coefficients (functions of n)")
        else:
            print(f"{key:15s} [{SOURCES[key]}]: {val}")
    print()
    same = all((CORRECTED_INPUTS[kk] is INPUTS[kk]) or (CORRECTED_INPUTS[kk] == INPUTS[kk]) for kk in INPUTS)
    print('sequential pass -- ledger status of each input (CORRECTED_INPUTS == INPUTS: %s):' % same)
    for kk, vv in LEDGER_STATUS.items():
        print('  %-15s %s' % (kk, vv))
