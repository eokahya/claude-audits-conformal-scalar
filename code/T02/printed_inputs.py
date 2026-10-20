"""printed_inputs.py -- Task T02: the printed inputs used by the T02 checks, as SymPy objects with sources.

Purpose
    One place that holds every printed quantity the T02 scripts and derived.assemble() use.  Each entry is
    (value, source).  Printed TARGETS are kept in PRINTED_TARGETS and are used only for the final comparison,
    never as inputs of a derivation.

Conventions
    N = H^(D-2)/(4 pi)^(D/2);  z = y/4;  the series are stored as coefficient functions of n.
    A = arXiv:1409.7753v2, B = arXiv:1704.05880v3, C = arXiv:1708.01831v3, KW07 = Phys. Rev. D 76, 124005.

Runtime
    Import only (< 1 s).  Running it prints the table.
"""
import sympy as sp

D, H, n = sp.symbols('D H n')
G = sp.gamma
N = H**(D - 2)/(4*sp.pi)**(D/2)

# ---------------------------------------------------------------- inputs (allowed)
PRINTED_INPUTS = {
    # literature / KW07 inputs (verified or used as given by the prior KW07 audit)
    'Rhat':        (D*(D - 1)*H**2, 'A (31) = KW07 (I.9)'),
    'xi':          ((D - 2)/(4*(D - 1)), 'A (3): coefficient (D-2)/(8(D-1)) of phi^2 R sqrt(-g), xi = 2 x that'),
    'k':           (N*G(D - 1)/G(D/2), 'KW07 (I.13) (= A (47))'),
    # coefficients of the operator (37) = KW07 (I.16):  P_A = c1 dbar dbar + c2 eta eta + c3 (d0)^4,  P_B = cB d0 dbar d0,  P_C = cC (d0)^4
    'P_c1':        (sp.Rational(1, 2), 'KW07 (I.16)'),
    'P_c2':        (-sp.Rational(1, 4), 'KW07 (I.16)'),
    'P_c3':        (-1/(2*(D - 3)), 'KW07 (I.16)'),
    'P_cB':        (sp.Integer(1), 'KW07 (I.16)'),
    'P_cC':        ((D - 2)/(2*(D - 3)), 'KW07 (I.16)'),
    # masses of D_B, D_C (KW07 (I.18), (I.19)):  D_I = D_A - m_I^2 sqrt(-g)
    'mB2':         ((D - 2)/(D*(D - 1))*D*(D - 1)*H**2, 'KW07 (I.18) with Rhat = D(D-1)H^2'),
    'mC2':         (2*(D - 3)/(D*(D - 1))*D*(D - 1)*H**2, 'KW07 (I.19)'),
    # tensor factors (I.22)-(I.24):  T^A = tA1 2 etabar etabar(sym) + tA2 etabar etabar ; T^B = tB d0 etabar d0 (sym) ; T^C = tC f f, f=(tCf) d0d0+etabar
    'TA_1':        (sp.Integer(2), 'KW07 (I.22): 2 etabar_{mu(rho} etabar_{sigma)nu}'),
    'TA_2':        (-2/(D - 3), 'KW07 (I.22)'),
    'TB':          (-sp.Integer(4), 'KW07 (I.23): -4 delta^0_(mu etabar_nu)(rho delta^0_sigma)'),
    'TC':          (2/((D - 2)*(D - 3)), 'KW07 (I.24)'),
    'TC_f':        (D - 3, 'KW07 (I.24)'),
    # MMC propagator A(y) (KW07 (I.14), with the first coefficient corrected by the prior audit, finding C4)
    'A_c0_KW07printed': (G(D/2 - 1)/(D/2 - 1), 'KW07 (I.14) as printed (typo C4 of the prior audit)'),
    'A_c1':        (G(D/2 + 1)/(D/2 - 2), 'KW07 (I.14), second term'),
    'A_const':     (-sp.pi*sp.cot(sp.pi*D/2)*G(D - 1)/G(D/2), 'KW07 (I.14)'),
    'A_an':        (G(n + D - 1)/(n*G(n + D/2)), 'KW07 (I.14): coefficient of z^n, n>=1'),
    'A_nonan':     (-G(n + D/2 + 1)/((n - D/2 + 2)*G(n + 2)), 'KW07 (I.14): coefficient of z^(n-D/2+2), n>=1'),
    # conformal propagator (dS form) and B, C series
    'cf_c0':       (G(D/2 - 1), 'KW07 (I.26) = A (34): iDelta_cf = N Gamma(D/2-1)(4/y)^(D/2-1)'),
    'B_an':        (-G(n + D - 2)/G(n + D/2), 'KW07 (I.27): coefficient of N z^n, n>=0'),
    'B_nonan':     (+G(n + D/2)/G(n + 2), 'KW07 (I.27): coefficient of N z^(n-D/2+2), n>=0'),
    'C_an':        ((n + 1)*G(n + D - 3)/G(n + D/2), 'KW07 (I.28)'),
    'C_nonan':     (-(n - D/2 + 3)*G(n + D/2 - 1)/G(n + 2), 'KW07 (I.28)'),
    # flat propagator normalization quoted in B (175)
    'flat_norm':   (G(D/2 - 1)/(4*sp.pi**(D/2)), 'B (175) (literature flat massless propagator)'),
    # A (4)/(6): background and graviton field
    'a':           (None, 'A (4): a = -1/(H eta); A (6): g = a^2 (eta + kappa h)'),
}

# ---------------------------------------------------------------- printed targets (comparison only)
PRINTED_TARGETS = {
    'A48_c0':        (G(D/2 - 1), 'A (48) and B (46), first coefficient'),
    'A62_box_d0':    (-(D - 2)*H, 'A (62) = B (55): coefficient of a^-1 d_0 in Box'),
    'A63_prefactor': (G(D/2 - 1)/(4*sp.pi)**(D/2)*4**(D/2 - 1), 'A (63) = B (32) = B (58): coefficient of (Delta x^2)^(1-D/2)'),
    'B60_local':     (sp.I, 'B (60) = KW07 (I.52): delta^0 delta^0 i a^(2-D) delta^D; coefficient i (times a^(2-D))'),
    'B29_ghat':      ('eta', 'B (29) as printed: ghat = eta, Rhat = 0'),
    'C12_box_d0':    (-2*H, 'C (12): Box = a^-2[-d0^2 - 2aH d0 + Laplacian] (D=4)'),
}

# ---------------------------------------------------------------- sequential pass: corrected inputs
# Ledger handed to T02 in the sequential pass (errors established by earlier tasks): T01-1 (label of the A (12)
# bracket), T01-2a/b/c (curvature term, index and frame of A (2)/B (1)).  None of them enters a T02 input: T02 uses
# the background A (4), (6), the KW07 graviton sector and the free scalar propagator only.  T01's corrected output (1)
# and (5) (rescaled frame, <phi~ phi~'>_0 = (aa')^(D/2-1) F(y), phi = a^(1-D/2) phi~) is what T02 derives and is used
# only as a consistency check (check_seq.py (c)).  Hence the corrected inputs equal the printed inputs.
LEDGER_APPLIED = ['T01-1', 'T01-2a', 'T01-2b', 'T01-2c']
LEDGER_AFFECTS_T02_INPUTS = False
CORRECTED_INPUTS = dict(PRINTED_INPUTS)

if __name__ == '__main__':
    for name, (val, src) in PRINTED_INPUTS.items():
        print(f'{name:18s} {str(val):55s} [{src}]')
    print('-- targets (comparison only) --')
    for name, (val, src) in PRINTED_TARGETS.items():
        print(f'{name:18s} {str(val):55s} [{src}]')
