"""corrected_inputs.py -- the CORRECTED inputs of T23 (sequential pass), as sympy objects, with their sources.

Purpose
    The sequential pass of the audit derives the kinetic local terms of Paper B (arXiv:1704.05880v3) from
    OUR corrected upstream results instead of the printed ones.  This file re-types those corrected
    results (ledger entries and corrected outputs of earlier tasks) so that every T23 script stays
    standalone.  The values are copied from the corrected outputs; check_transcription.py (run in the
    audit's scratch area, see README) compared them with the upstream code.

Corrected inputs recorded here
    * Totals of Tables XI-XX: T17 corrected outputs (ledger T16-10..T16-13, T17-1..T17-5).  Coefficients
      t1, t2 of N (1/y)^(D-1), N (1/y)^(D-2), N = H^(2D-4) pi^(-D) Gamma(D/2-1)^2, exact in D; no (1/y)^D
      term; the exact-D 1/y slot  a(D) y^(3-D) [unit N] + b(D) y^(1-D/2) [unit N*G1/g], and its finite
      D = 4 value (c + l ln(y/4))/y [unit H^4/pi^4].
    * Overall sign of the normal part: -iM~^2_3ptK|normal = +kappa^2 sum_X X[f_X] (ledger T16-6).
    * Local addition that accompanies the row representation (ledger T16-14, T17 corrected output (3)):
          + i kappa^2 k {2 m X H^2 a^2 + Lap/(D-2)} delta^D,  X = C_A Pc + 2/(D-3)^2,  m = D(D-2)/4.
      (Not the inner-delta local part (64)-(67): that would double count X d0^2.)
    * Kinetic 4-point part, exact in D (T13 corrected output (4)-(5), ledger T13-7a..c):
          i kappa^2 k {D(D-1)/4 [Pc - ln(aa')] d^2 - D [Pc - ln(aa')] Lap - D(D-1)/4 H^2 a^2} delta^D
        + i kappa^2 k (D-4)/(2(D-2)(D-3)) {D d0^2 + (D-2) Lap} delta^D,     d^2 = a^2 Box + (D-2) H a d0.
    * Logarithm part, local, exact in D (T15 corrected output (1), ledger T15-1..T15-3):
          i kappa^2 k { ln(aa') [(D-1)/(D-3) d^2 - 4/(D-3) Lap] + (D-1)/(D-3) H^2 a^2 } delta^D.
      Convention for both: ln(aa') O delta acts on g as L O g + O(L g), L = ln a.
    * Counterterm vertices (ledger T10-3, T10-4): V[P1] = S1 + (D-2) S2 + 2(D-2) S5, V[P2] = S2 + (D-2) S6
      (= H^2 d^mu d_mu), V[P3] = S3, V[P4] = S4; vertices are ADDED (T10-6).
    * Unchanged printed inputs: local parts of (145), (146) (T09 confirmed them), (148)-(150) (T09), the
      operators (90)-(100) (T05/T16).  (147) is not needed (no (1/y)^D term in any corrected Total).

Units:  k = H^(D-2) Gamma(D-1)/((4pi)^(D/2) Gamma(D/2)) = H^2 k',  k' = H^(D-4)Gamma(D-1)/((4pi)^(D/2)Gamma(D/2)).
        All shares below are coefficients of i kappa^2 k' S_j delta^D with the T10 structures
        S1 = a^2 Box^2, S2 = H^2 a^2 Box, S3 = H^4 a^2, S4 = H^2 Lap, S5 = H a d0 Box, S6 = H^3 a d0
        (structure keys B2, HB, H4, L, dB, H3d of printed_inputs.py).
Method: none (data).  Expected output: expected_output/corrected_inputs.txt.  Runtime < 1 s.
"""
import sympy as sp
from printed_inputs import D

Pc = sp.pi*sp.cot(sp.pi*D/2)
P = sp.Symbol('P')          # stands for pi cot(pi D/2) inside the T17 slot coefficients
CA = (D - 1)/(D - 3)
CC = 2*(D - 2)/(D - 3)
m = D*(D - 2)/4
X = CA*Pc + 2/(D - 3)**2

# ---------------------------------------------------------------------------------------------------
# T17 corrected Totals of Tables XI-XX (from the T16 derived rows; header -C_C; +kappa^2 sum_X X[f_X]).
# (t1, t2): coefficients of N (1/y)^(D-1) and N (1/y)^(D-2).
TOTALS_T17 = {
    'alpha':  (sp.Integer(0), -D/(64*(D - 1))),
    'beta2':  (D*(D - 2)**2/(64*(D - 1)), (D - 2)*(D**3 - 6*D**2 - 4*D + 12)/(512*(D - 1))),
    'gamma1': (D*(D - 2)**3*(3*D - 2)/(128*(D - 1)),
               (D - 2)**2*(3*D**4 - 43*D**3 + 48*D**2 + 20*D - 24)/(1024*(D - 1))),
    'gamma2': (-D*(D - 2)**2/64, -(D - 2)**2*(D**3 - 6*D**2 - 4*D + 12)/(512*(D - 1))),
    'gamma3': (D*(D - 2)**2/64, sp.Integer(0)),
    'delta':  (sp.Integer(0), D/(128*(D - 1))),
    'eps1':   (-D*(D - 2)**2/(32*(D - 1)), -(D - 2)*(D**3 - D**2 - 14*D + 16)/(256*(D - 1))),
    'eps2':   (sp.Integer(0), -(D - 2)**2*(5*D - 2)/(256*(D - 1))),
    'eps3':   (sp.Integer(0), (D - 2)**2*(2*D - 1)/(128*(D - 1))),
    'zeta':   (sp.Integer(0), sp.Integer(0)),
}
# Exact-D 1/y slot (T17 corrected output (2)):  a(D) y^(3-D) [unit N] + b(D) y^(1-D/2) [unit N G1/g],
# G1/g = Gamma(D+1)/(Gamma(D/2+1) Gamma(D/2-1) 4^(D/2)); P = pi cot(pi D/2).
SLOT_T17 = {
    'alpha':  (-D*(D - 16)*(D - 2)/(512*(D - 4)*(D - 3)),
               -(D**2*P - 4*D*P + 3*P + 2)/(8*(D - 3)**2*(D - 1))),
    'beta2':  ((D - 2)*(D**4 - 10*D**3 + 32*D**2 - 80*D - 128)/(8192*(D - 3)), 1/(8*(D - 1))),
    'gamma1': ((D - 2)**2*(3*D**6 - 90*D**5 + 672*D**4 - 2272*D**3 + 3168*D**2 + 128*D - 1024)
               / (16384*(D - 4)*(D - 3)),
               (D - 2)*(D**5*P - 6*D**4*P + 8*D**4 + 11*D**3*P - 30*D**3 - 6*D**2*P - 44*D**2 + 240*D - 144)
               / (128*(D - 3)**2*(D - 1))),
    'gamma2': (-(D - 2)*(D**4 - 10*D**3 + 32*D**2 - 80*D - 128)/8192, -(D - 2)/(16*(D - 1))),
    'gamma3': (-(D - 2)*(D**4 - 10*D**3 + 32*D**2 - 80*D - 128)/8192, -(D - 2)**2/(32*(D - 1))),
    'delta':  (D*(D - 2)*(D**2 - 19*D + 12)/(1024*(D - 4)*(D - 3)*(D - 1)),
               (4*D**2*P + 3*D**2 - 20*D*P - 14*D + 24*P + 19)/(16*(D - 3)**2*(D - 2)*(D - 1))),
    'eps1':   (-(D - 2)*(D**5 - D**4 - 28*D**3 + 72*D**2 - 344*D + 320)/(4096*(D - 3)*(D - 1)),
               -sp.Rational(3, 8)/(D - 1)),
    'eps2':   (-(D - 2)*(5*D**5 - 57*D**4 + 218*D**3 - 414*D**2 + 368*D - 96)/(2048*(D - 4)*(D - 3)*(D - 1)),
               -(4*D**3*P - D**3 - 20*D**2*P + 18*D**2 + 24*D*P - 65*D + 72)/(64*(D - 3)**2*(D - 1))),
    'eps3':   ((D - 2)*(2*D**3 - 3*D**2 + 3*D - 4)/(1024*(D - 1)), -(D - 2)/(16*(D - 1))),
    'zeta':   (-D*(D - 2)/(256*(D - 3)*(D - 1)),
               (D**3*P - 9*D**2*P - 2*D**2 + 26*D*P + 11*D - 24*P - 16)/(4*(D - 3)**2*(D - 2)*(D - 1))),
}
G1_over_g = sp.gamma(D + 1)/(sp.gamma(D/2 + 1)*sp.gamma(D/2 - 1)*4**(D/2))
# finite D = 4 value of the slot, (c + l ln(y/4))/y, unit H^4/pi^4 (T17 corrected output (1))
SLOT_D4_T17 = {
    'alpha': (-sp.Rational(3, 16), -sp.Rational(3, 32)), 'beta2': (-sp.Rational(3, 64), 0),
    'gamma1': (sp.Rational(9, 32), sp.Rational(3, 8)), 'gamma2': (sp.Rational(3, 64), 0),
    'gamma3': (sp.Rational(3, 64), 0), 'delta': (sp.Rational(25, 192), sp.Rational(1, 16)),
    'eps1': (sp.Rational(11, 192), 0), 'eps2': (-sp.Rational(61, 192), -sp.Rational(1, 8)),
    'eps3': (sp.Rational(5, 192), 0), 'zeta': (-sp.Rational(1, 96), 0)}

# ---------------------------------------------------------------------------------------------------
# Shares in units i kappa^2 k' (structure keys of printed_inputs.STRUCTS), exact in D.
# 'nonlog': coefficients of S_j delta;  'ln': coefficients of ln(aa') S_j delta (kernel convention).
SHARES = {
    # T13: kinetic 4-point part
    '4pt': {'nonlog': {'HB': D*(D - 1)/4*Pc - D*(D - 4)/(2*(D - 2)*(D - 3)),
                       'H3d': (D - 2)*(D*(D - 1)/4*Pc - D*(D - 4)/(2*(D - 2)*(D - 3))),
                       'L': -D*Pc + (D - 1)*(D - 4)/((D - 2)*(D - 3)),
                       'H4': -D*(D - 1)/4},
            'ln': {'HB': -D*(D - 1)/4, 'H3d': -(D - 2)*D*(D - 1)/4, 'L': D}},
    # T16-14 / T17 (3): local addition accompanying the row representation (non-log 3-point part)
    'addition': {'nonlog': {'H4': 2*m*X, 'L': 1/(D - 2)}, 'ln': {}},
    # T15: local part of the logarithm contributions (terms 1-4 with i Delta_A -> k ln(aa'))
    'log3pt': {'nonlog': {'H4': (D - 1)/(D - 3)},
               'ln': {'HB': (D - 1)/(D - 3), 'H3d': (D - 1)*(D - 2)/(D - 3), 'L': -4/(D - 3)}},
}

# Counterterm vertices (T10 corrected outputs (2)): i c_k kappa^2 V[P_k] delta^D, added to -iM~^2
VERTICES = {
    'c1': {'B2': 1, 'HB': D - 2, 'dB': 2*(D - 2)},
    'c2': {'HB': 1, 'H3d': D - 2},
    'c3': {'H4': 1},
    'c4': {'L': 1},
}

CORRECTED_INPUTS = {
    'totals': {Xn: TOTALS_T17[Xn] for Xn in TOTALS_T17},
    'tables_sign': 1,
    'shares': SHARES,
}

if __name__ == '__main__':
    print('T23 corrected inputs (sequential pass)')
    print('T17 corrected Totals: (t1 = coeff of N(1/y)^(D-1), t2 = coeff of N(1/y)^(D-2)) and the 1/y slot')
    for Xn, (t1, t2) in TOTALS_T17.items():
        a, b = SLOT_T17[Xn]
        print(f'  {Xn:7s} t1 = {sp.factor(t1)} ; t2 = {sp.factor(t2)}')
        print(f'  {"":7s} slot a = {sp.factor(a)} ; b = {sp.factor(b)} ; D=4: (c, l) = {SLOT_D4_T17[Xn]}')
    print('Shares (units i kappa^2 k\'):')
    for name, sh in SHARES.items():
        print(f'  {name:9s} nonlog {{{", ".join(f"{k}: {sp.factor(v)}" for k, v in sh["nonlog"].items())}}}')
        print(f'  {"":9s} ln     {{{", ".join(f"{k}: {sp.factor(v)}" for k, v in sh["ln"].items())}}}')
    print('Vertices (T10):', VERTICES)
