"""
corrected_inputs.py -- T27 (sequential pass): the CORRECTED inputs of T27, i.e. the corrected outputs of earlier
tasks that enter Paper B (165)-(174), transcribed with their source.  check_11_transcription.py re-reads the stored
upstream outputs (read only) and confirms every transcription.

Conventions (all exact in D unless stated)
  * Structures acting on delta^D(x-x') (T10 basis):
        S1 = a^2 Box^2, S2 = H^2 a^2 Box, S3 = H^4 a^2, S4 = H^2 Lap, S5 = H a d0 Box, S6 = H^3 a d0,
        S7 = Lap Box, S8 = a^-2 Lap^2, S9 = H a^-1 Lap d0       (S7-S9 are not counterterm structures).
  * -iM~^2_reg (rescaled frame, definition sign of B (13)) contains  i kappa^2 sum_j d_j S_j delta^D  with
        d_j = K { G * T_j + R * s_j },   K = H^(D-4)/(4 pi)^(D/2),  G = Gamma(D/2)/((D-4)(D-3)),
        R = Gamma(D-1)/Gamma(D/2),  Pc = pi cot(pi D/2).
    For the cross part T_j already contains the prefactor w = kappa kappa~/kappa^2 = (D-2)/(8(D-1)) (T18-1; T25's
    'bracket').  Every d_j below is stored WITHOUT the factor K.

Sources (corrected outputs of the sequential pass; ledger items in brackets)
  KINETIC local part ........ T23 corrected outputs (5), code/T23 expected_output/derived.txt ('CORRECTED' block):
                              Totals of the corrected Tables III-V (T16/T17 rows) and the shares s_j of T13 (4-point),
                              T16-14 (local addition, reading R) and T15 (log part); bookkeeping (L).
  CROSS local part .......... T25 corrected outputs (3)-(4), code/T25 expected_output/corrected_outputs.json:
                              representation R3 (pure counterterm form; pairs with the canonical Table X of T26)
                              and representation R2 (pairs with T26's R2 Table X; contains finite S7, S9 terms).
  VERTICES .................. T10 corrected outputs (2) [T10-3, T10-4]:  V[P1] = S1 + (D-2) S2 + 2(D-2) S5 (= B (132)),
                              V[P2] = S2 + (D-2) S6 = H^2 d^2 (replaces B (133)), V[P3] = S3, V[P4] = S4; vertices are
                              ADDED to -iM~^2 (T10 (1), B (13)).
  LOCAL ln(aa') LINE ........ kinetic: T13-7b, T15-3, T15 (5), T23-4: identically O(D-4), i.e. 0 at D = 4;
                              cross: T19-2/T19-3: no ln(aa') term (only the c3-form -4 H^4 a^2 delta, inside s3).
  TABLE VI (kinetic nonlocal) T24 corrected outputs (2) (representation R; pairs with T23's local part), units
                              kappa^2 H^4/(4pi)^4, x = y/4  [T24-1..T24-6, T15-4].
  TABLE X (cross nonlocal) .. T26 corrected outputs (2)-(4): canonical (= R3 as a distribution), R3, R2; units
                              kappa kappa~ H^4/(4pi)^4 [T26-1, T26-2; T18-1, T19-4, T20-1].
  CLOSED FORMS (x != x', D=4) T24 (1) (kinetic) and T26 (1) (cross), canonical form
                              kernel = (aa') H^8 [ p^2 Phi_pp + p s Phi_ps + s^2 Phi_ss ],  p = aa', s = a^2 + a'^2.
  TABLE X WEIGHT ............ T18-1: cross part proportional to kappa kappa~; in units of kappa^2 the corrected
                              Table X carries the weight (D-2)/(8(D-1)) -> 1/12.
Run:  python3 corrected_inputs.py   (< 1 s; prints a summary)
"""
import sympy as sp
from common import D, G, R, P, gE

Pc = P
C_A = (D - 1) / (D - 3)

S_NAMES = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8', 'S9']
S_LABEL = {'S1': 'a^2 Box^2', 'S2': 'H^2 a^2 Box', 'S3': 'H^4 a^2', 'S4': 'H^2 Lap', 'S5': 'H a d0 Box',
           'S6': 'H^3 a d0', 'S7': 'Lap Box', 'S8': 'a^-2 Lap^2', 'S9': 'H a^-1 Lap d0'}

# ------------------------------------------------------------------------------------------- kinetic (T23)
_T2K = (D**4 - 5*D**3 + 4*D - 24) / (4 * (D - 2) * (D - 1))
KIN_T = {'S1': 0, 'S2': _T2K,
         'S3': (2*D**6 - 33*D**5 + 133*D**4 - 174*D**3 - 20*D**2 + 200*D - 96) / (8 * (D - 2) * (D - 1)),
         'S4': -(D**4 - 9*D**3 + 12*D**2 - 16) / (4 * (D - 2) * (D - 1)),
         'S5': 0, 'S6': (D - 2) * _T2K, 'S7': 0, 'S8': 0, 'S9': 0}
_s2K = D * (D - 1) / 4 * Pc - D * (D - 4) / (2 * (D - 2) * (D - 3))                   # T13 (5)
KIN_S = {'S1': 0, 'S2': _s2K,
         'S3': D * (D - 2) / 2 * (C_A * Pc + 2 / (D - 3)**2) - (D - 1) * (D - 4) * (D + 1) / (4 * (D - 3)),
         'S4': -D * Pc + (D**2 - 4*D + 1) / ((D - 2) * (D - 3)),
         'S5': 0, 'S6': (D - 2) * _s2K, 'S7': 0, 'S8': 0, 'S9': 0}
KIN_QUOTED = {  # T23 corrected outputs (5): (residue, finite) in units K, finite part incl. gamma
    'S1': (0, 0), 'S2': (9, sp.Rational(143, 6) - sp.Rational(9, 2) * gE), 'S3': (0, sp.Rational(265, 6)),
    'S4': (-10, -sp.Rational(71, 3) + 5 * gE), 'S5': (0, 0), 'S6': (18, sp.Rational(170, 3) - 9 * gE)}

# --------------------------------------------------------------------------------------------- cross (T25)
CROSS_T = {
    'R3': {'S1': -1 / (D - 1),
           'S2': -(D**3 - 12*D**2 + 44*D - 32) / (4 * (D - 1)),
           'S3': -(D - 4) * (D**5 - 15*D**4 + 158*D**3 - 668*D**2 + 1104*D - 576) / (32 * (D - 1)),
           'S4': -(15*D**3 - 82*D**2 + 128*D - 64) / (4 * (D - 1)**2),
           'S5': -2 * (D - 2) / (D - 1),
           'S6': -(D - 6) * (D - 2) * (D**2 - 6*D + 4) / (4 * (D - 1)),
           'S7': 0, 'S8': 0, 'S9': 0},
    'R2': {'S1': -(3*D**3 + 6*D**2 - 29*D - 28) / (2 * D * (D - 1)**2 * (D + 2)),
           'S2': -(3*D**6 - 31*D**5 + 49*D**4 + 279*D**3 - 512*D**2 - 180*D + 272) / (8 * D * (D - 1)**2 * (D + 2)),
           'S3': -(D - 4) * (D**6 - 7*D**5 - 87*D**4 + 1307*D**3 - 4586*D**2 + 5604*D - 2312) / (64 * (D - 1)**2),
           'S4': -(D**6 + 17*D**5 - 20*D**4 - 234*D**3 + 128*D**2 + 296*D - 32) / (8 * D * (D - 1)**2 * (D + 2)),
           'S5': -(D - 2) * (3*D**3 + 6*D**2 - 29*D - 28) / (D * (D - 1)**2 * (D + 2)),
           'S6': -(D - 2) * (3*D**6 - 31*D**5 + 37*D**4 + 279*D**3 - 348*D**2 - 300*D + 48)
                 / (8 * D * (D - 1)**2 * (D + 2)),
           'S7': (D - 4) * (D + 1) * (D + 6) / (2 * D * (D - 1)**2 * (D + 2)),
           'S8': 0,
           'S9': (D - 4) * (D + 1) * (D + 6) / (2 * (D - 1)**2 * (D + 2))},
}
CROSS_S = {  # explicit shares (units k/H^2 = K R): T19-3 log-part delta; in R3 also T18's hidden normal-part delta
    'R3': {nm: 0 for nm in S_NAMES},
    'R2': {nm: 0 for nm in S_NAMES},
}
CROSS_S['R3']['S3'] = -(D - 2) / (D - 3) + (D**2 - D + 2) / D
CROSS_S['R2']['S3'] = -(D - 2) / (D - 3)
CROSS_QUOTED = {  # T25 corrected outputs (2)-(4): (residue, finite) in units K
    'R3': {'S1': (-sp.Rational(1, 3), gE / 6 + sp.Rational(5, 18)),
           'S2': (-sp.Rational(4, 3), 2 * gE / 3 + sp.Rational(13, 9)),
           'S3': (0, -sp.Rational(5, 3)),
           'S4': (-sp.Rational(8, 3), 4 * gE / 3 - sp.Rational(20, 9)),
           'S5': (-sp.Rational(4, 3), 2 * gE / 3 + sp.Rational(4, 9)),
           'S6': (-sp.Rational(4, 3), 2 * gE / 3 + sp.Rational(16, 9))},
    'R2': {'S1': (-sp.Rational(1, 3), gE / 6 + sp.Rational(65, 432)),
           'S2': (-sp.Rational(4, 3), 2 * gE / 3 + sp.Rational(809, 432)),
           'S3': (0, -sp.Rational(917, 72)),
           'S4': (-sp.Rational(8, 3), 4 * gE / 3 - sp.Rational(697, 216)),
           'S5': (-sp.Rational(4, 3), 2 * gE / 3 - sp.Rational(7, 108)),
           'S6': (-sp.Rational(4, 3), 2 * gE / 3 + sp.Rational(679, 216)),
           'S7': (0, sp.Rational(25, 216)), 'S9': (0, sp.Rational(25, 54))},
}

# ------------------------------------------------------------------------------------- vertices (T10 (2))
VERTICES_CORRECTED = {   # 9-vectors over S1..S9; vertex = i c_j kappa^2 [sum_m V[m] S_m] delta^D, ADDED to -iM~^2
    'c1': [1, D - 2, 0, 0, 2 * (D - 2), 0, 0, 0, 0],      # V[P1] = B (132)
    'c2': [0, 1, 0, 0, 0, D - 2, 0, 0, 0],                # V[P2] = H^2 d^2 (T10-4); printed (133) lacks (D-2) S6
    'c3': [0, 0, 1, 0, 0, 0, 0, 0, 0],                    # V[P3] = B (134)
    'c4': [0, 0, 0, 1, 0, 0, 0, 0, 0],                    # V[P4] = B (136)
}
VERTICES_PRINTED9 = dict(VERTICES_CORRECTED)
VERTICES_PRINTED9['c2'] = [0, 1, 0, 0, 0, 0, 0, 0, 0]     # printed B (133)

# --------------------------------------------------------------------------- local ln(aa') line (corrected)
LN_LOCAL_CORRECTED = {nm: 0 for nm in S_NAMES}             # T13-7b + T15-3: O(D-4); T19: none from the cross part

# ------------------------------------------------------------------------------------ Table X weight (T18-1)
W_CROSS = (D - 2) / (8 * (D - 1))                           # kappa kappa~ / kappa^2

# ---------------------------------------------------------------------------- nonlocal tables (D = 4, x = y/4)
x, lnaa = sp.symbols('x lnaa')
L_ = sp.log(x) / x
W_ = 1 / x
# row keys (prefactor, n_Box, n_Lap); prefactors aa3 = (aa')^3, aa2s = (aa')^2 (a^2+a'^2), aa2 = (aa')^2,
# aa1s = (aa')(a^2+a'^2), aa1 = aa'.  Each row is  prefactor * H^(4-2nB-2nL) Box^nB Lap^nL [coefficient(x)].
ROW_LABEL = {('aa3', 4, 0): "(aa')^3 Box^4/H^4", ('aa3', 3, 0): "(aa')^3 Box^3/H^2", ('aa3', 2, 0): "(aa')^3 Box^2",
             ('aa3', 1, 0): "(aa')^3 H^2 Box", ('aa3', 0, 0): "(aa')^3 H^4",
             ('aa2s', 4, 0): "(aa')^2 s Box^4/H^4", ('aa2s', 3, 0): "(aa')^2 s Box^3/H^2", ('aa2s', 2, 0): "(aa')^2 s Box^2",
             ('aa2s', 1, 0): "(aa')^2 s H^2 Box", ('aa2s', 0, 0): "(aa')^2 s H^4",
             ('aa2', 0, 1): "(aa')^2 H^2 Lap", ('aa2', 1, 1): "(aa')^2 Lap Box", ('aa2', 2, 1): "(aa')^2 Lap Box^2/H^2",
             ('aa1s', 0, 1): "(aa') s H^2 Lap", ('aa1s', 1, 1): "(aa') s Lap Box", ('aa1s', 2, 1): "(aa') s Lap Box^2/H^2",
             ('aa1', 0, 2): "(aa') Lap^2"}
ROW_ORDER = list(ROW_LABEL.keys())

TABLE_VI_CORR = {   # T24 corrected outputs (2), representation R, units kappa^2 H^4/(4pi)^4
    ('aa3', 3, 0): L_ / 3,
    ('aa3', 2, 0): -sp.Rational(28, 3) * L_ - sp.Rational(35, 3) * W_,
    ('aa3', 1, 0): sp.Rational(209, 6) * L_ - sp.Rational(8, 3) * W_,
    ('aa3', 0, 0): -35 * L_ + sp.Rational(107, 2) * W_,
    ('aa2s', 3, 0): -L_ / 6,
    ('aa2s', 2, 0): sp.Rational(17, 12) * L_ - W_ / 6,
    ('aa2s', 1, 0): -sp.Rational(11, 3) * L_ - sp.Rational(23, 12) * W_,
    ('aa2s', 0, 0): 3 * L_ + sp.Rational(9, 2) * W_,
    ('aa2', 0, 1): sp.Rational(16, 3) * L_ + sp.Rational(25, 3) * W_,
    ('aa2', 1, 1): -sp.Rational(10, 3) * L_ + W_ / 3,
    ('aa2', 2, 1): L_ / 3,
    ('aa1s', 0, 1): -sp.Rational(26, 3) * L_ - sp.Rational(55, 3) * W_,
    ('aa1s', 1, 1): sp.Rational(14, 3) * L_ + sp.Rational(49, 6) * W_ + 6 * sp.log(x),
    ('aa1s', 2, 1): -L_ / 6,
    ('aa1', 0, 2): -16 * sp.log(x) - sp.Rational(2, 3) * W_,
}
TABLE_X_CORR = {    # T26 corrected outputs, units kappa kappa~ H^4/(4pi)^4
    'canonical': {('aa3', 3, 0): 2 * L_, ('aa3', 2, 0): 4 * L_ + 2 * W_,
                  ('aa3', 1, 0): -40 * L_ + 8 * W_, ('aa3', 0, 0): 48 * L_ - 24 * W_},
    'R3': {('aa3', 3, 0): 2 * L_, ('aa3', 2, 0): 4 * L_ + 2 * W_, ('aa3', 1, 0): -16 * L_ + 8 * W_,
           ('aa3', 0, 0): 24 * W_**2, ('aa2s', 1, 0): -12 * L_, ('aa2s', 0, 0): 24 * L_ - 12 * W_ - 12 * W_**2},
    'R2': {('aa3', 4, 0): -sp.Rational(5, 36) * L_,
           ('aa3', 3, 0): sp.Rational(9, 2) * L_ - sp.Rational(5, 36) * W_,
           ('aa3', 2, 0): -sp.Rational(113, 6) * L_ + sp.Rational(38, 9) * W_,
           ('aa3', 1, 0): sp.Rational(178, 9) * L_ + sp.Rational(1541, 18) * W_,
           ('aa3', 0, 0): 2 * L_ - 193 * W_ - 18 * W_**2,
           ('aa2s', 4, 0): sp.Rational(5, 72) * L_,
           ('aa2s', 3, 0): -sp.Rational(5, 24) * L_ + sp.Rational(5, 72) * W_,
           ('aa2s', 2, 0): 6 * L_ - sp.Rational(5, 72) * W_,
           ('aa2s', 1, 0): -sp.Rational(265, 18) * L_ + sp.Rational(211, 36) * W_,
           ('aa2s', 0, 0): 6 * L_ - 3 * W_ + 9 * W_**2,
           ('aa2', 2, 1): L_ / 3,
           ('aa2', 1, 1): -7 * L_ + W_ / 3,
           ('aa2', 0, 1): sp.Rational(38, 3) * L_ + 23 * W_,
           ('aa1s', 2, 1): -L_,
           ('aa1s', 1, 1): sp.Rational(20, 3) * L_ - W_,
           ('aa1s', 0, 1): -sp.Rational(28, 3) * L_ + sp.Rational(14, 3) * W_,
           ('aa1', 0, 2): -4 * W_ - sp.Rational(32, 3) * sp.log(x)},
}
Yc = sp.Symbol('Y', positive=True)       # y
CLOSED_KIN = {'pp': 3840 / Yc**4 - 384 / Yc**3, 'ps': -1920 / Yc**4, 'ss': sp.Integer(0)}    # per kappa^2, units N^2
CLOSED_CROSS = {'pp': -1536 * (Yc + 4) / Yc**4, 'ps': sp.Integer(0), 'ss': sp.Integer(0)}   # per kappa kappa~

CORRECTED = {'KIN_T': KIN_T, 'KIN_S': KIN_S, 'CROSS_T': CROSS_T, 'CROSS_S': CROSS_S,
             'VERTICES': VERTICES_CORRECTED, 'LN_LOCAL': LN_LOCAL_CORRECTED, 'W_CROSS': W_CROSS,
             'TABLE_VI': TABLE_VI_CORR, 'TABLE_X': TABLE_X_CORR,
             'CLOSED_KIN': CLOSED_KIN, 'CLOSED_CROSS': CLOSED_CROSS}

if __name__ == '__main__':
    print('T27 corrected inputs (sequential pass)')
    for nm in S_NAMES:
        print('  %-3s %-15s kinetic T=%s ; s=%s' % (nm, S_LABEL[nm], sp.factor(KIN_T[nm]), sp.factor(KIN_S[nm])))
    for rep in ('R3', 'R2'):
        for nm in S_NAMES:
            print('  cross %s %-3s T(w incl.)=%s ; s=%s' % (rep, nm, sp.factor(CROSS_T[rep][nm]),
                                                         sp.factor(CROSS_S[rep][nm])))
    print('  vertices:', VERTICES_CORRECTED)
    print('  Table X weight (kappa^2 units):', W_CROSS, '-> D=4:', W_CROSS.subs(D, 4))
    print('  Table VI rows:', len(TABLE_VI_CORR), '; Table X rows (canonical/R3/R2):',
          [len(TABLE_X_CORR[k]) for k in ('canonical', 'R3', 'R2')])
