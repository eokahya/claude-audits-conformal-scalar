"""
corrected_inputs.py  --  T28 (sequential pass): the CORRECTED inputs of T28, i.e. the corrected outputs of earlier
tasks that enter Paper C (34), (35)-(39), (40)-(43) = (11), the Appendix-A sentence and Tables I-III.
Nothing here is derived in T28; every item is transcribed from the stored corrected outputs of its owner task.
check_09_transcription.py re-reads those stored outputs (read only) and confirms the transcriptions.

Conventions (exact in D unless stated)
  * Rescaled-frame kernel -iM~^2 of phi~ = a^(D/2-1) phi, definition sign (T01 (4)).  Physical frame: M^2 = aa' M~^2
    at D = 4 (T01-2c).
  * Structures acting on delta^D(x-x') (T10 basis), with their Paper C names (inside i kappa^2 a^2 ( ... ) delta^D):
        S1 = a^2 Box^2      <-> C: Box^2               S2 = H^2 a^2 Box  <-> C: H^2 Box
        S3 = H^4 a^2        <-> C: H^4                 S4 = H^2 Lap      <-> C: (H^2/a^2) Lap
        S5 = H a d0 Box     <-> C: (H/a) d0 Box        S6 = H^3 a d0     <-> C: (H^3/a) d0   (absent from C (34))
        S7 = Lap Box, S8 = a^-2 Lap^2, S9 = H a^-1 Lap d0  (not counterterm structures).
  * Paper C / B / T10 convention:  -iM~^2_reg contains  + i kappa^2 sum_j d_j S_j delta^D  with
        d_j = K { G T_j + R s_j },  K = H^(D-4)/(4 pi)^(D/2),  G = Gamma(D/2)/((D-4)(D-3)),
        R = Gamma(D-1)/Gamma(D/2),  Pc = pi cot(pi D/2).
    Every d_j below is stored WITHOUT the factor K.  Paper A's convention is -i kappa^2 sum_j d_j^A S_j (A (123)),
    so A contributes  -d_j^A  to the Paper C coefficient (s_A = -1; T11-5: the sign of the d_i terms of A (123) is the
    definition sign).

Sources (ledger items in brackets)
  A, CC-CC part (T11 corrected outputs (4), (7); code/T11 expected_output/derived.txt, 'd_j, A convention'):
      d_j^A closed forms, booking V5, with the factor 4 of T04-1; no poles.  [T04-1, T07-1/T08, T08-1, T11-3, T11-4]
      Missing from these finite parts: L_hidden in span{V[P2], S3, S4} (values open, G09).
      No H^3 a d0 delta^4 term beyond (D-2) d2 (T11-4), no nonlocal part at D = 4 (T08-1, T12).
  A, 4-point (T03 corrected outputs (2); code/T03 expected_output/derived.txt 'coef_general_D'):
      -iM~^2_4pt = f4(D) i kappa^2 H^D a^2/(4 pi)^(D/2) delta^D,  f4 = -D(D^2-9D+16)/16 * R  ->  2 at D = 4.
      Kept separately (as in A (123) and C (34)), i.e. a finite S3 term with coefficient FOUR_POINT_S3 * R.
  B kinetic (T23 corrected outputs (5), via T27 corrected_inputs.py): T_j and s_j, bookkeeping (L).
  B cross (T25 corrected outputs (3)-(4), via T27 corrected_inputs.py): representations R3 and R2; T_j includes the
      weight w = kappa kappa~/kappa^2 = (D-2)/(8(D-1)) [T18-1], sign + [T20-1].
  Vertices (T10 (2)) [T10-3, T10-4]: V[P1] = S1 + (D-2) S2 + 2(D-2) S5 (= B (132)), V[P2] = S2 + (D-2) S6 = H^2 d^2
      (replaces B (133)), V[P3] = S3, V[P4] = S4; vertices ADDED to -iM~^2 (T10 (1)).
  Finite local terms of C (34) = (43) = (11): the 9/40 (H^3/a) d0 term does not exist [T11-4]; the 4-point constant 2
      is correct [T03-5]; every ln(aa') coefficient is 0 at D = 4 [T13-7b, T15-3, T15 (5), T23-4, T19-2/3, T27 (3)].
  Tables (D = 4, x = y/4, units H^4/(4 pi)^4):
      Table I'  = corrected A Table IV = 0 for x != x' (null combination) [T08-1, T12 (4)]; its multiplier in -iM~^2 would
                  be -4 kappa~^2 [T04-1, T11-5]; moot.
      Table II' = corrected B Table VI, representation R, per kappa^2 (T24 (2)) [T15-4, T16-10..12, T17-1..5, T24-1..6].
      Table III'= corrected B Table X per kappa kappa~ = kappa~~^2 (T26 (2)-(4)): canonical (= R3 as a distribution),
                  R3, R2 [T18-1, T19-4, T20-1..4, T21-1..3, T22-1..3, T26-1..3].
      Weight of Table III' in kappa^2 units: (D-2)/(8(D-1)) -> 1/12 [T18-1, T27-1].
  Closed forms (x != x', D = 4), canonical form  kernel = (aa') H^8 [p^2 Phi_pp + p s Phi_ps + s^2 Phi_ss], p = aa',
      s = a^2 + a'^2, units kappa^2/(4 pi)^4 (kinetic, T24 (1)) and kappa kappa~/(4 pi)^4 (cross, T26 (1)).
Run:  python3 corrected_inputs.py   (< 1 s; prints a summary)
"""
import sympy as sp

D = sp.Symbol('D')
gE = sp.EulerGamma
G = sp.gamma(D / 2) / ((D - 4) * (D - 3))
R = sp.gamma(D - 1) / sp.gamma(D / 2)
Pc = sp.pi * sp.cot(sp.pi * D / 2)
C_A = (D - 1) / (D - 3)
K_SYMBOL = 'K = H^(D-4)/(4 pi)^(D/2)'

S_NAMES = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8', 'S9']
S_LABEL = {'S1': 'a^2 Box^2', 'S2': 'H^2 a^2 Box', 'S3': 'H^4 a^2', 'S4': 'H^2 Lap', 'S5': 'H a d0 Box',
           'S6': 'H^3 a d0', 'S7': 'Lap Box', 'S8': 'a^-2 Lap^2', 'S9': 'H a^-1 Lap d0'}
C_LABEL = {'S1': 'Box^2', 'S2': 'H^2 Box', 'S3': 'H^4', 'S4': '(H^2/a^2) Lap', 'S5': '(H/a) d0 Box',
           'S6': '(H^3/a) d0', 'S7': 'a^-2 Lap Box', 'S8': 'a^-4 Lap^2', 'S9': '(H/a^3) Lap d0'}

# ------------------------------------------------------------------------- Paper A, CC-CC 3-point (T11, booking V5)
_Z4 = D**4 - 23*D**3 + 124*D**2 + 260*D + 208
_Z7 = D**7 - 55*D**6 + 496*D**5 - 1480*D**4 + 3872*D**3 - 2448*D**2 - 6336*D + 4864
_Y4 = D**4 - 5*D**3 - 6*D**2 + 4*D + 8
A_D_A = {   # A convention (-i kappa^2 sum d_j^A S_j), units K, factor 4 of T04-1 included; T11 corrected outputs (4)
    'S1': sp.Integer(0),
    'S2': _Z4 * sp.gamma(D / 2) / (128 * (D - 3) * (D - 1)**2 * (D + 1)),
    'S3': _Z7 * sp.gamma(D / 2) / (1024 * (D - 3) * (D - 1)**2 * (D + 1)),
    'S4': 3 * _Y4 * sp.gamma(D / 2) / (16 * (D - 3) * (D - 1)**3 * (D + 1)),
    'S5': sp.Integer(0),
    'S6': (D - 2) * _Z4 * sp.gamma(D / 2) / (128 * (D - 3) * (D - 1)**2 * (D + 1)),
    'S7': sp.Integer(0), 'S8': sp.Integer(0), 'S9': sp.Integer(0)}
A_SIGN_TO_C = -1                      # A's d_j enter the Paper C coefficient with -1 (T11-5)
A_QUOTED_D4 = {'S2': sp.Rational(7, 20), 'S3': sp.Rational(47, 20), 'S4': -sp.Rational(17, 90),
               'S6': sp.Rational(7, 10)}      # T11 (4), A convention, units 1/(16 pi^2), booking V5
A_BOOKING_V5B_D4 = {'S2': -sp.Rational(77, 180), 'S3': -sp.Rational(337, 180), 'S4': sp.Rational(43, 90)}  # T11 (4), C conv.
A_L_HIDDEN = 'span{V[P2] = S2 + (D-2) S6, S3, S4}, finite, values open (G09); absorbed by Delta c2, Delta c3, Delta c4'

# -------------------------------------------------------------------------------------- Paper A, 4-point (T03)
FOUR_POINT_S3 = -D * (D**2 - 9*D + 16) / 16      # times R: coefficient of i kappa^2 K S3; -> 2 at D = 4 (T03 (2))

# ---------------------------------------------------------------------------- Paper B kinetic (T23, via T27)
_T2K = (D**4 - 5*D**3 + 4*D - 24) / (4 * (D - 2) * (D - 1))
KIN_T = {'S1': sp.Integer(0), 'S2': _T2K,
         'S3': (2*D**6 - 33*D**5 + 133*D**4 - 174*D**3 - 20*D**2 + 200*D - 96) / (8 * (D - 2) * (D - 1)),
         'S4': -(D**4 - 9*D**3 + 12*D**2 - 16) / (4 * (D - 2) * (D - 1)),
         'S5': sp.Integer(0), 'S6': (D - 2) * _T2K, 'S7': sp.Integer(0), 'S8': sp.Integer(0), 'S9': sp.Integer(0)}
_s2K = D * (D - 1) / 4 * Pc - D * (D - 4) / (2 * (D - 2) * (D - 3))
KIN_S = {'S1': sp.Integer(0), 'S2': _s2K,
         'S3': D * (D - 2) / 2 * (C_A * Pc + 2 / (D - 3)**2) - (D - 1) * (D - 4) * (D + 1) / (4 * (D - 3)),
         'S4': -D * Pc + (D**2 - 4*D + 1) / ((D - 2) * (D - 3)),
         'S5': sp.Integer(0), 'S6': (D - 2) * _s2K, 'S7': sp.Integer(0), 'S8': sp.Integer(0), 'S9': sp.Integer(0)}

# ------------------------------------------------------------------------------ Paper B cross (T25, via T27)
CROSS_T = {
    'R3': {'S1': -1 / (D - 1),
           'S2': -(D**3 - 12*D**2 + 44*D - 32) / (4 * (D - 1)),
           'S3': -(D - 4) * (D**5 - 15*D**4 + 158*D**3 - 668*D**2 + 1104*D - 576) / (32 * (D - 1)),
           'S4': -(15*D**3 - 82*D**2 + 128*D - 64) / (4 * (D - 1)**2),
           'S5': -2 * (D - 2) / (D - 1),
           'S6': -(D - 6) * (D - 2) * (D**2 - 6*D + 4) / (4 * (D - 1)),
           'S7': sp.Integer(0), 'S8': sp.Integer(0), 'S9': sp.Integer(0)},
    'R2': {'S1': -(3*D**3 + 6*D**2 - 29*D - 28) / (2 * D * (D - 1)**2 * (D + 2)),
           'S2': -(3*D**6 - 31*D**5 + 49*D**4 + 279*D**3 - 512*D**2 - 180*D + 272) / (8 * D * (D - 1)**2 * (D + 2)),
           'S3': -(D - 4) * (D**6 - 7*D**5 - 87*D**4 + 1307*D**3 - 4586*D**2 + 5604*D - 2312) / (64 * (D - 1)**2),
           'S4': -(D**6 + 17*D**5 - 20*D**4 - 234*D**3 + 128*D**2 + 296*D - 32) / (8 * D * (D - 1)**2 * (D + 2)),
           'S5': -(D - 2) * (3*D**3 + 6*D**2 - 29*D - 28) / (D * (D - 1)**2 * (D + 2)),
           'S6': -(D - 2) * (3*D**6 - 31*D**5 + 37*D**4 + 279*D**3 - 348*D**2 - 300*D + 48)
                 / (8 * D * (D - 1)**2 * (D + 2)),
           'S7': (D - 4) * (D + 1) * (D + 6) / (2 * D * (D - 1)**2 * (D + 2)),
           'S8': sp.Integer(0),
           'S9': (D - 4) * (D + 1) * (D + 6) / (2 * (D - 1)**2 * (D + 2))},
}
CROSS_S = {rep: {nm: sp.Integer(0) for nm in S_NAMES} for rep in ('R3', 'R2')}
CROSS_S['R3']['S3'] = -(D - 2) / (D - 3) + (D**2 - D + 2) / D      # T19-3 log-part delta + T18 hidden normal-part delta
CROSS_S['R2']['S3'] = -(D - 2) / (D - 3)                            # T19-3 only (T18's delta sits in R2's Table X)

# ------------------------------------------------------------------------------------- vertices (T10 (2))
VERTICES_CORRECTED = {   # 9-vectors over S1..S9; vertex = i c_k kappa^2 [sum_m V[m] S_m] delta^D, ADDED to -iM~^2
    'c1': [1, D - 2, 0, 0, 2 * (D - 2), 0, 0, 0, 0],      # V[P1] = B (132)
    'c2': [0, 1, 0, 0, 0, D - 2, 0, 0, 0],                # V[P2] = H^2 d^2 (T10-4)
    'c3': [0, 0, 1, 0, 0, 0, 0, 0, 0],                    # V[P3] = B (134)
    'c4': [0, 0, 0, 1, 0, 0, 0, 0, 0],                    # V[P4] = B (136)
}
VERTICES_PRINTED = dict(VERTICES_CORRECTED)
VERTICES_PRINTED['c2'] = [0, 1, 0, 0, 0, 0, 0, 0, 0]      # printed B (133), implicitly used by C (40)-(43)

# ------------------------------------------------------------- finite local terms of C (34) = (43) = (11), corrected
# coefficients inside  i kappa^2 (4 pi)^-2 a^2 [ ... ] delta^4  (L = ln(aa'))
FINITE_LOCAL_CORRECTED = {'H2Box_L': 0, 'H3d0': 0, 'H3d0_L': 0, 'H4': 2, 'H4_L': 0, 'H2Lap_L': 0}
FINITE_LOCAL_SOURCES = {'H2Box_L': 'T13-7b, T15-3, T23-4 (kinetic O(D-4)); T19 (cross: none)',
                        'H3d0': 'T11-4 (no counterterm-independent H^3 a d0 term; T04-1 factor moot)',
                        'H3d0_L': 'T13-7b, T15-3, T23-4', 'H4': 'T03-5 (4-point constant correct; c3 form)',
                        'H4_L': 'T15-3 (printed -6 L H^4 spurious)', 'H2Lap_L': 'T13-7b, T15-3, T23-4'}

# ------------------------------------------------------------------------------------ table normalizations
KT_OVER_KAPPA = (D - 2) / (8 * (D - 1))
W_TABLE_I = -4 * KT_OVER_KAPPA**2        # multiplier of A Table IV entries in -iM~^2, kappa^2 units (T04-1, T11-5)
W_TABLE_II = sp.Integer(1)               # B Table VI, header kappa^2 (T16-6, T24)
W_TABLE_III = KT_OVER_KAPPA              # kappa kappa~ / kappa^2 (T18-1); header kappa~~^2 of C v3 is correct

# ---------------------------------------------------------------------------- nonlocal tables (D = 4, x = y/4)
x = sp.Symbol('x', positive=True)
L_ = sp.log(x) / x
W_ = 1 / x
ROW_LABEL = {('aa3', 4, 0): "(aa')^3 Box^4/H^4", ('aa3', 3, 0): "(aa')^3 Box^3/H^2", ('aa3', 2, 0): "(aa')^3 Box^2",
             ('aa3', 1, 0): "(aa')^3 H^2 Box", ('aa3', 0, 0): "(aa')^3 H^4",
             ('aa2s', 4, 0): "(aa')^2 s Box^4/H^4", ('aa2s', 3, 0): "(aa')^2 s Box^3/H^2",
             ('aa2s', 2, 0): "(aa')^2 s Box^2", ('aa2s', 1, 0): "(aa')^2 s H^2 Box", ('aa2s', 0, 0): "(aa')^2 s H^4",
             ('aa2', 0, 1): "(aa')^2 H^2 Lap", ('aa2', 1, 1): "(aa')^2 Lap Box", ('aa2', 2, 1): "(aa')^2 Lap Box^2/H^2",
             ('aa1s', 0, 1): "(aa') s H^2 Lap", ('aa1s', 1, 1): "(aa') s Lap Box",
             ('aa1s', 2, 1): "(aa') s Lap Box^2/H^2", ('aa1', 0, 2): "(aa') Lap^2"}
ROW_ORDER = list(ROW_LABEL.keys())
# the 13/14 printed rows of C Tables I-III, in printed order, as keys of ROW_LABEL
C_ROWS13 = [('aa3', 3, 0), ('aa3', 2, 0), ('aa3', 1, 0), ('aa3', 0, 0), ('aa2s', 3, 0), ('aa2s', 2, 0), ('aa2s', 1, 0),
            ('aa2s', 0, 0), ('aa2', 0, 1), ('aa2', 1, 1), ('aa1s', 0, 1), ('aa1s', 1, 1), ('aa1', 0, 2)]
C_ROWS14 = C_ROWS13[:10] + [('aa2', 2, 1)] + C_ROWS13[10:]

TABLE_I_CORR = {}                        # identically zero for x != x' (T08-1, T12 (4)); see TABLE_I_NOTE
TABLE_I_NOTE = ('corrected A Table IV = C Table I is a representation of the zero kernel at D = 4 (T12 (4)); T12\'s '
                'booking-V5 rows are individually nonzero but must not be used individually or truncated (T12 (8)); '
                'its distributional content L_hidden is local, finite and of counterterm form (T11 (6))')
TABLE_II_CORR = {   # T24 corrected outputs (2), representation R, units kappa^2 H^4/(4pi)^4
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
TABLE_III_CORR = {  # T26 corrected outputs, units kappa kappa~ H^4/(4pi)^4 (= kappa~~^2 H^4/(4pi)^4)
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
TABLE_PAIRING = {'Table I\'': 'A local part (booking V5 + L_hidden)',
                 'Table II\'': 'T23 kinetic local part (bookkeeping (L))',
                 'Table III\' canonical / R3': 'T25 cross local part R3 (pure counterterm form)',
                 'Table III\' R2': 'T25 cross local part R2 (with finite S7, S9 terms)'}

# ---------------------------------------------------------------------------- closed forms (x != x', D = 4)
Yc = sp.Symbol('Y', positive=True)       # y
CLOSED_KIN = {'pp': 3840 / Yc**4 - 384 / Yc**3, 'ps': -1920 / Yc**4, 'ss': sp.Integer(0)}    # per kappa^2
CLOSED_CROSS = {'pp': -1536 * (Yc + 4) / Yc**4, 'ps': sp.Integer(0), 'ss': sp.Integer(0)}   # per kappa kappa~
CLOSED_A = {'pp': sp.Integer(0), 'ps': sp.Integer(0), 'ss': sp.Integer(0)}                  # T08-1, T12

CORRECTED = {'A_D_A': A_D_A, 'A_SIGN_TO_C': A_SIGN_TO_C, 'FOUR_POINT_S3': FOUR_POINT_S3,
             'KIN_T': KIN_T, 'KIN_S': KIN_S, 'CROSS_T': CROSS_T, 'CROSS_S': CROSS_S,
             'VERTICES': VERTICES_CORRECTED, 'FINITE_LOCAL': FINITE_LOCAL_CORRECTED,
             'W_TABLE_I': W_TABLE_I, 'W_TABLE_II': W_TABLE_II, 'W_TABLE_III': W_TABLE_III,
             'TABLE_I': TABLE_I_CORR, 'TABLE_II': TABLE_II_CORR, 'TABLE_III': TABLE_III_CORR,
             'CLOSED_KIN': CLOSED_KIN, 'CLOSED_CROSS': CLOSED_CROSS, 'CLOSED_A': CLOSED_A}

if __name__ == '__main__':
    print('T28 corrected inputs (sequential pass); every d_j in units', K_SYMBOL)
    for nm in S_NAMES:
        print('  %-3s %-14s A (A conv.) %s' % (nm, S_LABEL[nm], sp.factor(A_D_A[nm])))
    for nm in S_NAMES:
        print('  %-3s kinetic T = %s ; s = %s' % (nm, sp.factor(KIN_T[nm]), sp.factor(KIN_S[nm])))
    for rep in ('R3', 'R2'):
        for nm in S_NAMES:
            print('  cross %s %-3s T(w incl.) = %s ; s = %s' % (rep, nm, sp.factor(CROSS_T[rep][nm]),
                                                            sp.factor(CROSS_S[rep][nm])))
    print('  4-point S3 coefficient (times R):', sp.factor(FOUR_POINT_S3), '-> R*f at D=4:',
          sp.nsimplify((FOUR_POINT_S3 * R).subs(D, 4)))
    print('  table weights (kappa^2 units): I', sp.factor(W_TABLE_I), '; II', W_TABLE_II, '; III', sp.factor(W_TABLE_III))
    print('  rows: Table I\' = 0 ; Table II\'', len(TABLE_II_CORR), '; Table III\' (canonical/R3/R2)',
          [len(TABLE_III_CORR[k]) for k in ('canonical', 'R3', 'R2')])
