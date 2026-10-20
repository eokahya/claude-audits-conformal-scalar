"""
g05_sources.py -- every local (delta-function) source of the one-loop rescaled-frame self-mass, PRINTED and
CORRECTED, as coefficient vectors over S1..S9 (and ln(aa') x S_j).

Convention (Paper B/C sign):  -i M~^2  contains  + i kappa^2 sum_j d_j S_j delta^D  and, for the logarithms,
+ i kappa^2 sum_j l_j ln(aa') S_j delta^4 in the symmetric convention (ln(aa') O delta acts as ln a O g + O(ln a g)).
d_j and l_j are given in units of K = H^(D-4)/(4 pi)^(D/2)  (K -> 1/(16 pi^2) at D = 4).
Helpers: G = Gamma(D/2)/((D-4)(D-3)), R = Gamma(D-1)/Gamma(D/2) (so k' = K R, k = H^2 K R), w = kappa~/kappa
= (D-2)/(8(D-1)), Pc = pi cot(pi D/2), C_A = (D-1)/(D-3), C_C = 2(D-2)/(D-3).

PRINTED values: transcribed for G05 from 150-dpi renders of arXiv:1409.7753v2 (A), 1704.05880v3 (B),
1708.01831v3 (C) and the Erratum PRD 98 029903 (E); page numbers are the PDF pages.  Compared once (in scratch,
not part of the deliverable) with the transcriptions in code/T11, T23, T25, T27, T28 printed_inputs.py: agree.
CORRECTED values: the ledger's corrected outputs (sequential.json, 'outputs'), with the task named at each entry;
the cross totals are copied from code/T27/corrected_inputs.py (which T27 checked against T25's stored output).
"""
import sympy as sp
from g05lib import D, Pc, gE, Gm as G, Rr as R, W as w, CA, CC, S_NAMES

R4 = sp.Integer(2)       # R at D = 4


def V(**kw):
    v = {nm: sp.Integer(0) for nm in S_NAMES}
    for k_, x in kw.items():
        v[k_] = sp.sympify(x)
    return v


# =========================================================================================== PRINTED
P = {}          # name -> dict(d=vector (exact in D, or D=4 numbers), l=log vector at D=4, note=..., exactD=bool)

# --- Paper A -------------------------------------------------------------------------------------------
# A (59), p. 8: -iM^2_4pt = 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4  (D = 4 value only)
P['A4pt (59)'] = dict(d=V(S3=2), l=V(), exactD=False, src='A (59) p.8')

# A Tables I-III, p. 14-15, caption 'multiplied by i kappa~^2 H^(D-4)/(4pi)^(D/2) Gamma(D/2)/((D-4)(D-3))'
A_rows_printed = {
    'alpha': V(S1=-(D + 2) * (D + 4) / (2 * (D - 2)**2 * (D + 1)),
               S2=(D - 4) * (D + 2) * (D + 4) / (4 * (D - 2) * (D + 1)),
               S3=D**2 * (D + 2) * (D + 4) / (32 * (D - 2) * (D + 1)),
               S4=-D * (D + 2) * (D + 4) / (2 * (D - 2) * (D + 1)),
               S5=-(D + 2) * (D + 4) / ((D - 2) * (D + 1)),
               S6=(D - 2) * (D + 2) * (D + 4) / (4 * (D + 1))),
    'beta1': V(S2=(D - 1) * (D + 2) * (D + 4) / (2 * (D - 2) * (D + 1)),
               S3=(D - 1) * D * (D + 2) * (D + 4) / (8 * (D + 1)),
               S6=(D - 1) * (D + 2) * (D + 4) / (2 * (D + 1))),
    'beta2': V(S2=-(D + 2) * (D + 4) / (2 * (D + 1)),
               S3=-(D + 2) * (D + 4) * (D**2 - 2 * D - 4) / (8 * (D + 1)),
               S6=-(D - 2) * (D + 2) * (D + 4) / (2 * (D + 1))),
    'gamma1': V(S1=(D - 20) * (D + 2) / (2 * (D - 2)**2 * (D + 1)),
                S2=(D**5 - 37 * D**4 + 116 * D**3 - 172 * D**2 - 496 * D + 576) / (8 * (D - 2)**2 * (D + 1)),
                S3=D * (D**5 - 35 * D**4 + 67 * D**3 - 2 * D**2 - 264 * D - 64) / (32 * (D - 2) * (D + 1)),
                S4=(D - 20) * D * (D + 2) / (2 * (D - 2) * (D + 1)),
                S5=(D - 20) * (D + 2) / ((D - 2) * (D + 1)),
                S6=(D**5 - 37 * D**4 + 112 * D**3 - 92 * D**2 - 480 * D + 256) / (8 * (D - 2) * (D + 1))),
    'gamma2': V(S1=12 * (D + 2) / ((D - 2)**2 * (D + 1)),
                S2=(D**4 + 12 * D**3 - 5 * D**2 - 40 * D - 184) / ((D - 2)**2 * (D + 1)),
                S3=(2 * D**6 + 35 * D**5 - 108 * D**4 - 144 * D**3 + 384 * D + 704) / (8 * (D - 2)**2 * (D + 1)),
                S4=12 * (D**3 + 8) / ((D - 2)**2 * (D + 1)),
                S5=24 * (D + 2) / ((D - 2) * (D + 1)),
                S6=(D**4 + 12 * D**3 - 5 * D**2 - 64 * D - 232) / ((D - 2) * (D + 1))),
    'eps1': V(S4=(D**4 + 12 * D**3 - 24 * D**2 - 20 * D + 16) / ((D - 2) * (D**2 - 1))),
    'eps2': V(S4=-(13 * D**2 + 6 * D - 16) / (D**2 - 1)),
    'eps3': V(S4=2 * (D - 2) * (D + 2) * (D + 4) / (D**2 - 1)),
}
A_tot_printed = V(S1=0, S2=(D - 4) * (D**4 - 23 * D**3 + 124 * D**2 + 260 * D + 208) / (8 * (D - 2)**2 * (D + 1)),
                  S3=(D**7 - 29 * D**6 + 282 * D**5 - 540 * D**4 - 856 * D**3 + 224 * D**2 + 1664 * D + 3328)
                  / (32 * (D - 2)**2 * (D + 1)),
                  S4=(3 * D**5 - 3 * D**4 - 34 * D**3 + 96 * D**2 + 112 * D - 192) / ((D - 2)**2 * (D**2 - 1)),
                  S5=0, S6=(D - 4) * (D**4 - 23 * D**3 + 124 * D**2 + 356 * D + 400) / (8 * (D - 2) * (D + 1)))
# Two sign readings of A's local terms in the B/C convention:
#  'caption' : every entry with the caption's +i kappa~^2 U  ->  d_j = + w^2 G T_j
#  'A(123)'  : as A (123)/(124)-(127) and C (34) use them: d1..d4 with -i kappa^2 (-> -w^2 G T_j),
#              the S6 column as the separate '+9 i kappa^2/40' term (-> + w^2 G T_6)
P['A3pt Tables I-III [caption sign]'] = dict(d={nm: w**2 * G * A_tot_printed[nm] for nm in S_NAMES}, l=V(),
                                             exactD=True, src='A Tables I-III p.14-15')
P['A3pt Tables I-III [A(123)/C(34) signs]'] = dict(
    d={nm: (w**2 * G * A_tot_printed[nm] if nm == 'S6' else -w**2 * G * A_tot_printed[nm]) for nm in S_NAMES},
    l=V(), exactD=True, src='A (123)-(127) p.17, C (34) p.5')

# --- Paper B, kinetic ------------------------------------------------------------------------------
# B (57), p. 8 (units i kappa^2 k' = i kappa^2 K R); a^{D/2}, a^{D/2-1} read as a^2, a (literal reading: see collect)
P['B K4pt (57)'] = dict(d=V(S2=R * D * (D - 5) / 4 * Pc, S6=R * ((D - 2) * Pc - sp.Rational(1, 2)),
                            S4=-R * D * (D - 5) / 4 * Pc),
                        l=V(S2=-R4 / 4, S6=-R4 / 2, S4=-R4 / 2), exactD=True, src='B (57) p.8')
# B (67), p. 9: -i kappa^2 k' {[Pc C_A + 2] S2 + [Pc C_A (D-2) + 4] S6 - [Pc C_A (D-2)(3D-8)/4 + 4] S3 - [Pc C_A + 5/2] S4}
P['B K3loc (64)-(67)'] = dict(d=V(S2=-R * (CA * Pc + 2), S6=-R * (CA * (D - 2) * Pc + 4),
                                  S3=R * (CA * (D - 2) * (3 * D - 8) / 4 * Pc + 4), S4=R * (CA * Pc + sp.Rational(5, 2))),
                              l=V(), exactD=True, src='B (64)-(67) p.9')
# B (72), p. 10, local part: i kappa^2 (H^2/8 pi^2) ln(aa') [3 a^2 Box + 6 H a d0 - 6 H^2 a^2 - Lap] i delta^4 / i
P['B K3log (72)'] = dict(d=V(), l=V(S2=3 * R4, S6=6 * R4, S3=-6 * R4, S4=-1 * R4), exactD=False, src='B (72) p.10')
# B Tables III-V, p. 21-22, header i kappa^2 U  (U = i K G)
BK_rows_printed = {
    'alpha': V(S1=-D / (D**2 - 3 * D + 2), S2=D * (D - 4) / (2 * (D - 1)), S3=-D**3 * (D - 2) / (16 * (D - 1)),
               S4=D / (D - 1), S5=-2 * D / (D - 1), S6=-D * (D - 2) / (D - 1)),      # S6 only in (151)
    'beta2': V(S1=D / (D**2 - 3 * D + 2), S2=(D**5 - 6 * D**4 + 5 * D**3 + 34 * D**2 - 12 * D + 8) / (4 * (D - 2) * (D - 1)**2),
               S3=(D**6 - 9 * D**5 + 16 * D**4 + 36 * D**3 - 72 * D**2 + 16 * D + 32) / (16 * (D**2 - 3 * D + 2)),
               S4=D * (D**2 - 2 * D + 4) / (D**2 - 3 * D + 2), S5=2 * D / (D - 1)),
    'gamma1': V(S2=(D**3 + 4 * D - 8) / (4 * (D - 2) * (D - 1)),
                S3=(15 * D**5 - 104 * D**4 + 284 * D**3 - 320 * D**2 - 32 * D + 160) / (16 * (D - 1))),
    'gamma2': V(S2=-1, S3=(-4 * D**4 + 22 * D**3 - 11 * D**2 - 90 * D + 108) / 4),
    'delta': V(S4=D * (D**2 - 2 * D - 4) / (4 * (D**2 - 3 * D + 2)), S7=-D / (D**2 - 3 * D + 2), S9=D**2 / (D**2 - 3 * D + 2)),
    'eps1': V(S4=-4 * (D**2 - 7 * D + 4) / (4 * (D - 1)), S7=D / (D**2 - 3 * D + 2), S9=-D**2 / (D**2 - 3 * D + 2)),
    'eps2': V(S4=-D / (D - 1)),
}
BK_tot_printed = V(S1=0, S2=(D**5 - 3 * D**4 - 14 * D**3 + 82 * D**2 - 60 * D + 24) / (4 * (D - 2) * (D - 1)**2),
                   S3=(-15 * D**6 + 130 * D**5 - 406 * D**4 + 434 * D**3 + 372 * D**2 - 1112 * D + 608) / (8 * (D**2 - 3 * D + 2)),
                   S4=-D * (D**3 - 14 * D**2 + 28 * D - 20) / (4 * (D**2 - 3 * D + 2)), S5=0, S7=0, S9=0)
P['B Ktab Tables III-V'] = dict(d={nm: G * BK_tot_printed[nm] for nm in S_NAMES}, l=V(), exactD=True,
                                src='B Tables III-V p.21-22 (no S6 column)')
P['B Ktab (151) alpha S6'] = dict(d=V(S6=G * (-D * (D - 2) / (D - 1))), l=V(), exactD=True, src='B (151) p.21')

# --- Paper B, cross: Tables VII-IX, p. 25, header i kappa~^2 U; (158) p. 24 ----------------------------
BX_rows_printed = {
    'beta1': V(S2=-32 / (D - 2), S3=-8 * D * (D - 1)),
    'beta2': V(S1=-8 / (D - 2), S2=-(2 * D**3 - 6 * D**2 - 36 * D + 96) / (D - 2),
               S3=-(D**5 - 6 * D**4 + 2 * D**3 + 16 * D**2 + 8 * D) / (2 * (D - 2)),
               S4=-(8 * D * (D - 2) + 32) / (D - 2), S5=-16),
    'gamma1': V(S2=-4 * (D**2 + 3 * D + 1) / (D - 2), S3=-(D**4 + 6 * D**3 - 58 * D**2 - 173 * D + 344)),
    'gamma2': V(S2=2 * (D**2 + 4 * D + 2) / (D - 2), S3=(D**5 - 4 * D**4 + 10 * D**3 - 254 * D**2 + 764 * D - 616) / (2 * (D - 2))),
    'gamma3': V(S2=4 * (D**2 + 4 * D - 10) / (D - 2), S3=(D**5 + 24 * D**4 - 253 * D**3 + 752 * D**2 - 852 * D + 324) / (D - 2)),
    'eps1': V(S4=-4 * (D - 6)),
    'eps2': V(S4=-2 * D * (D - 8) / (D - 1)),
    'eps3': V(S4=-4 * (D**3 - 3 * D**2 + 22 * D - 16) / ((D - 3) * (D - 1))),
}
BX_tot_printed = V(S1=-8 / (D - 2), S2=(2 * D**3 - 8 * D**2 - 48 * D + 168) / (D - 2),
                   S3=(20 * D**4 - 187 * D**3 + 696 * D**2 - 1180 * D + 704) / (D - 2),
                   S4=-(D - 2) * (9 * D**4 - 71 * D**3 + 256 * D**2 - 400 * D + 184) / (2 * (D - 3) * (D - 1)), S5=-16)
P['B Xtab Tables VII-IX'] = dict(d={nm: w**2 * G * BX_tot_printed[nm] for nm in S_NAMES}, l=V(), exactD=True,
                                 src='B Tables VII-IX p.25 (no S6 column)')
# (158) beta1 brace in table units: Gamma(D/2-1) = 2 Gamma(D/2)/(D-2):  S2 -32(D-1)/(D-2), S3 -8D(D-1), S6 -32(D-1)
BX_158 = V(S2=-32 * (D - 1) / (D - 2), S3=-8 * D * (D - 1), S6=-32 * (D - 1))
P['B Xtab (158) beta1 S6'] = dict(d=V(S6=w**2 * G * BX_158['S6']), l=V(), exactD=True, src='B (158) p.24')

# --- Paper B, final regulated results: (152)/(159)/(165) with (153)-(157), (160)-(164), (166)-(170) --------
B_d_first = {   # first (exact-D) forms of (166)-(170), p. 28
    'S1': G * (-(D - 2) / (8 * (D - 1)**2)),
    'S2': G * (D**6 - D**5 + 28 * D**4 + 56 * D**3 + 60 * D**2 + 288 * D - 144) / (32 * (D - 2) * (D - 1)**3)
    + R * (-2 + (D * (D - 5) / 4 - CA) * Pc),
    'S3': -G * (100 * D**7 - 853 * D**6 + 2230 * D**5 + 1040 * D**4 - 17136 * D**3 + 35824 * D**2 - 31648 * D + 10496)
    / (64 * (D - 2) * (D - 1)**2) + R * (-sp.Rational(9, 2) + sp.Rational(1, 4) * (D - 2) * (3 * D - 8) * CA * Pc),
    'S4': G * (-9 * D**8 + 143 * D**7 - 1040 * D**6 + 4408 * D**5 - 11464 * D**4 + 19056 * D**3 - 19776 * D**2
               + 11648 * D - 2944) / (128 * (D - 2) * (D - 1)**2) + R * (sp.Rational(5, 2) - (D * (D - 5) / 4 - CA) * Pc),
    'S5': G * (-(D - 2)**2 / (4 * (D - 1)**2)),
}
B_d_second = {  # second (expanded) forms, p. 28
    'S1': -(D - 2)**2 / (16 * (D - 4) * (D - 3) * (D - 1)**2) + gE / 72,
    'S2': (D**6 - D**5 + 28 * D**4 + 56 * D**3 + 60 * D**2 + 288 * D - 144) / (64 * (D - 4) * (D - 3) * (D - 1)**3)
    - 4 + sp.Rational(823, 72) * gE,
    'S3': -(100 * D**7 - 853 * D**6 + 2230 * D**5 + 1040 * D**4 - 17136 * D**3 + 35824 * D**2 - 31648 * D + 10496)
    / (128 * (D - 4) * (D - 3) * (D - 1)**2) - 9 + sp.Rational(1159, 36) * gE,
    'S4': (-9 * D**8 + 143 * D**7 - 1040 * D**6 + 4408 * D**5 - 11464 * D**4 + 19056 * D**3 - 19776 * D**2 + 11648 * D
           - 2944) / (256 * (D - 4) * (D - 3) * (D - 1)**2) + 5 - sp.Rational(2285, 108) * gE,
    'S5': -(D - 2)**3 / (8 * (D - 4) * (D - 3) * (D - 1)**2) + gE / 18,
}
B_ln_line = V(S2=sp.Rational(11, 4), S6=sp.Rational(11, 2), S3=-6, S4=-sp.Rational(3, 2))   # (152), (165), (174)
P['B final (165) first forms'] = dict(d=V(**B_d_first), l=B_ln_line, exactD=True, src='B (165)-(170) p.27-28')
P['B final (165) second forms'] = dict(d=V(**B_d_second), l=B_ln_line, exactD=True, src='B (166)-(170) p.28')
# kinetic and cross parts separately (first forms)
B_kin_first = {
    'S2': G * (D**5 + 3 * D**4 - 14 * D**3 + 82 * D**2 - 60 * D + 24) / (4 * (D - 2) * (D - 1)**3)
    + R * (-2 + (D * (D - 5) / 4 - CA) * Pc),
    'S3': G * (-15 * D**6 + 130 * D**5 - 406 * D**4 + 434 * D**3 + 372 * D**2 - 1112 * D + 608) / (8 * (D - 2) * (D - 1))
    + R * (-sp.Rational(9, 2) + sp.Rational(1, 4) * (D - 2) * (3 * D - 8) * CA * Pc),
    'S4': G * (-D * (D**3 - 14 * D**2 + 28 * D - 20) / (4 * (D - 2) * (D - 1)))
    + R * (sp.Rational(5, 2) - (D * (D - 5) / 4 - CA) * Pc),
}
P['B kinetic (152)-(157)'] = dict(d=V(**B_kin_first), l=B_ln_line, exactD=True, src='B (152)-(157) p.23-24')
B_cross_first = {
    'S1': G * (-(D - 2) / (8 * (D - 1)**2)),
    'S2': G * (D - 2) * (D**3 - 4 * D**2 - 24 * D + 84) / (32 * (D - 1)**2),
    'S3': G * (D - 2) * (20 * D**4 - 187 * D**3 + 696 * D**2 - 1180 * D + 704) / (64 * (D - 1)**2),
    'S4': G * (-(D - 2)**3 * (9 * D**4 - 71 * D**3 + 256 * D**2 - 400 * D + 184) / (128 * (D - 1)**2)),
    'S5': G * (-(D - 2)**2 / (4 * (D - 1)**2)),
}
P['B cross (159)-(164)'] = dict(d=V(**B_cross_first), l=V(), exactD=True, src='B (159)-(164) p.26-27')

# --- Paper C (34)-(39) = Erratum (1)-(5), p. 5-6 -----------------------------------------------------
C_d = {
    'S1': -(D - 2) / (2 * (D - 4) * (D - 3) * (D - 1)) + gE / 6,
    'S2': (8 * D**8 - 127 * D**7 + 782 * D**6 - 2465 * D**5 + 4386 * D**4 - 4536 * D**3 + 2848 * D**2 - 1016 * D + 192)
    / (16 * (D - 4) * (D - 3) * (D - 1)**3) - sp.Rational(327, 80) - sp.Rational(98, 9) * gE,
    'S3': (45 * D**6 - 650 * D**5 + 3435 * D**4 - 8520 * D**3 + 10114 * D**2 - 4456 * D - 178)
    / (160 * (D - 4) * (D - 3) * (D - 1)) - sp.Rational(33421, 3600) + sp.Rational(2163, 80) * gE,
    'S4': -(36 * D**7 - 459 * D**6 + 2070 * D**5 - 7695 * D**4 + 14290 * D**3 + 316 * D**2 - 20804 * D + 7440)
    / (72 * (D - 4) * (D - 3) * (D - 1)**2) + sp.Rational(2759, 540) - sp.Rational(2327, 9) * gE,
    'S5': -(D - 2)**2 / ((D - 4) * (D - 3) * (D - 1)) + 2 * gE / 3,
}
P['C final (34)'] = dict(d=V(**C_d), l=B_ln_line, exactD=True, src='C (34)-(39) p.5-6 = E (1)-(5)',
                         finite_extra=V(S6=sp.Rational(9, 40), S3=2))

# =========================================================================================== CORRECTED
C = {}
# T03 (2): -iM~^2_4pt = -D(D^2-9D+16)/16 Gamma(D-1)/Gamma(D/2) i kappa^2 H^D a^2/(4pi)^(D/2) delta^D
C['A4pt (T03)'] = dict(d=V(S3=-D * (D**2 - 9 * D + 16) / 16 * R), l=V(), exactD=True, src='T03 (2)')
# T11 (2)-(3): corrected rows/Totals; multiplier -4 kappa~^2 U (T04-1, T11-5) -> d_j = -4 w^2 G T_j
G1 = D**7 - 49 * D**6 + 164 * D**5 + 908 * D**4 - 5632 * D**3 + 7424 * D**2 + 3904 * D - 7680
G2 = D**7 - 57 * D**6 + 506 * D**5 - 2146 * D**4 + 4576 * D**3 - 1864 * D**2 - 5712 * D + 4480
A_rows_corr = {k_: dict(v) for k_, v in A_rows_printed.items()}
A_rows_corr['alpha']['S3'] = -D**2 * (D + 2) * (D + 4) / (32 * (D + 1))
A_rows_corr['gamma1']['S3'] = G1 / (64 * (D - 2) * (D + 1))
A_rows_corr['gamma2']['S3'] = -G2 / (8 * (D - 2)**2 * (D + 1))
A_rows_corr['eps1']['S4'] = (D**4 - 12 * D**3 + 4 * D**2 + 24 * D - 32) / ((D - 2) * (D**2 - 1))
A_rows_corr['gamma2']['S6'] = (D**4 + 12 * D**3 - 17 * D**2 - 40 * D - 136) / ((D - 2) * (D + 1))
Z4 = D**4 - 23 * D**3 + 124 * D**2 + 260 * D + 208
Z7 = D**7 - 55 * D**6 + 496 * D**5 - 1480 * D**4 + 3872 * D**3 - 2448 * D**2 - 6336 * D + 4864
Y4 = D**4 - 5 * D**3 - 6 * D**2 + 4 * D + 8
A_tot_corr = V(S2=(D - 4) * Z4 / (8 * (D - 2)**2 * (D + 1)), S3=(D - 4) * Z7 / (64 * (D - 2)**2 * (D + 1)),
               S4=3 * (D - 4) * Y4 / ((D - 2)**2 * (D**2 - 1)), S6=(D - 4) * Z4 / (8 * (D - 2) * (D + 1)))
C['A3pt (T11)'] = dict(d={nm: -4 * w**2 * G * A_tot_corr[nm] for nm in S_NAMES}, l=V(), exactD=True,
                       src='T11 (2)-(4); L_hidden (G09) not included: counterterm form, finite')
# T13 (4)-(5) [re-derived in check_G05_kinetic.py]: symmetric ln convention
_d2K4 = R * (D * (D - 1) / 4 * Pc - D * (D - 4) / (2 * (D - 2) * (D - 3)))
C['B K4pt (T13)'] = dict(d=V(S2=_d2K4, S6=(D - 2) * _d2K4,
                             S4=R * (-D * Pc + (D - 1) * (D - 4) / ((D - 2) * (D - 3))), S3=-R * D * (D - 1) / 4),
                         l=V(S2=-R * D * (D - 1) / 4, S6=-R * D * (D - 1) * (D - 2) / 4, S4=R * D), exactD=True,
                         src='T13 (4)-(5)')
# T16-14 local addition (reading R), units k/H^2: d3 share 2mX, d4 share 1/(D-2); X = C_A Pc + 2/(D-3)^2
Xk = CA * Pc + 2 / (D - 3)**2
C['B K3add (T16-14)'] = dict(d=V(S3=R * D * (D - 2) / 2 * Xk, S4=R / (D - 2)), l=V(), exactD=True, src='T16-14')
# T15 (1) [re-derived]: i kappa^2 k {L[C_A d^2 - 4 Lap/(D-3)] + C_A H^2 a^2}
C['B K3log (T15)'] = dict(d=V(S3=R * CA), l=V(S2=R * CA, S6=R * CA * (D - 2), S4=-4 * R / (D - 3)), exactD=True,
                          src='T15 (1)')
# T23 (3): corrected Totals of Tables III-V (bookkeeping L), header +i kappa^2 U
T2K = (D**4 - 5 * D**3 + 4 * D - 24) / (4 * (D - 2) * (D - 1))
BK_tot_corr = V(S2=T2K, S3=(2 * D**6 - 33 * D**5 + 133 * D**4 - 174 * D**3 - 20 * D**2 + 200 * D - 96) / (8 * (D - 2) * (D - 1)),
                S4=-(D**4 - 9 * D**3 + 12 * D**2 - 16) / (4 * (D - 2) * (D - 1)), S6=(D - 2) * T2K)
BK_rows_corr = {
    'alpha': V(S1=-D / ((D - 1) * (D - 2)), S2=D * (D - 4) / (2 * (D - 1)), S3=-D**3 * (D - 2) / (16 * (D - 1)),
               S4=-D**2 / (D - 1), S5=-2 * D / (D - 1), S6=D * (D - 2)**2 / (2 * (D - 1))),
    'beta2': V(S1=D / ((D - 2) * (D - 1)), S2=(D**4 - 10 * D**3 + 16 * D**2 - 12 * D - 24) / (4 * (D - 2) * (D - 1)),
               S3=(D + 2) * (D**5 - 11 * D**4 + 34 * D**3 - 20 * D**2 - 40 * D + 48) / (16 * (D - 2) * (D - 1)),
               S4=D * (D**2 - 2 * D + 4) / ((D - 2) * (D - 1)), S5=2 * D / (D - 1),
               S6=(D**4 - 10 * D**3 + 12 * D**2 - 4 * D - 24) / (4 * (D - 1))),
    'gamma1': V(S2=D * (3 * D - 2) / (4 * (D - 1)), S6=(D - 2) * D * (3 * D - 2) / (4 * (D - 1)),
                S3=(D - 2) * (3 * D**4 - 40 * D**3 + 34 * D**2 + 28 * D - 24) / (16 * (D - 1))),
    'gamma2': V(S2=-D / (D - 2), S6=-D, S3=-(D**5 - 9 * D**4 + 17 * D**3 + 14 * D**2 - 68 * D + 48) / (4 * (D - 2) * (D - 1))),
    'gamma3': V(S2=2 * D / (D - 2), S6=2 * D, S3=D * (D**2 - 6 * D + 6) / (2 * (D - 2))),
    'delta': V(S4=D * (D**2 - 2 * D - 4) / (4 * (D - 2) * (D - 1)), S7=D / ((D - 2) * (D - 1)), S9=D**2 / ((D - 2) * (D - 1))),
    'eps1': V(S4=-(D**3 - 18 * D + 16) / (4 * (D - 1)), S7=-D / ((D - 2) * (D - 1)), S9=-D**2 / ((D - 2) * (D - 1))),
    'eps2': V(S4=-(D - 2) * (5 * D - 2) / (2 * (D - 1))),
    'eps3': V(S4=2 * (D - 2) * (2 * D - 1) / (D - 1)),
}
C['B Ktab (T23)'] = dict(d={nm: G * BK_tot_corr[nm] for nm in S_NAMES}, l=V(), exactD=True, src='T23 (3)')
# T25 (3)-(4) via code/T27/corrected_inputs.py: cross Totals INCLUDING w = kappa kappa~/kappa^2 (T18-1)
BX_corr = {
    'R3': V(S1=-1 / (D - 1), S2=-(D**3 - 12 * D**2 + 44 * D - 32) / (4 * (D - 1)),
            S3=-(D - 4) * (D**5 - 15 * D**4 + 158 * D**3 - 668 * D**2 + 1104 * D - 576) / (32 * (D - 1)),
            S4=-(15 * D**3 - 82 * D**2 + 128 * D - 64) / (4 * (D - 1)**2), S5=-2 * (D - 2) / (D - 1),
            S6=-(D - 6) * (D - 2) * (D**2 - 6 * D + 4) / (4 * (D - 1))),
    'R2': V(S1=-(3 * D**3 + 6 * D**2 - 29 * D - 28) / (2 * D * (D - 1)**2 * (D + 2)),
            S2=-(3 * D**6 - 31 * D**5 + 49 * D**4 + 279 * D**3 - 512 * D**2 - 180 * D + 272) / (8 * D * (D - 1)**2 * (D + 2)),
            S3=-(D - 4) * (D**6 - 7 * D**5 - 87 * D**4 + 1307 * D**3 - 4586 * D**2 + 5604 * D - 2312) / (64 * (D - 1)**2),
            S4=-(D**6 + 17 * D**5 - 20 * D**4 - 234 * D**3 + 128 * D**2 + 296 * D - 32) / (8 * D * (D - 1)**2 * (D + 2)),
            S5=-(D - 2) * (3 * D**3 + 6 * D**2 - 29 * D - 28) / (D * (D - 1)**2 * (D + 2)),
            S6=-(D - 2) * (3 * D**6 - 31 * D**5 + 37 * D**4 + 279 * D**3 - 348 * D**2 - 300 * D + 48)
            / (8 * D * (D - 1)**2 * (D + 2)),
            S7=(D - 4) * (D + 1) * (D + 6) / (2 * D * (D - 1)**2 * (D + 2)),
            S9=(D - 4) * (D + 1) * (D + 6) / (2 * (D - 1)**2 * (D + 2))),
}
C['B Xtab (T25 R3)'] = dict(d={nm: G * BX_corr['R3'][nm] for nm in S_NAMES}, l=V(), exactD=True, src='T25 (4)')
C['B Xloc (T19-3+T18, R3)'] = dict(d=V(S3=R * (-(D - 2) / (D - 3) + (D**2 - D + 2) / D)), l=V(), exactD=True,
                                   src='T19-3, T18-6/T25 (6)')
C_R2 = {'B Xtab (T25 R2)': dict(d={nm: G * BX_corr['R2'][nm] for nm in S_NAMES}, l=V(), exactD=True, src='T25 (3)'),
        'B Xloc (T19-3, R2)': dict(d=V(S3=-R * (D - 2) / (D - 3)), l=V(), exactD=True, src='T19-3')}

# ledger totals for comparison (T27 (1), T28 (2)): residues and finite parts (R3 + A booking V5)
LEDGER_RES = {'S1': -sp.Rational(1, 3), 'S2': sp.Rational(23, 3), 'S3': 0, 'S4': -sp.Rational(38, 3),
              'S5': -sp.Rational(4, 3), 'S6': sp.Rational(50, 3)}
LEDGER_FIN_T28 = {'S1': sp.Rational(5, 18), 'S2': sp.Rational(4487, 180), 'S3': sp.Rational(803, 20),
                  'S4': -sp.Rational(257, 10), 'S5': sp.Rational(4, 9), 'S6': sp.Rational(5197, 90)}
