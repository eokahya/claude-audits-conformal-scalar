"""
g06_tables.py -- the nonlocal tables used by G06, printed and corrected.

Row format: (label, (alpha, beta, n, m, h), coefficient), meaning
    coefficient-function  x  (aa')^alpha (a^2+a'^2)^beta H^h Lap^n Box^m.
Coefficients use Lf = ln x/x, Wf = 1/x, W2 = 1/x^2, lnx = ln x, lp = ln(aa'), x = y/4.

PRINTED tables were transcribed for G06 from 130 dpi renders of
  A = arXiv:1409.7753v2 p. 16 (Table IV),
  B = arXiv:1704.05880v3 p. 23 (Table VI) and p. 26 (Table X),
  C = arXiv:1708.01831v3 p. 11 (Tables II, III; C Table II = B Table VI, C Table III =
      B Table X with row 1 = 0).
CORRECTED tables are the ledger outputs (results/sequential.json):
  T12 (3)  corrected A Table IV, booking V5;
  T24 (2)  corrected B Table VI, representation R;  T24 (4) canonical form;
  T26 (2)  corrected B Table X canonical;  T26 (3) R3;  T26 (4) R2;
  T26-1    V0 = finite nonlocal part of B's own printed inputs (row 1 = 0, T26-3).
Units: A Table IV: kappa~^2 H^4/(4pi)^4 (printed header; T04-1 multiplies by -4);
       B Table VI: kappa^2 H^4/(4pi)^4;
       B Table X printed header kappa~^2 H^4/(4pi)^4; T26 corrected entries kappa kappa~ H^4/(4pi)^4.
"""
from sympy import Rational as R
from g06lib import Lf, Wf, W2, lnx, lp

B3H2 = (3, 0, 0, 3, -2); B2 = (3, 0, 0, 2, 0); H2B = (3, 0, 0, 1, 2); H4 = (3, 0, 0, 0, 4)
sB3H2 = (2, 1, 0, 3, -2); sB2 = (2, 1, 0, 2, 0); sH2B = (2, 1, 0, 1, 2); sH4 = (2, 1, 0, 0, 4)
H2L = (2, 0, 1, 0, 2); LB = (2, 0, 1, 1, 0)
sH2L = (1, 1, 1, 0, 2); sLB = (1, 1, 1, 1, 0); L2 = (1, 0, 2, 0, 0)
LB2H2 = (2, 0, 1, 2, -2)          # (aa')^2 Lap Box^2/H^2   (T24-5 reading of B VI row 11)
LB2H2_lit = (2, 0, 1, 2, 2)       # (aa')^2 H^2 Lap Box^2  (literal print, dimension 8)
sLB2H2 = (1, 1, 1, 2, -2)         # (aa')(a^2+a'^2) Lap Box^2/H^2  (T24-4 missing row)
B4H4 = (3, 0, 0, 4, -4); sB4H4 = (2, 1, 0, 4, -4)

# ---------------- Paper A, Table IV ----------------
A_IV_printed = [
    ('R1', B3H2, R(9, 5) * Lf), ('R2', B2, 9 * Lf - R(21, 5) * Wf),
    ('R3', H2B, -R(267, 5) * Lf + 51 * Wf), ('R4', H4, R(258, 5) * Lf - R(549, 5) * Wf),
    ('R5', sB3H2, -R(9, 10) * Lf), ('R6', sB2, -R(99, 10) * Lf - R(9, 10) * Wf),
    ('R7', sH2B, 36 * Lf - R(51, 2) * Wf), ('R8', sH4, -R(108, 5) * Lf + R(174, 5) * Wf),
    ('R9', H2L, R(128, 5) * Lf + R(166, 5) * Wf), ('R10', LB, -R(64, 5) * Lf),
    ('R11', sH2L, -4 * Lf - 2 * Wf), ('R12', sLB, 2 * Lf + 2 * Wf), ('R13', L2, 0 * Wf)]

A_IV_corrected = [   # T12 (3), booking V5
    ('R1', B3H2, R(9, 5) * Lf), ('R2', B2, 9 * Lf - R(21, 5) * Wf),
    ('R3', H2B, -R(243, 5) * Lf + R(243, 5) * Wf), ('R4', H4, R(234, 5) * Lf - R(537, 5) * Wf),
    ('R5', sB3H2, -R(9, 10) * Lf), ('R6', sB2, -R(99, 10) * Lf - R(9, 10) * Wf),
    ('R7', sH2B, R(162, 5) * Lf - R(237, 10) * Wf), ('R8', sH4, -18 * Lf + 33 * Wf),
    ('R9', H2L, -R(32, 5) * Lf - R(234, 5) * Wf + 72 * lnx), ('R10', LB, R(16, 5) * Lf),
    ('R11', sH2L, -4 * Lf - 2 * Wf), ('R12', sLB, 2 * Lf + 2 * Wf), ('R13', L2, -8 * lnx)]

# ---------------- Paper B, Table VI (= C Table II) ----------------
_B_VI_common = [
    ('R1', B3H2, R(1, 3) * Lf), ('R2', B2, -R(3, 2) * Lf),
    ('R3', H2B, 25 * Lf - R(3, 2) * Wf), ('R4', H4, -44 * Lf - 26 * Wf - 30 * lp * Wf),
    ('R5', sB3H2, -R(1, 6) * Lf), ('R6', sB2, R(7, 6) * Lf - R(1, 6) * Wf),
    ('R7', sH2B, R(1, 3) * Lf + R(5, 6) * Wf), ('R8', sH4, -4 * Lf - R(7, 2) * Wf),
    ('R9', H2L, 4 * Lf - 14 * Wf + lp * (9 * lnx + 20 * Wf)), ('R10', LB, R(8, 3) * Lf + R(1, 3) * Wf),
    ('R12', sH2L, R(22, 3) * Lf - R(67, 6) * Wf + 12 * lp * Wf),
    ('R13', sLB, -R(11, 3) * Lf + R(4, 6) * Wf),
    ('R14', L2, -lnx + R(16, 3) * Wf + lp * (2 * lnx - 2 * Wf))]
B_VI_printed_T245 = _B_VI_common + [('R11', LB2H2, R(1, 3) * Lf)]       # row 11 read as Lap Box^2/H^2
B_VI_printed_literal = _B_VI_common + [('R11', LB2H2_lit, R(1, 3) * Lf)]  # row 11 as printed (H^2 Lap Box^2)

B_VI_corrected_R = [   # T24 (2)
    ('R1', B3H2, R(1, 3) * Lf), ('R2', B2, -R(28, 3) * Lf - R(35, 3) * Wf),
    ('R3', H2B, R(209, 6) * Lf - R(8, 3) * Wf), ('R4', H4, -35 * Lf + R(107, 2) * Wf),
    ('R5', sB3H2, -R(1, 6) * Lf), ('R6', sB2, R(17, 12) * Lf - R(1, 6) * Wf),
    ('R7', sH2B, -R(11, 3) * Lf - R(23, 12) * Wf), ('R8', sH4, 3 * Lf + R(9, 2) * Wf),
    ('R9', H2L, R(16, 3) * Lf + R(25, 3) * Wf), ('R10', LB, -R(10, 3) * Lf + R(1, 3) * Wf),
    ('R11', LB2H2, R(1, 3) * Lf), ('R12', sH2L, -R(26, 3) * Lf - R(55, 3) * Wf),
    ('R13', sLB, R(14, 3) * Lf + R(49, 6) * Wf + 6 * lnx), ('Rnew', sLB2H2, -R(1, 6) * Lf),
    ('R14', L2, -16 * lnx - R(2, 3) * Wf)]

B_VI_corrected_canon = [   # T24 (4)
    ('c1', B3H2, -R(5, 4) * Lf), ('c2', B2, 8 * Lf - R(5, 4) * Wf),
    ('c3', H2B, -17 * Lf + R(11, 2) * Wf), ('c4', H4, 12 * Lf - 6 * Wf),
    ('c5', sB3H2, R(5, 8) * Lf), ('c6', sB2, -R(5, 2) * Lf + R(5, 8) * Wf),
    ('c7', sH2B, R(5, 2) * Lf - R(5, 4) * Wf)]

# ---------------- Paper B, Table X (C Table III: row 1 = 0) ----------------
_B_X_rest = [
    ('R2', B2, -27 * Lf), ('R3', H2B, -378 * Lf - 59 * Wf), ('R4', H4, 608 * Lf - 436 * Wf),
    ('R5', sB3H2, 1 * Lf), ('R6', sB2, -28 * Lf + Wf), ('R7', sH2B, 178 * Lf - 26 * Wf),
    ('R8', sH4, -252 * Lf - 66 * Wf), ('R9', H2L, -24 * lnx - R(142, 3) * Lf + R(508, 3) * Wf),
    ('R10', LB, R(76, 3) * Lf), ('R11', sH2L, -24 * Lf + 58 * Wf), ('R12', sLB, 12 * Lf + 4 * Wf),
    ('R13', L2, 4 * Wf)]
B_X_printed = [('R1', B3H2, 2 * Lf)] + _B_X_rest
C_III_printed = [('R1', B3H2, 0 * Lf)] + _B_X_rest

B_X_V0 = [   # T26-1 (paper's own printed inputs), row 1 = 0 (T26-3)
    ('R1', B3H2, 0 * Lf), ('R2', B2, 42 * Lf), ('R3', H2B, -410 * Lf - 54 * Wf),
    ('R4', H4, 652 * Lf - 464 * Wf), ('R5', sB3H2, 1 * Lf), ('R6', sB2, -13 * Lf + Wf),
    ('R7', sH2B, 194 * Lf - 11 * Wf), ('R8', sH4, -344 * Lf - 20 * Wf),
    ('R9', H2L, -24 * lnx - R(152, 3) * Lf + R(508, 3) * Wf), ('R10', LB, R(76, 3) * Lf),
    ('R11', sH2L, -24 * Lf + 124 * Wf), ('R12', sLB, 12 * Lf - 4 * Wf), ('R13', L2, -4 * Wf)]

B_X_corrected_canon = [   # T26 (2)
    ('c1', B3H2, 2 * Lf), ('c2', B2, 4 * Lf + 2 * Wf), ('c3', H2B, -40 * Lf + 8 * Wf),
    ('c4', H4, 48 * Lf - 24 * Wf)]

B_X_corrected_R3 = [   # T26 (3)
    ('a1', B3H2, 2 * Lf), ('a2', B2, 4 * Lf + 2 * Wf), ('a3', H2B, -16 * Lf + 8 * Wf),
    ('a4', H4, 24 * W2), ('s3', sH2B, -12 * Lf), ('s4', sH4, 24 * Lf - 12 * Wf - 12 * W2)]

B_X_corrected_R2 = [   # T26 (4)
    ('a0', B4H4, -R(5, 36) * Lf), ('a1', B3H2, R(9, 2) * Lf - R(5, 36) * Wf),
    ('a2', B2, -R(113, 6) * Lf + R(38, 9) * Wf), ('a3', H2B, R(178, 9) * Lf + R(1541, 18) * Wf),
    ('a4', H4, 2 * Lf - 193 * Wf - 18 * W2),
    ('s0', sB4H4, R(5, 72) * Lf), ('s1', sB3H2, -R(5, 24) * Lf + R(5, 72) * Wf),
    ('s2', sB2, 6 * Lf - R(5, 72) * Wf), ('s3', sH2B, -R(265, 18) * Lf + R(211, 36) * Wf),
    ('s4', sH4, 6 * Lf - 3 * Wf + 9 * W2),
    ('l1', LB2H2, R(1, 3) * Lf), ('l2', LB, -7 * Lf + R(1, 3) * Wf), ('l3', H2L, R(38, 3) * Lf + 23 * Wf),
    ('m1', sLB2H2, -Lf), ('m2', sLB, R(20, 3) * Lf - Wf), ('m3', sH2L, -R(28, 3) * Lf + R(14, 3) * Wf),
    ('z', L2, -4 * Wf - R(32, 3) * lnx)]
