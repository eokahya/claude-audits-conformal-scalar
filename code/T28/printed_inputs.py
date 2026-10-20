"""
printed_inputs.py  --  T28 (Paper C: renormalized one-loop input, d1-d5, Appendix A; Erratum items 1 and 3)

Purpose
    Every printed quantity that T28 uses, as a SymPy object, with its source
    (paper, equation/table, version, page).  Nothing here is derived.
    All values were read from 400 dpi renders of the PDFs (pdftoppm), never from pdftotext.

Sources / versions
    Paper A = arXiv:1409.7753v2  (PDF built 8 Nov 2018), pages 8, 16, 17
    Paper B = arXiv:1704.05880v3 (margin stamp 6 Aug 2017, PDF built 12 Nov 2018), pages 4, 19, 23, 24, 26-29
    Paper C = arXiv:1708.01831v3 (arXiv stamp 10 Jul 2018, PDF dated 12 Jul 2018), pages 2, 5, 6, 10, 11
    Erratum E = Phys. Rev. D 98, 029903(E) (2018), pages 1-2

Conventions
    D is the spacetime dimension; every d_i is in units of H^(D-4)/(4 pi)^(D/2), which is common to all and dropped.
    EG = sympy.EulerGamma (the papers' gamma).
    "first"  = the closed form printed first (with Gamma functions, exact in D);
    "second" = the printed expansion "rational(D) + const + c*gamma + O(D-4)".
    Paper A's d2 is printed only as an expansion (7/80 + O(D-4)).

Targets (Paper C (35)-(39), (11)=(43), Tables I-III, Appendix A) are also stored here, in a separate block
(TARGETS_*), so that the comparison scripts can read them; they are never used to build a derived value.
"""
import sympy as sp

D = sp.Symbol('D')
EG = sp.EulerGamma
R = sp.Rational
GD2 = sp.gamma(D / 2)
GG = sp.gamma(D - 1) / sp.gamma(D / 2)
PCOT = sp.pi * sp.cot(sp.pi * D / 2)

# ---------------------------------------------------------------------------------------------
# Paper A, arXiv:1409.7753v2, p. 17, eqs. (123)-(129)
# (123): -iM^2_reg = -i kappa^2 a^2 (d1 Box^2 + d2 H^2 Box + d3 H^4 + d4 H^2 Lap/a^2) delta^D
#                    + Table IV + 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4 + (9 i kappa^2/40)(H^3 a/16 pi^2) d0 delta^4 + O(D-4)
# ---------------------------------------------------------------------------------------------
A_SIGN_OF_LOCAL_PARAMETRIZATION = -1     # the "-i kappa^2 a^2 (...)" in (123); B and C use "+i kappa^2 a^2 (...)"
A_d = {
    1: {'first': sp.Integer(0), 'second': sp.Integer(0), 'src': 'A (124) p.17'},
    2: {'first': None, 'second': R(7, 80), 'src': 'A (125) p.17 (only the expansion is printed)'},
    3: {'first': (D**7 - 29*D**6 + 282*D**5 - 540*D**4 - 856*D**3 + 224*D**2 + 1664*D + 3328) * GD2
                 / (2**11 * (D - 4) * (D - 3) * (D - 1)**2 * (D + 1)),
        'second': R(3, 40) / (D - 4) + R(1021, 3600) - R(3, 80) * EG,
        'src': 'A (126) p.17'},
    4: {'first': (3*D**5 - 3*D**4 - 34*D**3 + 96*D**2 + 112*D - 192) * GD2
                 / (2**6 * (D - 4) * (D - 3) * (D - 1)**2 * (D**2 - 1)),
        'second': R(2, 9) / (D - 4) - R(59, 540) - EG / 9,
        'src': 'A (127) p.17'},
    5: {'first': sp.Integer(0), 'second': sp.Integer(0), 'src': 'A (123): no d5 term'},
}
# finite local terms of (123), written as  i kappa^2 (4 pi)^-2 a^2 [ ... ] delta^4 :
#   2 i kappa^2 (H^4 a^2/16 pi^2) delta^4          -> coefficient 2 of H^4            (4-point, A (59) p.8)
#   (9 i kappa^2/40)(H^3 a/16 pi^2) d0 delta^4     -> coefficient 9/40 of (H^3/a) d0   (A (123), "second column of Table III")
A_finite_local = {'H4': sp.Integer(2), 'H3d0': R(9, 40)}
# A (59) p.8:  -iM^2_4pt = (i kt^2/3) delta^4 (H^4 a^2/16 pi^2) x {bracket}  =  2 i kappa^2 (H^4 a^2/16 pi^2) delta^4
#   first line: prefactor i kt^2/3 (kt = kappa-tilde), bracket below;  last line: 2 i kappa^2 (used by (123) and by C)
A_59_last_line = sp.Integer(2)          # coefficient of i kappa^2 (H^4 a^2/16 pi^2) delta^4, last line of (59)
A_59_first_line_prefactor = R(1, 3)     # coefficient of i kt^2 (H^4 a^2/16 pi^2) delta^4 multiplying the bracket
A_59_bracket = [(1, 8), (-R(1, 2), 20), (-R(1, 2), -16), (-R(3, 8), -32), (-R(1, 2), 16), (R(1, 2), -8),
                (R(1, 4), -8), (R(1, 8), 64), (R(1, 4), -40), (-R(1, 4), -16)]   # pairs (weight, value) as printed

# ---------------------------------------------------------------------------------------------
# Paper B, arXiv:1704.05880v3
# (152) p.23, (153)-(157) p.24: kinetic;  (159) p.26, (160)-(164) p.27: cross;  (165) p.27; (166)-(173) p.28; (174) p.29
# all local parts written as  +i kappa^2 a^2 (d1 Box^2 + d2 H^2 Box + d3 H^4 + d4 H^2 Lap/a^2 + d5 H d0 Box/a) delta^D
# Text after (159): "Here kt = (D-2)/(8(D-1)) kappa is taken. The multiplier ((D-2)/(8(D-1)))^2 is inserted in the d_i."
# ---------------------------------------------------------------------------------------------
B_K = {
    1: {'first': sp.Integer(0), 'second': sp.Integer(0), 'src': 'B (153) p.24'},
    2: {'first': GD2 / ((D - 4) * (D - 3)) * (D**5 + 3*D**4 - 14*D**3 + 82*D**2 - 60*D + 24) / (2**2 * (D - 2) * (D - 1)**3)
                 + GG * (-2 + (R(1, 4) * D * (D - 5) - (D - 1) / (D - 3)) * PCOT),
        'second': (4*D**8 - 64*D**7 + 396*D**6 - 1239*D**5 + 2111*D**4 - 1886*D**3 + 742*D**2 + 44*D - 72)
                  / (2**3 * (D - 4) * (D - 3) * (D - 1)**3) - 4 + R(205, 18) * EG,
        'src': 'B (154) p.24'},
    3: {'first': GD2 / ((D - 4) * (D - 3)) * (-15*D**6 + 130*D**5 - 406*D**4 + 434*D**3 + 372*D**2 - 1112*D + 608) / (2**3 * (D - 2) * (D - 1))
                 + GG * (-R(9, 2) + (R(1, 4) * (D - 2) * (3*D - 8) * (D - 1) / (D - 3)) * PCOT),
        'second': (9*D**6 - 150*D**5 + 914*D**4 - 2774*D**3 + 4596*D**2 - 3960*D - 1376)
                  / (2**4 * (D - 4) * (D - 3) * (D - 1)) - 9 + R(98, 3) * EG,
        'src': 'B (155) p.24'},
    4: {'first': GD2 / ((D - 4) * (D - 3)) * (-D * (D**3 - 14*D**2 + 28*D - 20) / (2**2 * (D - 2) * (D - 1)))
                 + GG * (R(5, 2) - (R(1, 4) * D * (D - 5) - (D - 1) / (D - 3)) * PCOT),
        'second': (-4*D**6 + 56*D**5 - 281*D**4 + 638*D**3 - 608*D**2 + 108*D + 96)
                  / (2**3 * (D - 4) * (D - 3) * (D - 1)) + 5 - R(65, 3) * EG,
        'src': 'B (156) p.24'},
    5: {'first': sp.Integer(0), 'second': sp.Integer(0), 'src': 'B (157) p.24'},
}
B_X = {
    1: {'first': GD2 / ((D - 4) * (D - 3)) * (-(D - 2) / (2**3 * (D - 1)**2)),
        'second': -(D - 2)**2 / (2**4 * (D - 4) * (D - 3) * (D - 1)**2) + EG / 72,
        'src': 'B (160) p.27'},
    2: {'first': GD2 / ((D - 4) * (D - 3)) * ((D - 2) * (D**3 - 4*D**2 - 24*D + 84) / (2**5 * (D - 1)**2)),
        'second': (D - 2)**2 * (D**3 - 4*D**2 - 24*D + 84) / (2**6 * (D - 4) * (D - 3) * (D - 1)**2) + EG / 24,
        'src': 'B (161) p.27'},
    3: {'first': GD2 / ((D - 4) * (D - 3)) * ((D - 2) * (20*D**4 - 187*D**3 + 696*D**2 - 1180*D + 704) / (2**6 * (D - 1)**2)),
        'second': (D - 2)**2 * (20*D**4 - 187*D**3 + 696*D**2 - 1180*D + 704) / (2**7 * (D - 4) * (D - 3) * (D - 1)**2) - R(17, 9) * EG,
        'src': 'B (162) p.27'},
    4: {'first': GD2 / ((D - 4) * (D - 3)) * (-(D - 2)**3 * (9*D**4 - 71*D**3 + 256*D**2 - 400*D + 184) / (2**7 * (D - 1)**2)),
        'second': -(D - 2)**4 * (9*D**4 - 71*D**3 + 256*D**2 - 400*D + 184) / (2**8 * (D - 4) * (D - 3) * (D - 1)**2) + R(55, 108) * EG,
        'src': 'B (163) p.27'},
    5: {'first': GD2 / ((D - 4) * (D - 3)) * (-(D - 2)**2 / (2**2 * (D - 1)**2)),
        'second': -(D - 2)**3 / (2**3 * (D - 4) * (D - 3) * (D - 1)**2) + EG / 18,
        'src': 'B (164) p.27'},
}
B_T = {   # printed totals (kinetic + cross), used only for diagnostics
    1: {'first': B_X[1]['first'], 'second': B_X[1]['second'], 'src': 'B (166) p.28'},
    2: {'first': GD2 / ((D - 4) * (D - 3)) * (D**6 - D**5 + 28*D**4 + 56*D**3 + 60*D**2 + 288*D - 144) / (2**5 * (D - 2) * (D - 1)**3)
                 + GG * (-2 + (R(1, 4) * D * (D - 5) - (D - 1) / (D - 3)) * PCOT),
        'second': (D**6 - D**5 + 28*D**4 + 56*D**3 + 60*D**2 + 288*D - 144) / (2**6 * (D - 4) * (D - 3) * (D - 1)**3) - 4 + R(823, 72) * EG,
        'src': 'B (167) p.28'},
    3: {'first': -GD2 / ((D - 4) * (D - 3)) * (100*D**7 - 853*D**6 + 2230*D**5 + 1040*D**4 - 17136*D**3 + 35824*D**2 - 31648*D + 10496)
                 / (2**6 * (D - 2) * (D - 1)**2)
                 + GG * (-R(9, 2) + (R(1, 4) * (D - 2) * (3*D - 8) * (D - 1) / (D - 3)) * PCOT),
        'second': -(100*D**7 - 853*D**6 + 2230*D**5 + 1040*D**4 - 17136*D**3 + 35824*D**2 - 31648*D + 10496)
                  / (2**7 * (D - 4) * (D - 3) * (D - 1)**2) - 9 + R(1159, 36) * EG,
        'src': 'B (168) p.28'},
    4: {'first': GD2 / ((D - 4) * (D - 3)) * (-9*D**8 + 143*D**7 - 1040*D**6 + 4408*D**5 - 11464*D**4 + 19056*D**3 - 19776*D**2 + 11648*D - 2944)
                 / (2**7 * (D - 2) * (D - 1)**2)
                 + GG * (R(5, 2) - (R(1, 4) * D * (D - 5) - (D - 1) / (D - 3)) * PCOT),
        'second': (-9*D**8 + 143*D**7 - 1040*D**6 + 4408*D**5 - 11464*D**4 + 19056*D**3 - 19776*D**2 + 11648*D - 2944)
                  / (2**8 * (D - 4) * (D - 3) * (D - 1)**2) + 5 - R(2285, 108) * EG,
        'src': 'B (169) p.28'},
    5: {'first': B_X[5]['first'], 'second': B_X[5]['second'], 'src': 'B (170) p.28'},
}
# B (152)/(165)/(174): finite local ln(aa') terms, as  i kappa^2 (4 pi)^-2 a^2 [ ... ] delta^4  (L = ln(aa'))
B_ln_local = {'H2Box_L': R(11, 4), 'H3d0_L': R(11, 2), 'H4_L': -6, 'H2Lap_L': -R(3, 2)}
# B (165): "+ Table VI + (8(D-1)/(D-2))^2 Table X";  (174) the same
B_165_TableX_factor = (8 * (D - 1) / (D - 2))**2
# B (19): kt = (D-2) kappa/(8(D-1)) (conformal cubic vertex); B (21): kinetic cubic vertex with kappa;
# B (26)-(27): kinetic-vertex variations printed with kt (not kappa).
KT_OVER_KAPPA = (D - 2) / (8 * (D - 1))
# B (132)-(136) p.19: counterterm vertices  i c_i kappa^2 [...] delta^D
B_vertex = {'c1': {'a2Box2': 1, 'H2a2Box': D - 2, 'Ha_d0Box': 2 * (D - 2)},
            'c2': {'H2a2Box': 1}, 'c3': {'H4a2': 1}, 'c4': {'H2Lap': 1}}

# ---------------------------------------------------------------------------------------------
# Finite nonlocal tables (entries are functions of x = y/4; lnx = ln x; L = ln(aa')).
# Row order and operator labels as printed.  Read from 400 dpi renders.
# ---------------------------------------------------------------------------------------------
x, lnx, L = sp.symbols('x lnx L')
OPS13 = ["(aa')^3 Box^3/H^2", "(aa')^3 Box^2", "(aa')^3 H^2 Box", "(aa')^3 H^4",
         "(aa')^2(a^2+a'^2) Box^3/H^2", "(aa')^2(a^2+a'^2) Box^2", "(aa')^2(a^2+a'^2) H^2 Box", "(aa')^2(a^2+a'^2) H^4",
         "(aa')^2 H^2 Lap", "(aa')^2 Lap Box", "(aa')(a^2+a'^2) H^2 Lap", "(aa')(a^2+a'^2) Lap Box", "(aa') Lap^2"]
OPS14 = OPS13[:10] + ["(aa')^2 H^2 Lap Box^2"] + OPS13[10:]
A_TableIV = {'header': 'Coef. of kt^2 H^4/(4pi)^4', 'src': 'A Table IV p.16', 'ops': OPS13, 'rows': [
    R(9, 5)*lnx/x, 9*lnx/x - R(21, 5)/x, -R(267, 5)*lnx/x + 51/x, R(258, 5)*lnx/x - R(549, 5)/x,
    -R(9, 10)*lnx/x, -R(99, 10)*lnx/x - R(9, 10)/x, 36*lnx/x - R(51, 2)/x, -R(108, 5)*lnx/x + R(174, 5)/x,
    R(128, 5)*lnx/x + R(166, 5)/x, -R(64, 5)*lnx/x, -4*lnx/x - 2/x, 2*lnx/x + 2/x, sp.Integer(0)]}
B_TableVI = {'header': 'Coef. of kappa^2 H^4/(4pi)^4', 'src': 'B Table VI p.23', 'ops': OPS14, 'rows': [
    lnx/(3*x), -R(3, 2)*lnx/x, 25*lnx/x - R(3, 2)/x, -44*lnx/x - 26/x - 30*L/x,
    -lnx/(6*x), R(7, 6)*lnx/x - 1/(6*x), lnx/(3*x) + R(5, 6)/x, -4*lnx/x - R(7, 2)/x,
    4*lnx/x - 14/x + L*(9*lnx + 20/x), R(8, 3)*lnx/x + 1/(3*x), lnx/(3*x),
    R(22, 3)*lnx/x - R(67, 6)/x + 12*L/x, -R(11, 3)*lnx/x + R(4, 6)/x, -lnx + R(16, 3)/x + L*(2*lnx - 2/x)]}
B_TableX = {'header': 'Coef. of kt^2 H^4/(4pi)^4', 'src': 'B Table X p.26', 'ops': OPS13, 'rows': [
    2*lnx/x, -27*lnx/x, -378*lnx/x - 59/x, 608*lnx/x - 436/x,
    lnx/x, -28*lnx/x + 1/x, 178*lnx/x - 26/x, -252*lnx/x - 66/x,
    -24*lnx - R(142, 3)*lnx/x + R(508, 3)/x, R(76, 3)*lnx/x, -24*lnx/x + 58/x, 12*lnx/x + 4/x, 4/x]}

# =============================================================================================
# TARGETS (Paper C v3 and Erratum) -- used ONLY for comparison, never as inputs
# =============================================================================================
TARGETS_C_d = {
    1: -(D - 2) / (2 * (D - 4) * (D - 3) * (D - 1)) + EG / 6,
    2: (8*D**8 - 127*D**7 + 782*D**6 - 2465*D**5 + 4386*D**4 - 4536*D**3 + 2848*D**2 - 1016*D + 192)
       / (2**4 * (D - 4) * (D - 3) * (D - 1)**3) - R(327, 80) - R(98, 9) * EG,
    3: (45*D**6 - 650*D**5 + 3435*D**4 - 8520*D**3 + 10114*D**2 - 4456*D - 178)
       / (2**5 * 5 * (D - 4) * (D - 3) * (D - 1)) - R(33421, 3600) + R(2163, 80) * EG,
    4: -(36*D**7 - 459*D**6 + 2070*D**5 - 7695*D**4 + 14290*D**3 + 316*D**2 - 20804*D + 7440)
       / (2**3 * 3**2 * (D - 4) * (D - 3) * (D - 1)**2) + R(2759, 540) - R(2327, 9) * EG,
    5: -(D - 2)**2 / ((D - 4) * (D - 3) * (D - 1)) + R(2, 3) * EG,
}
TARGETS_C_d_src = 'C (35)-(39) pp.5-6 (v3) = Erratum (1)-(5) p.1 (character-by-character identical, 400 dpi)'
# C (34) p.5 = (43) p.6 = (11) p.2: finite local bracket  i kappa^2 (4pi)^-2 a^2 [ ... ] delta^4
TARGETS_C_finite_local = {'H2Box_L': R(11, 4), 'H3d0': R(9, 40), 'H3d0_L': R(11, 2), 'H4': sp.Integer(2),
                          'H4_L': -6, 'H2Lap_L': -R(3, 2)}
# C (43) p.6 = (11) p.2: renormalized local Delta c structure (coefficient of each operator inside i kappa^2 a^2 (...) delta^4)
dc1, dc2, dc3, dc4 = sp.symbols('Delta_c1 Delta_c2 Delta_c3 Delta_c4')
TARGETS_C_ren_local = {'Box2': dc1, 'H2Box': dc2, 'H4': dc3, 'H2Lap_over_a2': dc4, 'H_over_a_d0Box': 4 * dc1}
# C (40)-(42) p.6
TARGETS_C_40_42 = {'c_i (i=1,3,4)': '-d_i + Delta c_i', 'c2': '-d2 + (D-2) d1 + Delta c2', '(42)': 'd5 = 2(D-2) d1'}
# C Appendix A sentence p.10 (v3) = Erratum item 3 (corrected sentence)
TARGETS_C_appA = {'kt2_over_kappa2': ((D - 2) / (8 * (D - 1)))**2, 'ktt2_over_kappa2': (D - 2) / (8 * (D - 1))}
# C Tables I-III, transcribed from C's own pages (400 dpi), row order as printed:
TARGETS_C_TableI = {'header': 'Coeff. of kt^2 H^4/(4pi)^4', 'src': 'C Table I p.10', 'ops': OPS13, 'rows': [
    R(9, 5)*lnx/x, 9*lnx/x - R(21, 5)/x, -R(267, 5)*lnx/x + 51/x, R(258, 5)*lnx/x - R(549, 5)/x,
    -R(9, 10)*lnx/x, -R(99, 10)*lnx/x - R(9, 10)/x, 36*lnx/x - R(51, 2)/x, -R(108, 5)*lnx/x + R(174, 5)/x,
    R(128, 5)*lnx/x + R(166, 5)/x, -R(64, 5)*lnx/x, -4*lnx/x - 2/x, 2*lnx/x + 2/x, sp.Integer(0)]}
TARGETS_C_TableII = {'header': 'Coeff. of kappa^2 H^4/(4pi)^4', 'src': 'C Table II p.11', 'ops': OPS14, 'rows': [
    lnx/(3*x), -R(3, 2)*lnx/x, 25*lnx/x - R(3, 2)/x, -44*lnx/x - 26/x - 30*L/x,
    -lnx/(6*x), R(7, 6)*lnx/x - 1/(6*x), lnx/(3*x) + R(5, 6)/x, -4*lnx/x - R(7, 2)/x,
    4*lnx/x - 14/x + L*(9*lnx + 20/x), R(8, 3)*lnx/x + 1/(3*x), lnx/(3*x),
    R(22, 3)*lnx/x - R(67, 6)/x + 12*L/x, -R(11, 3)*lnx/x + R(4, 6)/x, -lnx + R(16, 3)/x + L*(2*lnx - 2/x)]}
TARGETS_C_TableIII = {'header': 'Coeff. of ktt^2 H^4/(4pi)^4', 'src': 'C Table III p.11 (v3; = Erratum item 3)', 'ops': OPS13, 'rows': [
    sp.Integer(0), -27*lnx/x, -378*lnx/x - 59/x, 608*lnx/x - 436/x,
    lnx/x, -28*lnx/x + 1/x, 178*lnx/x - 26/x, -252*lnx/x - 66/x,
    -24*lnx - R(142, 3)*lnx/x + R(508, 3)/x, R(76, 3)*lnx/x, -24*lnx/x + 58/x, 12*lnx/x + 4/x, 4/x]}
# Erratum item 3 also quotes the OLD (2017-print) Table III header, and states row 1 "should be 0":
ERRATUM_OLD_TableIII_header = 'Coeff. of kt^2 H^4/(4pi)^4'
