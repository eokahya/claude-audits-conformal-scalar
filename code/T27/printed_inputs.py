"""
printed_inputs.py -- T27: every printed input used by T27, as sympy objects, with its source.

Source for everything below: Paper B = S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3 (margin stamp
'v3 [gr-qc] 6 Aug 2017', title page 'Dated: September 24, 2018').  Page numbers are PDF pages.  All values
were read from 200-400 dpi renders of the pages (pdftoppm), not from pdftotext.

Conventions of storage
  * Every d_i is stored WITHOUT the common prefactor K = H^(D-4)/(4 pi)^(D/2).
  * 'first' = the closed form (Gamma functions, pi cot); 'second' = the printed expanded form
    (rational function of D over (D-4)..., plus constants and gamma terms, O(D-4) dropped).
  * Local structures are stored as vectors in the basis (common.BASIS_NAMES)
        E1 = a^2 Box^2, E2 = H^2 a^2 Box, E3 = H^4 a^2, E4 = H^2 Lap, E5 = H a d0 Box, E6 = H^3 a d0,
    i.e. a^2 (d1 Box^2 + d2 H^2 Box + d3 H^4 + d4 H^2 Lap/a^2 + d5 H d0 Box/a) of (152)/(159) is
    d1 E1 + d2 E2 + d3 E3 + d4 E4 + d5 E5; E6 (H^3 a d0 delta) has no column in Paper B (coefficient 'not
    tabulated', stored as 0).
Run:  python3 printed_inputs.py   (prints a summary; < 1 s)
"""
import sympy as sp
from common import D, G, R, P, gE

x, lnaa = sp.symbols('x lnaa')       # x = y/4 at D = 4;  lnaa = ln(a a')
lnx = sp.log(x)

SRC = 'Paper B arXiv:1704.05880v3'

# ------------------------------------------------------------------------------------------- couplings
KT_OVER_K = (D - 2) / (8 * (D - 1))          # B (19), p. 4: kappa_tilde = (D-2)/(8(D-1)) kappa
SOURCE_KT = SRC + ' Eq. (19), p. 4'
# B (21), p. 4: the kinetic cubic vertex carries kappa (not kappa_tilde).  Used only to state the
# coupling factor of the cross diagram (one conformal vertex ~ kappa_tilde, one kinetic vertex ~ kappa).
KINETIC_VERTEX_COUPLING = 'kappa'

# ------------------------------------------------------------------------------- kinetic d_i (153)-(157)
c2 = sp.Rational(1, 4) * D * (D - 5) - (D - 1) / (D - 3)
c3 = sp.Rational(1, 4) * (D - 2) * (3 * D - 8) * (D - 1) / (D - 3)
r2K = (D**5 + 3*D**4 - 14*D**3 + 82*D**2 - 60*D + 24) / (4 * (D - 2) * (D - 1)**3)
r3K = (-15*D**6 + 130*D**5 - 406*D**4 + 434*D**3 + 372*D**2 - 1112*D + 608) / (8 * (D - 2) * (D - 1))
r4K = -D * (D**3 - 14*D**2 + 28*D - 20) / (4 * (D - 2) * (D - 1))
DK_FIRST = {
    1: sp.Integer(0),                                                 # (153) p. 24
    2: G * r2K + R * (-2 + c2 * P),                                   # (154) p. 24, first line
    3: G * r3K + R * (-sp.Rational(9, 2) + c3 * P),                   # (155) p. 24, first line
    4: G * r4K + R * (sp.Rational(5, 2) - c2 * P),                    # (156) p. 24, first line
    5: sp.Integer(0),                                                 # (157) p. 24
}
DK_SECOND = {
    1: sp.Integer(0),
    2: (4*D**8 - 64*D**7 + 396*D**6 - 1239*D**5 + 2111*D**4 - 1886*D**3 + 742*D**2 + 44*D - 72)
       / (8 * (D - 4) * (D - 3) * (D - 1)**3) - 4 + sp.Rational(205, 18) * gE,          # (154) second line
    3: (9*D**6 - 150*D**5 + 914*D**4 - 2774*D**3 + 4596*D**2 - 3960*D - 1376)
       / (16 * (D - 4) * (D - 3) * (D - 1)) - 9 + sp.Rational(98, 3) * gE,              # (155) second line
    4: (-4*D**6 + 56*D**5 - 281*D**4 + 638*D**3 - 608*D**2 + 108*D + 96)
       / (8 * (D - 4) * (D - 3) * (D - 1)) + 5 - sp.Rational(65, 3) * gE,               # (156) second line
    5: sp.Integer(0),
}
DK_RATIONAL_BRACKET = {1: 0, 2: r2K, 3: r3K, 4: r4K, 5: 0}         # bracket multiplying G
DK_PICOT = {1: (0, 0), 2: (-2, c2), 3: (-sp.Rational(9, 2), c3), 4: (sp.Rational(5, 2), -c2), 5: (0, 0)}
SOURCE_DK = SRC + ' Eqs. (153)-(157), p. 24'

# --------------------------------------------------------------------------------- cross d_i (160)-(164)
N4 = 9*D**4 - 71*D**3 + 256*D**2 - 400*D + 184
r1X = -(D - 2) / (8 * (D - 1)**2)
r2X = (D - 2) * (D**3 - 4*D**2 - 24*D + 84) / (32 * (D - 1)**2)
r3X = (D - 2) * (20*D**4 - 187*D**3 + 696*D**2 - 1180*D + 704) / (64 * (D - 1)**2)
r4X = -(D - 2)**3 * N4 / (128 * (D - 1)**2)
r5X = -(D - 2)**2 / (4 * (D - 1)**2)
DX_RATIONAL_BRACKET = {1: r1X, 2: r2X, 3: r3X, 4: r4X, 5: r5X}
DX_FIRST = {i: G * r for i, r in DX_RATIONAL_BRACKET.items()}        # (160)-(164), p. 27, first lines
DX_SECOND = {                                                       # (160)-(164), p. 27, second lines
    1: -(D - 2)**2 / (16 * (D - 4) * (D - 3) * (D - 1)**2) + gE / 72,
    2: (D - 2)**2 * (D**3 - 4*D**2 - 24*D + 84) / (64 * (D - 4) * (D - 3) * (D - 1)**2) + gE / 24,
    3: (D - 2)**2 * (20*D**4 - 187*D**3 + 696*D**2 - 1180*D + 704) / (128 * (D - 4) * (D - 3) * (D - 1)**2)
       - sp.Rational(17, 9) * gE,
    4: -(D - 2)**4 * N4 / (256 * (D - 4) * (D - 3) * (D - 1)**2) + sp.Rational(55, 108) * gE,
    5: -(D - 2)**3 / (8 * (D - 4) * (D - 3) * (D - 1)**2) + gE / 18,
}
SOURCE_DX = SRC + ' Eqs. (159)-(164), pp. 26-27; (159): kappa_tilde^2 -> kappa^2 factor inserted in d_i'

# ----------------------------------------------------------------- local ln(aa') terms of (152), p. 23
# i kappa^2 (4 pi)^-2 a^2 ( 11/4 L H^2 Box + 11/2 L H^3 d0/a - 6 L H^4 - 3/2 L H^2 Lap/a^2 ) delta^4, L=ln(aa')
LN_LOCAL = {'E1_a2Box2': 0, 'E2_H2a2Box': sp.Rational(11, 4), 'E3_H4a2': -6, 'E4_H2Lap': -sp.Rational(3, 2),
            'E5_Had0Box': 0, 'E6_H3ad0': sp.Rational(11, 2)}
LN_PREFACTOR = 'i kappa^2/(4 pi)^2'
SOURCE_LN = SRC + ' Eq. (152), p. 23 (repeated in (165) p. 27 and (174) p. 29)'
# cross part: (108) p. 14 says the local cross part is 0; (112) p. 14 says the cross log part is nonlocal only
LN_LOCAL_CROSS = {nm: 0 for nm in LN_LOCAL}

# ---------------------------------------------------------------------- counterterm vertices (132)-(136)
# vertex = i c_j kappa^2 [ sum_m V_j[m] E_m ] delta^D ; basis order E1..E6
VERTICES_PRINTED = {
    'c1': [1, D - 2, 0, 0, 2 * (D - 2), 0],      # (132) p. 19: a^2 Box^2 + (D-2) H^2 a^2 Box + 2(D-2) H a d0 Box
    'c2': [0, 1, 0, 0, 0, 0],                    # (133) p. 19: H^2 a^2 Box
    'c3': [0, 0, 1, 0, 0, 0],                    # (134) p. 19: H^4 a^2
    'c4': [0, 0, 0, 1, 0, 0],                    # (136) p. 19: H^2 Lap   (c4 missing in (135) as printed)
}
# Lagrangians (131), (135) p. 18-19, used only to test whether (132)-(136) are their second variations:
#   DL1 = 1/2 c1 kappa^2 a^2 (Box phi)^2 ; DL2 = -1/2 c2 kappa^2 H^2 d_mu phi d^mu phi ; DL3 = 1/2 c3 kappa^2 H^4 a^2 phi^2
#   DL4 = -1/2 kappa^2 H^2 grad phi . grad phi  (c4 restored)
SOURCE_VERT = SRC + ' Eqs. (131)-(136), pp. 18-19'
INSERTION_SIGN = +1   # (13) p. 3: -iM^2 = <i dS i dS> + <i d^2 S> + counterterm;  counterterm vertex i d^2 DS/dphi dphi'

# ------------------------------------------------------------------------- nonlocal Tables VI and X
# Table VI, p. 23: coefficient of kappa^2 H^4/(4 pi)^4.   Table X, p. 26: coefficient of kappa_tilde^2 H^4/(4 pi)^4.
OPS = ['(aa\')^3 Box^3/H^2', '(aa\')^3 Box^2', '(aa\')^3 H^2 Box', '(aa\')^3 H^4',
       '(aa\')^2(a^2+a\'^2) Box^3/H^2', '(aa\')^2(a^2+a\'^2) Box^2', '(aa\')^2(a^2+a\'^2) H^2 Box',
       '(aa\')^2(a^2+a\'^2) H^4', '(aa\')^2 H^2 Lap', '(aa\')^2 Lap Box', '(aa\')^2 H^2 Lap Box^2',
       '(aa\')(a^2+a\'^2) H^2 Lap', '(aa\')(a^2+a\'^2) Lap Box', '(aa\') Lap^2']
TABLE_VI = {
    OPS[0]: lnx / (3 * x),
    OPS[1]: -3 * lnx / (2 * x),
    OPS[2]: 25 * lnx / x - sp.Rational(3, 2) / x,
    OPS[3]: -44 * lnx / x - 26 / x - lnaa * 30 / x,
    OPS[4]: -lnx / (6 * x),
    OPS[5]: 7 * lnx / (6 * x) - 1 / (6 * x),
    OPS[6]: lnx / (3 * x) + 5 / (6 * x),
    OPS[7]: -4 * lnx / x - sp.Rational(7, 2) / x,
    OPS[8]: 4 * lnx / x - 14 / x + lnaa * (9 * lnx + 20 / x),
    OPS[9]: 8 * lnx / (3 * x) + 1 / (3 * x),
    OPS[10]: lnx / (3 * x),
    OPS[11]: 22 * lnx / (3 * x) - 67 / (6 * x) + lnaa * 12 / x,
    OPS[12]: -11 * lnx / (3 * x) + 4 / (6 * x),
    OPS[13]: -lnx + 16 / (3 * x) + lnaa * (2 * lnx - 2 / x),
}
TABLE_X = {
    OPS[0]: 2 * lnx / x,
    OPS[1]: -27 * lnx / x,
    OPS[2]: -378 * lnx / x - 59 / x,
    OPS[3]: 608 * lnx / x - 436 / x,
    OPS[4]: lnx / x,
    OPS[5]: -28 * lnx / x + 1 / x,
    OPS[6]: 178 * lnx / x - 26 / x,
    OPS[7]: -252 * lnx / x - 66 / x,
    OPS[8]: -24 * lnx - 142 * lnx / (3 * x) + 508 / (3 * x),
    OPS[9]: 76 * lnx / (3 * x),
    OPS[11]: -24 * lnx / x + 58 / x,
    OPS[12]: 12 * lnx / x + 4 / x,
    OPS[13]: 4 / x,
}
TABLE_VI_UNIT_OVER_KAPPA2 = sp.Integer(1)       # header 'Coef. of kappa^2 H^4/(4pi)^4'
TABLE_X_UNIT_OVER_KAPPA2 = KT_OVER_K**2          # header 'Coef. of kappa_tilde^2 H^4/(4pi)^4'
SOURCE_TABLES = SRC + ' Table VI p. 23 (kappa^2 header), Table X p. 26 (kappa_tilde^2 header)'

# ------------------------------------------------- tables of local coefficients (cross-checks of inputs only)
# Entries multiply i kappa^2 (III-V) or i kappa_tilde^2 (VII-IX) H^(D-4)/(4pi)^(D/2) Gamma(D/2)/((D-4)(D-3)).
TABLES_LOCAL = {
    'III_H4a2': {'rows': [-D**3 * (D - 2) / (16 * (D - 1)),
                          (D**6 - 9*D**5 + 16*D**4 + 36*D**3 - 72*D**2 + 16*D + 32) / (16 * (D**2 - 3*D + 2)),
                          (15*D**5 - 104*D**4 + 284*D**3 - 320*D**2 - 32*D + 160) / (16 * (D - 1)),
                          (-4*D**4 + 22*D**3 - 11*D**2 - 90*D + 108) / 4],
                 'labels': ['alpha', 'beta2', 'gamma1', 'gamma2'],
                 'total': (-15*D**6 + 130*D**5 - 406*D**4 + 434*D**3 + 372*D**2 - 1112*D + 608) / (8 * (D**2 - 3*D + 2)),
                 'src': 'Table III p. 21'},
    'IV_a2Box2': {'rows': [-D / (D**2 - 3*D + 2), D / (D**2 - 3*D + 2)], 'labels': ['alpha', 'beta2'],
                  'total': sp.Integer(0), 'src': 'Table IV p. 22'},
    'IV_H2a2Box': {'rows': [D * (D - 4) / (2 * (D - 1)),
                            (D**5 - 6*D**4 + 5*D**3 + 34*D**2 - 12*D + 8) / (4 * (D - 2) * (D - 1)**2),
                            (D**3 + 4*D - 8) / (4 * (D - 2) * (D - 1)), sp.Integer(-1)],
                   'labels': ['alpha', 'beta2', 'gamma1', 'gamma2'],
                   'total': (D**5 - 3*D**4 - 14*D**3 + 82*D**2 - 60*D + 24) / (4 * (D - 2) * (D - 1)**2),
                   'src': 'Table IV p. 22'},
    'V_H2Lap': {'rows': [D / (D - 1), D * (D**2 - 2*D + 4) / (D**2 - 3*D + 2),
                         D * (D**2 - 2*D - 4) / (4 * (D**2 - 3*D + 2)), -4 * (D**2 - 7*D + 4) / (4 * (D - 1)),
                         -D / (D - 1)],
                'labels': ['alpha', 'beta2', 'delta', 'eps1', 'eps2'],
                'total': -D * (D**3 - 14*D**2 + 28*D - 20) / (4 * (D**2 - 3*D + 2)), 'src': 'Table V p. 22'},
    'V_Had0Box': {'rows': [-2 * D / (D - 1), 2 * D / (D - 1)], 'labels': ['alpha', 'beta2'],
                  'total': sp.Integer(0), 'src': 'Table V p. 22'},
    'V_LapBox': {'rows': [-D / (D**2 - 3*D + 2), D / (D**2 - 3*D + 2)], 'labels': ['delta', 'eps1'],
                 'total': sp.Integer(0), 'src': 'Table V p. 22'},
    'V_Hainv_Lapd0': {'rows': [D**2 / (D**2 - 3*D + 2), -D**2 / (D**2 - 3*D + 2)], 'labels': ['delta', 'eps1'],
                      'total': sp.Integer(0), 'src': 'Table V p. 22'},
    'VII_H4a2': {'rows': [-8 * D * (D - 1), -(D**5 - 6*D**4 + 2*D**3 + 16*D**2 + 8*D) / (2 * (D - 2)),
                          -(D**4 + 6*D**3 - 58*D**2 - 173*D + 344),
                          (D**5 - 4*D**4 + 10*D**3 - 254*D**2 + 764*D - 616) / (2 * (D - 2)),
                          (D**5 + 24*D**4 - 253*D**3 + 752*D**2 - 852*D + 324) / (D - 2)],
                 'labels': ['beta1', 'beta2', 'gamma1', 'gamma2', 'gamma3'],
                 'total': (20*D**4 - 187*D**3 + 696*D**2 - 1180*D + 704) / (D - 2), 'src': 'Table VII p. 25'},
    'VIII_a2Box2': {'rows': [-8 / (D - 2)], 'labels': ['beta2'], 'total': -8 / (D - 2), 'src': 'Table VIII p. 25'},
    'VIII_H2a2Box': {'rows': [-32 / (D - 2), -(2*D**3 - 6*D**2 - 36*D + 96) / (D - 2), -4 * (D**2 + 3*D + 1) / (D - 2),
                              2 * (D**2 + 4*D + 2) / (D - 2), 4 * (D**2 + 4*D - 10) / (D - 2)],
                     'labels': ['beta1', 'beta2', 'gamma1', 'gamma2', 'gamma3'],
                     'total': (2*D**3 - 8*D**2 - 48*D + 168) / (D - 2), 'src': 'Table VIII p. 25'},
    'IX_H2Lap': {'rows': [-(8 * D * (D - 2) + 32) / (D - 2), -4 * (D - 6), -2 * D * (D - 8) / (D - 1),
                          -4 * (D**3 - 3*D**2 + 22*D - 16) / ((D - 3) * (D - 1))],
                 'labels': ['beta2', 'eps1', 'eps2', 'eps3'],
                 'total': -(D - 2) * N4 / (2 * (D - 3) * (D - 1)), 'src': 'Table IX p. 25'},
    'IX_Had0Box': {'rows': [sp.Integer(-16)], 'labels': ['beta2'], 'total': sp.Integer(-16), 'src': 'Table IX p. 25'},
}

# ------------------------------------------------------------------ Discussion definitions (175)-(179)
Dx2, Hs, aa, ap = sp.symbols('Deltax2 H a aprime', positive=True)
PROP_FLAT_175 = sp.gamma(D / 2 - 1) / (4 * sp.pi**(D / 2)) / Dx2**(D / 2 - 1)        # (175) p. 29
PROP_CF_32_FIRST = sp.gamma(D / 2 - 1) / (4 * sp.pi)**(D / 2) * (4 / Dx2)**(D / 2 - 1)  # (32) p. 5, first form
Y_31 = aa * ap * Hs**2 * Dx2                                                         # (31) p. 5 with (176)
F_32 = Hs**(D - 2) / (4 * sp.pi)**(D / 2) * sp.gamma(D / 2 - 1) * (4 / Y_31)**(D / 2 - 1)  # (32) p. 5, F(y)
A_LEAD_46 = Hs**(D - 2) / (4 * sp.pi)**(D / 2) * sp.gamma(D / 2 - 1) * (4 / Y_31)**(D / 2 - 1)  # leading term of (46) p. 6
# (179) p. 29: i[mu nu Delta^flat rho sigma] = [2 eta_mu(rho eta_sigma)nu - 2/(D-2) eta_mu nu eta_rho sigma] * (175)
# (42)-(44) p. 6: T^A = 2 etabar_mu(rho etabar_sigma)nu - 2/(D-3) etabar etabar ; T^B = -4 delta^0_(mu etabar_nu)(rho delta^0_sigma) ;
#                 T^C = 2/((D-3)(D-2)) [(D-3) d0 d0 + etabar]_{mu nu} [(D-3) d0 d0 + etabar]_{rho sigma}
SOURCE_DISC = SRC + ' Eqs. (175)-(179) p. 29; (31)-(32) p. 5; (42)-(46) p. 6'

INPUTS = {
    'DK': DK_FIRST, 'DX': DX_FIRST, 'CROSS_RESCALE': sp.Integer(1), 'VERTICES': VERTICES_PRINTED,
    'D6': sp.Integer(0), 'LN_LOCAL': LN_LOCAL, 'LN_LOCAL_CROSS': LN_LOCAL_CROSS,
    'TABLE_VI': TABLE_VI, 'TABLE_X': TABLE_X,
    'TABLE_VI_UNIT_OVER_KAPPA2': TABLE_VI_UNIT_OVER_KAPPA2, 'TABLE_X_UNIT_OVER_KAPPA2': TABLE_X_UNIT_OVER_KAPPA2,
}

if __name__ == '__main__':
    print('T27 printed inputs (', SRC, ')')
    print('kappa_tilde/kappa =', KT_OVER_K, ' at D=4:', KT_OVER_K.subs(D, 4), '  [', SOURCE_KT, ']')
    for i in range(1, 6):
        print('d%d kinetic first :' % i, DK_FIRST[i])
        print('d%d cross   first :' % i, sp.factor(DX_FIRST[i]))
    print('vertices:', VERTICES_PRINTED)
    print('ln(aa\') local coefficients:', LN_LOCAL, 'prefactor', LN_PREFACTOR)
    print('Table VI rows:', len(TABLE_VI), ' Table X rows:', len(TABLE_X))
