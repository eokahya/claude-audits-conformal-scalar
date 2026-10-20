"""printed_targets.py -- the printed TARGETS of task T11 (for comparison only; never used as input).

Paper A = arXiv:1409.7753v2.  Sources:
  (117)-(119)      p. 14
  Table I          p. 14   (coefficient of H^4 a^2 delta^D)
  Table II         p. 15   (coefficients of a^2 Box^2 delta^D, H^2 a^2 Box delta^D, H^2 nabla^2 delta^D)
  Table III        p. 15   (coefficients of H a d_0 Box delta^D, H^3 a d_0 delta^D)
  (123)-(128)      p. 17
All table entries are in the unit  i kappa-tilde^2 H^(D-4) Gamma(D/2) / ((4 pi)^(D/2) (D-4)(D-3))  (header).
"""
import sympy as sp

D = sp.Symbol('D')
EulerGamma = sp.EulerGamma

# ------------------------------------------------------------ (119): the six terms inside the braces
# prefactor: -(D+2)(D+4)/(2^5 (D-2)^3 (D+1)) * i H^(D-4)/(4 pi)^(D/2) * Gamma(D/2)/((D-4)(D-3))
EQ119_PREFACTOR = -(D + 2) * (D + 4) / (2**5 * (D - 2) ** 3 * (D + 1))
EQ119_BRACE = {
    'a2Box2': 16 * (D - 2),
    'H2a2Box': -8 * (D - 2) ** 2 * (D - 4),
    'Ha_d0Box': 32 * (D - 2) ** 2,
    'H3a_d0': -8 * (D - 2) ** 4,
    'H2Lap': 16 * (D - 2) * D,
    'H4a2': -(D - 2) ** 2 * D**2,
}

# ------------------------------------------------------------ Tables I-III (rows and Totals)
Z = sp.Integer(0)
TABLE = {
    'alpha': {'H4a2': D**2 * (D + 2) * (D + 4) / (32 * (D - 2) * (D + 1)),
              'a2Box2': -(D + 2) * (D + 4) / (2 * (D - 2) ** 2 * (D + 1)),
              'H2a2Box': (D - 4) * (D + 2) * (D + 4) / (4 * (D - 2) * (D + 1)),
              'H2Lap': -D * (D + 2) * (D + 4) / (2 * (D - 2) * (D + 1)),
              'Ha_d0Box': -(D + 2) * (D + 4) / ((D - 2) * (D + 1)),
              'H3a_d0': (D - 2) * (D + 2) * (D + 4) / (4 * (D + 1))},
    'beta1': {'H4a2': (D - 1) * D * (D + 2) * (D + 4) / (8 * (D + 1)),
              'a2Box2': Z,
              'H2a2Box': (D - 1) * (D + 2) * (D + 4) / (2 * (D - 2) * (D + 1)),
              'H2Lap': Z,
              'Ha_d0Box': Z,
              'H3a_d0': (D - 1) * (D + 2) * (D + 4) / (2 * (D + 1))},
    'beta2': {'H4a2': -(D + 2) * (D + 4) * (D**2 - 2 * D - 4) / (8 * (D + 1)),
              'a2Box2': Z,
              'H2a2Box': -(D + 2) * (D + 4) / (2 * (D + 1)),
              'H2Lap': Z,
              'Ha_d0Box': Z,
              'H3a_d0': -(D - 2) * (D + 2) * (D + 4) / (2 * (D + 1))},
    'gamma1': {'H4a2': D * (D**5 - 35 * D**4 + 67 * D**3 - 2 * D**2 - 264 * D - 64) / (32 * (D - 2) * (D + 1)),
               'a2Box2': (D - 20) * (D + 2) / (2 * (D - 2) ** 2 * (D + 1)),
               'H2a2Box': (D**5 - 37 * D**4 + 116 * D**3 - 172 * D**2 - 496 * D + 576) / (8 * (D - 2) ** 2 * (D + 1)),
               'H2Lap': (D - 20) * D * (D + 2) / (2 * (D - 2) * (D + 1)),
               'Ha_d0Box': (D - 20) * (D + 2) / ((D - 2) * (D + 1)),
               'H3a_d0': (D**5 - 37 * D**4 + 112 * D**3 - 92 * D**2 - 480 * D + 256) / (8 * (D - 2) * (D + 1))},
    'gamma2': {'H4a2': (2 * D**6 + 35 * D**5 - 108 * D**4 - 144 * D**3 + 384 * D + 704) / (8 * (D - 2) ** 2 * (D + 1)),
               'a2Box2': 12 * (D + 2) / ((D - 2) ** 2 * (D + 1)),
               'H2a2Box': (D**4 + 12 * D**3 - 5 * D**2 - 40 * D - 184) / ((D - 2) ** 2 * (D + 1)),
               'H2Lap': 12 * (D**3 + 8) / ((D - 2) ** 2 * (D + 1)),
               'Ha_d0Box': 24 * (D + 2) / ((D - 2) * (D + 1)),
               'H3a_d0': (D**4 + 12 * D**3 - 5 * D**2 - 64 * D - 232) / ((D - 2) * (D + 1))},
    'eps1': {'H4a2': None, 'a2Box2': Z, 'H2a2Box': Z,
             'H2Lap': (D**4 + 12 * D**3 - 24 * D**2 - 20 * D + 16) / ((D - 2) * (D**2 - 1)),
             'Ha_d0Box': None, 'H3a_d0': None},
    'eps2': {'H4a2': None, 'a2Box2': Z, 'H2a2Box': Z,
             'H2Lap': -(13 * D**2 + 6 * D - 16) / (D**2 - 1),
             'Ha_d0Box': None, 'H3a_d0': None},
    'eps3': {'H4a2': None, 'a2Box2': Z, 'H2a2Box': Z,
             'H2Lap': 2 * (D - 2) * (D + 2) * (D + 4) / (D**2 - 1),
             'Ha_d0Box': None, 'H3a_d0': None},
}
# None = the row is not listed in that table (Table I and III list only alpha, beta1, beta2, gamma1, gamma2)
TOTAL = {
    'H4a2': (D**7 - 29 * D**6 + 282 * D**5 - 540 * D**4 - 856 * D**3 + 224 * D**2 + 1664 * D + 3328)
            / (32 * (D - 2) ** 2 * (D + 1)),
    'a2Box2': Z,
    'H2a2Box': (D - 4) * (D**4 - 23 * D**3 + 124 * D**2 + 260 * D + 208) / (8 * (D - 2) ** 2 * (D + 1)),
    'H2Lap': (3 * D**5 - 3 * D**4 - 34 * D**3 + 96 * D**2 + 112 * D - 192) / ((D - 2) ** 2 * (D**2 - 1)),
    'Ha_d0Box': Z,
    'H3a_d0': (D - 4) * (D**4 - 23 * D**3 + 124 * D**2 + 356 * D + 400) / (8 * (D - 2) * (D + 1)),
}

# ------------------------------------------------------------ (124)-(127), units H^(D-4)/(4 pi)^(D/2)
d1 = Z
d2_leading = sp.Rational(7, 80)
d3_closed = (D**7 - 29 * D**6 + 282 * D**5 - 540 * D**4 - 856 * D**3 + 224 * D**2 + 1664 * D + 3328) * sp.gamma(D / 2) \
    / (2**11 * (D - 4) * (D - 3) * (D - 1) ** 2 * (D + 1))
d3_laurent = {-1: sp.Rational(3, 40), 0: sp.Rational(1021, 3600) - 3 * EulerGamma / 80}
d4_closed = (3 * D**5 - 3 * D**4 - 34 * D**3 + 96 * D**2 + 112 * D - 192) * sp.gamma(D / 2) \
    / (2**6 * (D - 4) * (D - 3) * (D - 1) ** 2 * (D**2 - 1))
d4_laurent = {-1: sp.Rational(2, 9), 0: sp.Rational(-59, 540) - EulerGamma / 9}

# ------------------------------------------------------------ (123), p. 17
EQ123 = {
    'sign_d_terms': -1,              # -i kappa^2 a^2 (d1 Box^2 + d2 H^2 Box + d3 H^4 + d4 H^2 nabla^2/a^2) delta^D
    'sign_table_IV': +1,             # + Table IV
    'four_point_coef': 2,            # + 2 i kappa^2 H^4 a^2/(16 pi^2) delta^4
    'd0_term_coef': sp.Rational(9, 40),   # + (9 i kappa^2/40)(H^3 a/16 pi^2) d_0 delta^4
}
# ------------------------------------------------------------ (128)
EQ128 = 'c_i = -d_i + Delta c_i'
