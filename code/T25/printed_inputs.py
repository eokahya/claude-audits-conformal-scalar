"""
printed_inputs.py -- T25 (Paper B: cross local terms, Tables VII-IX and the cross d1-d5).

Purpose
    Every PRINTED input used by task T25, as sympy objects, with its source.
    Nothing in this file is derived.  The targets of T25 (eq. (158), Tables VII-IX,
    (159), (160)-(164)) are NOT here; they are in printed_targets.py and are used
    only for the comparison after the derivation.

Source
    Paper B = S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3 (margin stamp
    "v3 [gr-qc] 6 Aug 2017", title page dated 24 Sep 2018).  All values were read
    from 300-600 dpi renders of the PDF pages (not from pdftotext).

Conventions used to store the inputs
    K   = H^(2D-4) pi^(-D) Gamma(D/2-1)^2  (the common factor of every Total, Tables XXI-XXXI)
    N   = i H^(-D) pi^(D/2) / ((D-4)(D-3) Gamma(D/2) 4^(D/2))   (prefactor of the local parts of (145)-(146))
    The divergent part of each Total is stored as
        f_X  >  K * [ p_X (1/y)^(D-1) + q_X (1/y)^(D-2) ] ,
    and the finite part as phi_X * H^4/pi^4 * (1/y)  (not needed by T25; kept for T26).

Note (sequential pass): derived.py builds its inputs from TOTALS, KAPPA_TILDE_OVER_KAPPA and OPERATORS; default_inputs()
keeps the first-draft dictionary format and is no longer used.

Run:  python3 printed_inputs.py   (prints the table of inputs; < 1 s)
"""
import sympy as sp

D = sp.symbols('D')
H = sp.symbols('H', positive=True)

SOURCE = "Paper B, arXiv:1704.05880v3"

# ---------------------------------------------------------------------------
# kappa-tilde from (19), p. 4:  kappa~ = (D-2)/(8(D-1)) * kappa
# ---------------------------------------------------------------------------
KAPPA_TILDE_OVER_KAPPA = (D - 2) / (8 * (D - 1))
KAPPA_TILDE_SRC = SOURCE + ", eq. (19), p. 4"

# ---------------------------------------------------------------------------
# Common factor of the Totals and prefactor of the local parts
# ---------------------------------------------------------------------------
K_TOTALS = H**(2*D - 4) * sp.pi**(-D) * sp.gamma(D/2 - 1)**2
N_LOCAL = sp.I * H**(-D) * sp.pi**(D/2) / ((D - 4) * (D - 3) * sp.gamma(D/2) * 4**(D/2))

# ---------------------------------------------------------------------------
# Local parts of (145) and (146), p. 20 (exact in D):
#   (1/y)^(D-2)  ->  N * 16 (D-2) * delta^D / a^D
#   (1/y)^(D-1)  ->  N * { 8/(D-2) * Box/H^2  - 8 } * delta^D / a^D
# stored as: LOCAL_145 = coefficient of N delta/a^D;
#            LOCAL_146 = (coefficient of N H^-2 Box(delta/a^D), coefficient of N delta/a^D)
# ---------------------------------------------------------------------------
LOCAL_145 = 16 * (D - 2)
LOCAL_146 = (8 / (D - 2), sp.Integer(-8))
LOCAL_SRC = SOURCE + ", eqs. (145)-(146), p. 20 (local parts only)"

# ---------------------------------------------------------------------------
# Identities (148)-(150), p. 21, as printed.  Coefficients of the operators acting on
# delta^D(x-x') after multiplying by a^(2-n) (148, 149) [weights: every structure has
# mass dimension 4 once the H's are included].
#   (148)  Box a^n delta = ( a^n Box - [n^2+n(D-1)] H^2 a^n - 2 n H a^(n-1) d0 ) delta
#   (149)  Box^2 a^n delta = ( a^n Box^2 - 2n[3n+(D-1)] H^2 a^n Box - 4 n H a^(n-1) d0 Box
#                              + 4 n^3 H^3 a^(n-1) d0 + 4 n(n-1) H^2 a^(n-2) Lap
#                              + n^2 [n+(D-1)]^2 H^4 a^n ) delta
#   (150)  Box a^n d0 delta = a^n ( Box - n[n+(D-1)] H^2 - 2 n H a^(-1) d0 ) d0 delta
# Structure keys (operator acting on delta^D(x-x')):
#   'a2Box2' = a^2 Box^2,  'H2a2Box' = H^2 a^2 Box,  'Ha_d0Box' = H a d0 Box,
#   'H2Lap' = H^2 Lap,     'H3a_d0' = H^3 a d0,      'H4a2' = H^4 a^2,
#   'LapBox' = Lap Box,    'Hainv_Lapd0' = H a^-1 Lap d0
# ---------------------------------------------------------------------------
def H2_B1_148(n):
    """H^2 * a^(2-n) Box(a^n delta), from printed (148)."""
    return {'H2a2Box': sp.Integer(1), 'H4a2': -(n**2 + n*(D - 1)), 'H3a_d0': -2*n}


def B2_149(n):
    """a^(2-n) Box^2(a^n delta), from printed (149)."""
    return {'a2Box2': sp.Integer(1), 'H2a2Box': -2*n*(3*n + (D - 1)), 'Ha_d0Box': -4*n,
            'H3a_d0': 4*n**3, 'H2Lap': 4*n*(n - 1), 'H4a2': n**2*(n + (D - 1))**2}


def LapB1_148(n):
    """a^(-n) Lap Box(a^n delta) = Lap (Box - n(n+D-1)H^2 - 2nH a^-1 d0) delta, from (148)."""
    return {'LapBox': sp.Integer(1), 'H2Lap': -(n**2 + n*(D - 1)), 'Hainv_Lapd0': -2*n}


IDENTITY_SRC = SOURCE + ", eqs. (148)-(150), p. 21"

# ---------------------------------------------------------------------------
# External operators (90)-(100), p. 12.  Each operator is a sum of terms
#   c * a^p * a'^r * [Dop]  with Dop in {Box2, H2Box, H4, LapBox, H2Lap, Lap2}
# stored as (Dop, [(c, p, r), ...]).
#   alpha  = (aa')^(D/2+1) Box^2                 beta1 = (aa')^(D/2+1) H^2 Box
#   beta2  = (aa')^(D/2) (a^2+a'^2) H^2 Box      gamma1 = (aa')^(D/2+1) H^4
#   gamma2 = (aa')^(D/2) (a^2+a'^2) H^4          gamma3 = (aa')^(D/2) (a+a')^2 H^4
#   delta  = (aa')^(D/2-1) (a^2+a'^2) Lap Box    eps1 = (aa')^(D/2) H^2 Lap
#   eps2   = (aa')^(D/2-1) (a^2+a'^2) H^2 Lap    eps3 = (aa')^(D/2-1) (a+a')^2 H^2 Lap
#   zeta   = (aa')^(D/2-1) Lap^2
# (Table XXVII's header adds an H^2 to delta; (96) does not.  delta has no divergent
#  Total, so this does not matter for T25.)
# ---------------------------------------------------------------------------
h = D / 2
OPERATORS = {
    'alpha':  ('Box2',   [(1, h + 1, h + 1)]),
    'beta1':  ('H2Box',  [(1, h + 1, h + 1)]),
    'beta2':  ('H2Box',  [(1, h + 2, h), (1, h, h + 2)]),
    'gamma1': ('H4',     [(1, h + 1, h + 1)]),
    'gamma2': ('H4',     [(1, h + 2, h), (1, h, h + 2)]),
    'gamma3': ('H4',     [(1, h + 2, h), (2, h + 1, h + 1), (1, h, h + 2)]),
    'delta':  ('LapBox', [(1, h + 1, h - 1), (1, h - 1, h + 1)]),
    'eps1':   ('H2Lap',  [(1, h, h)]),
    'eps2':   ('H2Lap',  [(1, h + 1, h - 1), (1, h - 1, h + 1)]),
    'eps3':   ('H2Lap',  [(1, h + 1, h - 1), (2, h, h), (1, h - 1, h + 1)]),
    'zeta':   ('Lap2',   [(1, h - 1, h - 1)]),
}
OPERATORS_SRC = SOURCE + ", eqs. (90)-(100), p. 12"

# ---------------------------------------------------------------------------
# Totals of Tables XXI-XXXI, pp. 37-44 ("Total for f_X(y)").
# (p_X, q_X, phi_X):  f_X > K [p (1/y)^(D-1) + q (1/y)^(D-2)] + phi H^4/pi^4 (1/y)
# ---------------------------------------------------------------------------
TOTALS = {
    'alpha':  (sp.Integer(0), sp.Integer(0), sp.Integer(0)),                       # XXI p. 37: "0."
    'beta1':  (sp.Integer(0), -(D - 1)/2, -sp.Rational(3, 2)),                     # XXII p. 37
    'beta2':  (-(D - 2)**2/8, -(D/2 - 1)*(D/2)*(D - 1)/16, sp.Integer(0)),        # XXIII p. 37 ("+0 1/y")
    'gamma1': (-(D**2 + 3*D + 1)*(D/2 - 1)**2/2,
               -(D - 2)*(D**4 + 5*D**3 - 57*D**2 - 162*D + 348)/64,
               sp.Rational(3, 32)),                                                  # XXIV p. 38
    'gamma2': ((D**2 + 6*D - 2)*(D/2 - 1)**2/8,
               (D - 2)*(D**4 - 3*D**3 + 4*D**2 - 212*D - 304)/256,
               sp.Integer(0)),                                                       # XXV p. 39
    'gamma3': ((D**2 + 4*D - 10)*(D/2 - 1)**2/8,
               (D - 2)*(D**4 + 25*D**3 - 204*D**2 + 372*D - 192)/256,
               sp.Integer(0)),                                                       # XXVI p. 40
    'delta':  (sp.Integer(0), sp.Integer(0), -sp.Rational(1, 16)),                 # XXVII p. 41
    'eps1':   (sp.Integer(0), -(D - 2)*(D - 6)/16, sp.Integer(0)),                 # XXVIII p. 42
    'eps2':   (sp.Integer(0), -D*(D - 8)*(D - 2)/(64*(D - 1)), sp.Rational(3, 4)), # XXIX p. 43
    'eps3':   (sp.Integer(0), -(D - 2)*(D**3 - 3*D**2 + 22*D - 16)/(64*(D - 3)*(D - 1)),
               sp.Rational(9, 8)),                                                   # XXX p. 43
    'zeta':   (sp.Integer(0), sp.Integer(0), -sp.Rational(1, 16)),                 # XXXI p. 44
}
TOTALS_SRC = {
    'alpha': SOURCE + ", Table XXI Total, p. 37",
    'beta1': SOURCE + ", Table XXII Total, p. 37",
    'beta2': SOURCE + ", Table XXIII Total, p. 37",
    'gamma1': SOURCE + ", Table XXIV Total, p. 38",
    'gamma2': SOURCE + ", Table XXV Total, p. 39",
    'gamma3': SOURCE + ", Table XXVI Total, p. 40",
    'delta': SOURCE + ", Table XXVII Total, p. 41",
    'eps1': SOURCE + ", Table XXVIII Total, p. 42",
    'eps2': SOURCE + ", Table XXIX Total, p. 43",
    'eps3': SOURCE + ", Table XXX Total, p. 43",
    'zeta': SOURCE + ", Table XXXI Total, p. 44",
}

# ---------------------------------------------------------------------------
# Other printed inputs (statements)
# ---------------------------------------------------------------------------
LOCAL_CROSS_108 = sp.Integer(0)           # (108), p. 14: -i M^2_{3pt cross, loc} = 0
LOG_112_HAS_LOCAL_PART = False            # (112), p. 14: only F, yF', Lap F, Lap I[F] at D=4 -> integrable, no delta
OTHER_SRC = SOURCE + ", eqs. (108) and (112), p. 14"

# Counterterm vertices (131)-(136), pp. 18-19, as structures (coefficient of i c_k kappa^2):
COUNTERTERM_VERTICES = {
    'c1': {'a2Box2': 1, 'H2a2Box': D - 2, 'Ha_d0Box': 2*(D - 2)},   # (132)
    'c2': {'H2a2Box': 1},                                          # (133)
    'c3': {'H4a2': 1},                                             # (134)
    'c4': {'H2Lap': 1},                                            # (136)
}
COUNTERTERM_SRC = SOURCE + ", eqs. (131)-(136), pp. 18-19"


def default_inputs():
    """Dictionary of the printed inputs in the format expected by derived.assemble()."""
    return {
        'totals': {X: (v[0], v[1]) for X, v in TOTALS.items()},
        'local_145': LOCAL_145,
        'local_146': LOCAL_146,
        'K': K_TOTALS,
        'N': N_LOCAL,
        'operators': OPERATORS,
        'H2B1': H2_B1_148,
        'B2': B2_149,
        'LapB1': LapB1_148,
        'kappa_ratio': KAPPA_TILDE_OVER_KAPPA,
        'sign': 1,              # +1: -iM^2_cross > +kappa~^2 Sum X f_X (tables, (158), (159)); -1: (130) literally
    }


if __name__ == '__main__':
    print("T25 printed inputs (%s)" % SOURCE)
    print("kappa~/kappa =", KAPPA_TILDE_OVER_KAPPA, " [", KAPPA_TILDE_SRC, "]")
    print("K =", K_TOTALS)
    print("N =", N_LOCAL)
    print("local part of (1/y)^(D-2): N * (%s) * delta/a^D" % sp.factor(LOCAL_145))
    print("local part of (1/y)^(D-1): N * { (%s) Box/H^2 + (%s) } delta/a^D" % LOCAL_146)
    print("Totals (p_X, q_X, phi_X):")
    for X, (p, q, ph) in TOTALS.items():
        print("  %-7s p = %-40s q = %-55s phi = %s   [%s]" % (X, sp.factor(p), sp.factor(q), ph, TOTALS_SRC[X]))
    print("(148) H^2 B1(n):", H2_B1_148(sp.Symbol('n')))
    print("(149) B2(n):", B2_149(sp.Symbol('n')))
    print("Counterterm vertices:", COUNTERTERM_VERTICES)
