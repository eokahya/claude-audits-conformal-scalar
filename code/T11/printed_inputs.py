"""printed_inputs.py -- every printed INPUT used by task T11, as SymPy objects, with its source.

Task T11 (Paper A: local divergent terms, Tables I-III, d1-d4 and the finite d_0 delta^4 term).
Paper A = S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2 (PDF compiled 8 Nov 2018).  Page numbers
refer to that PDF.  Nothing in this file is a target of T11; the printed targets are in printed_targets.py.

Contents
  D, H, KAPPA, KT                         symbols (KT = kappa-tilde)
  KT2_OVER_K2                             (19): kappa-tilde = (D-2) kappa / (8(D-1))            [p. 4]
  TOTALS_PRINTED                          'Total for f_X(y)' of Tables IX-XIX, as printed         [pp. 22-27]
  normalized_totals(totals)               the same, divided by H^(2D-4) pi^(-D) Gamma(D/2-1)^2
  LOCAL_FACTOR                            common factor L of the local parts of (112)-(114)      [p. 13]
  LOCAL_112, LOCAL_113, LOCAL_114_PRINTED, LOCAL_114_DIMFIX
                                          local parts, as polynomials in B = Box/H^2 acting on delta^D/a^D
  BOX1(n), BOX2(n)                        (115), (116) as printed: Box^k a^n delta = sum_j c_j(n) S_j delta [p. 14]
  OPERATORS                               external operators (80)-(90)                            [p. 10]
  SIGN_91                                 the overall sign of (91): -kappa-tilde^2 (aa')^(D/2-1) {...}  [p. 10]
  FOUR_POINT_59                           (59), last line, and the first-line data                 [p. 8]
  COUNTERTERM_VERTICES                    (94)-(96), (103) and the Lagrangians (93), (102)        [pp. 11-12]
  INPUTS                                  the dictionary consumed by derived.assemble()
  TOTALS_CORRECTED, TOTALS_V5B, CORRECTED_INPUTS, V5B_INPUTS, CORRECTED_VERTICES
                                          ledger-corrected inputs of the sequential pass (NOT printed; see the
                                          section LEDGER CORRECTIONS at the end, with sources)

Conventions (T11, assumption/convention tags in the chapter):
  * Table entries are coefficients in the unit  U' = H^(D-4) Gamma(D/2) / ((4 pi)^(D/2) (D-4)(D-3)),
    times i (and times kappa-tilde^2 in the printed headers).
  * Structures (all acting on delta^D(x-x'), all a's are a(eta) of the point x, standing to the left):
      'H4a2'     = H^4 a^2 delta            (Table I)
      'a2Box2'   = a^2 Box^2 delta          (Table II, col. 1)
      'H2a2Box'  = H^2 a^2 Box delta        (Table II, col. 2)
      'H2Lap'    = H^2 nabla^2 delta        (Table II, col. 3)
      'Ha_d0Box' = H a d_0 Box delta        (Table III, col. 1)
      'H3a_d0'   = H^3 a d_0 delta          (Table III, col. 2)
"""
import sympy as sp

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
KAPPA = sp.Symbol('kappa', positive=True)
Y = sp.Symbol('y', positive=True)

# ---------------------------------------------------------------- (19), p. 4
KT = (D - 2) * KAPPA / (8 * (D - 1))          # kappa-tilde
KT2_OVER_K2 = sp.simplify((KT / KAPPA) ** 2)  # (D-2)^2 / (64 (D-1)^2)

# ---------------------------------------------------------------- Tables IX-XIX, 'Total for f_X(y)'
G1 = sp.gamma(D / 2 - 1)
G0 = sp.gamma(D / 2)
NORM = H ** (2 * D - 4) * sp.pi ** (-D) * G1 ** 2   # normalization used for assembly


def _tot(cD=0, cD1=0, cD2=0, fin=0):
    """Printed total = cD (1/y)^D + cD1 (1/y)^(D-1) + cD2 (1/y)^(D-2) + fin*(H^4/pi^4)(1/y) (D=4 part)."""
    return {'D': cD, 'D-1': cD1, 'D-2': cD2, 'fin': fin}


TOTALS_PRINTED = {
    # Table IX, p. 22
    'alpha': _tot(cD2=-(D + 2) * (D + 4) * H ** (2 * D - 4) * sp.pi ** (-D) * G1 ** 2 / (128 * (D - 2) * (D + 1)),
                  fin=sp.Rational(-3, 32)),
    # Table X, p. 22
    'beta1': _tot(cD2=(D - 1) * (D + 2) * (D + 4) * H ** (2 * D - 4) * sp.pi ** (-D) * G1 ** 2 / (128 * (D + 1)),
                  fin=sp.Rational(9, 16)),
    # Table XI, p. 22
    'beta2': _tot(cD2=-(D - 2) * (D + 2) * (D + 4) * H ** (2 * D - 4) * sp.pi ** (-D) * G1 ** 2 / (256 * (D + 1)),
                  fin=sp.Rational(-3, 16)),
    # Table XII, p. 23  (note: the (1/y)^(D-2) term is printed with Gamma(D/2)^2)
    'gamma1': _tot(
        cD=(D - 20) * (D - 2) * (D - 1) * D * (D + 2) * H ** (2 * D - 4) * sp.pi ** (-D) * G1 ** 2 / (32 * (D + 1)),
        cD1=(D - 2) * (D**5 - 35 * D**4 + 72 * D**3 - 100 * D**2 - 320 * D + 256)
            * H ** (2 * D - 4) * sp.pi ** (-D) * G1 ** 2 / (256 * (D + 1)),
        cD2=(D**7 - 51 * D**6 + 240 * D**5 + 532 * D**4 - 5008 * D**3 + 7072 * D**2 + 1472 * D - 5632)
            * H ** (2 * D - 4) * sp.pi ** (-D) * G0 ** 2 / (1024 * (D - 2) ** 2 * (D + 1)),
        fin=sp.Rational(-27, 16)),
    # Table XIII, p. 24
    'gamma2': _tot(
        cD=3 * (D - 2) * D * (D**2 + D - 2) * H ** (2 * D - 4) * sp.pi ** (-D) * G1 ** 2 / (8 * (D + 1)),
        cD1=(D - 2) * (D**4 + 18 * D**3 - 17 * D**2 + 8 * D + 8) * H ** (2 * D - 4) * sp.pi ** (-D) * G1 ** 2
            / (64 * (D + 1)),
        cD2=-(D**7 - 55 * D**6 + 536 * D**5 - 2424 * D**4 + 4916 * D**3 - 1840 * D**2 - 5552 * D + 4544)
            * H ** (2 * D - 4) * sp.pi ** (-D) * G1 ** 2 / (1024 * (D - 2) * (D + 1)),
        fin=sp.Rational(3, 16)),
    # Table XIV, p. 24 (no divergent part)
    'gamma3': _tot(fin=sp.Rational(3, 16)),
    # Table XV, p. 25 (no divergent part)
    'delta': _tot(fin=sp.Rational(1, 32)),
    # Table XVI, p. 25
    'eps1': _tot(cD2=(D**4 + 12 * D**3 - 24 * D**2 - 20 * D + 16) * H ** (2 * D - 4) * sp.pi ** (-D) * G1 ** 2
                 / (64 * (D**2 - 1)),
                 fin=sp.Rational(27, 32)),
    # Table XVII, p. 26
    'eps2': _tot(cD2=-(D - 2) * (13 * D**2 + 6 * D - 16) * H ** (2 * D - 4) * sp.pi ** (-D) * G1 ** 2
                 / (128 * (D**2 - 1))),
    # Table XVIII, p. 26 (printed with Gamma(D/2)^2)
    'eps3': _tot(cD2=(D + 2) * (D + 4) * H ** (2 * D - 4) * sp.pi ** (-D) * G0 ** 2 / (32 * (D**2 - 1)),
                 fin=sp.Rational(-1, 16)),
    # Table XIX, p. 27
    'zeta': _tot(),
}


def normalized_totals(totals):
    """Divide the divergent coefficients by H^(2D-4) pi^(-D) Gamma(D/2-1)^2 -> rational functions of D."""
    out = {}
    for X, t in totals.items():
        out[X] = {}
        for k in ('D', 'D-1', 'D-2'):
            out[X][k] = sp.factor(sp.simplify(sp.gammasimp(t[k] / NORM)))
        out[X]['fin'] = t['fin']
    return out


# ---------------------------------------------------------------- (112)-(114), p. 13: local parts
# (1/y)^p  ->  LOCAL_FACTOR * P_p(B) [delta^D(x-x')/a^D] + nonlocal,  B = Box/H^2 acting on delta^D/a^D
LOCAL_FACTOR = sp.I * H ** (-D) * sp.pi ** (D / 2) / ((D - 4) * (D - 3) * sp.gamma(D / 2) * 4 ** (D / 2))
LOCAL_112 = {0: 16 * (D - 2)}                                      # (1/y)^(D-2)
LOCAL_113 = {1: 8 / (D - 2), 0: -8}                               # (1/y)^(D-1)
# (114) as printed: {4/((D-2)(D-1)D) Box^2/H^2 - 4/((D-1)D) Box/H^2}: the first term has dimension
# Box^2/H^2 (mass^2), inconsistent with the second; recorded literally (key 'Box2/H2').
LOCAL_114_PRINTED = {'Box2/H2': 4 / ((D - 2) * (D - 1) * D), 'Box/H2': -4 / ((D - 1) * D)}
# dimensionally consistent reading Box^2/H^4 (the only one that fits Table II):
LOCAL_114_DIMFIX = {2: 4 / ((D - 2) * (D - 1) * D), 1: -4 / ((D - 1) * D)}


# ---------------------------------------------------------------- (115), (116), p. 14 (as printed)
def BOX1(n):
    """(115): Box a^n delta = (a^n Box - [n^2+n(D-1)] H^2 a^n - 2n H a^(n-1) d_0) delta.
    Keys: (H power, a power relative to a^n, operator)."""
    return {(0, 0, 'Box'): sp.Integer(1),
            (2, 0, '1'): -(n**2 + n * (D - 1)),
            (1, -1, 'd0'): -2 * n}


def BOX2(n):
    """(116): Box^2 a^n delta = (a^n Box^2 - 2n[3n+(D-1)] H^2 a^n Box - 4n H a^(n-1) d_0 Box
    + 4 n^3 H^3 a^(n-1) d_0 + 4n(n-1) H^2 a^(n-2) nabla^2 + n^2 [n+(D-1)]^2 H^4 a^n) delta."""
    return {(0, 0, 'Box2'): sp.Integer(1),
            (2, 0, 'Box'): -2 * n * (3 * n + (D - 1)),
            (1, -1, 'd0Box'): -4 * n,
            (3, -1, 'd0'): 4 * n**3,
            (2, -2, 'Lap'): 4 * n * (n - 1),
            (4, 0, '1'): n**2 * (n + (D - 1)) ** 2}


# ---------------------------------------------------------------- (80)-(90), p. 10
# each operator: list of terms (coef, p, q, j, l, h)  meaning  coef * a^p a'^q H^h Box^j (nabla^2)^l,
# all factors of a, a' to the left; Box and nabla^2 act on x only.
OPERATORS = {
    'alpha':  [(1, 2, 2, 2, 0, 0)],                                    # (80) (aa')^2 Box^2
    'beta1':  [(1, 2, 2, 1, 0, 2)],                                    # (81) (aa')^2 H^2 Box
    'beta2':  [(1, 3, 1, 1, 0, 2), (1, 1, 3, 1, 0, 2)],                # (82) aa'(a^2+a'^2) H^2 Box
    'gamma1': [(1, 2, 2, 0, 0, 4)],                                    # (83) (aa')^2 H^4
    'gamma2': [(1, 3, 1, 0, 0, 4), (1, 1, 3, 0, 0, 4)],                # (84) aa'(a^2+a'^2) H^4
    'gamma3': [(1, 3, 1, 0, 0, 4), (2, 2, 2, 0, 0, 4), (1, 1, 3, 0, 0, 4)],  # (85) aa'(a+a')^2 H^4
    'delta':  [(1, 2, 0, 1, 1, 0), (1, 0, 2, 1, 1, 0)],                # (86) (a^2+a'^2) nabla^2 Box
    'eps1':   [(1, 1, 1, 0, 1, 2)],                                    # (87) aa' H^2 nabla^2
    'eps2':   [(1, 2, 0, 0, 1, 2), (1, 0, 2, 0, 1, 2)],                # (88) (a^2+a'^2) H^2 nabla^2
    'eps3':   [(1, 2, 0, 0, 1, 2), (2, 1, 1, 0, 1, 2), (1, 0, 2, 0, 1, 2)],  # (89) (a+a')^2 H^2 nabla^2
    'zeta':   [(1, 0, 0, 0, 2, 0)],                                    # (90) nabla^4
}

# ---------------------------------------------------------------- (91), p. 10
# -iM^2_3pt = SIGN_91 * kappa-tilde^2 (aa')^(D/2-1) sum_X X f_X(y)
SIGN_91 = -1

# ---------------------------------------------------------------- (59), p. 8
# last line: -iM^2_4pt = 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4(x-x')
FOUR_POINT_59 = {
    'coef_last_line': 2,  # coefficient of i kappa^2 H^4 a^2/(16 pi^2) delta^4
    'first_line_prefactor': 'i kappa-tilde^2/3',   # as printed (first line)
    'bracket_terms': [(1, 8), (sp.Rational(-1, 2), 20), (sp.Rational(-1, 2), -16), (sp.Rational(-3, 8), -32),
                      (sp.Rational(-1, 2), 16), (sp.Rational(1, 2), -8), (sp.Rational(1, 4), -8),
                      (sp.Rational(1, 8), 64), (sp.Rational(1, 4), -40), (sp.Rational(-1, 4), -16)],
}

# ---------------------------------------------------------------- (93)-(96), (102)-(103), pp. 11-12
# vertices i delta^2 Delta S_i / delta phi delta phi = + i c_i kappa^2 * structure
COUNTERTERM_VERTICES = {
    'c1': (+1, 'a2Box2'),     # (94) i c1 kappa^2 a^2 Box^2 delta^D
    'c2': (+1, 'H2a2Box'),    # (95) i c2 kappa^2 H^2 a^2 Box delta^D
    'c3': (+1, 'H4a2'),       # (96) i c3 kappa^2 H^4 a^2 delta^D
    'c4': (+1, 'H2Lap'),      # (103) i c4 kappa^2 H^2 nabla^2 delta^D
}
COUNTERTERM_LAGRANGIANS = {
    'DeltaL1': '1/2 c1 kappa^2 Box(phi) Box(phi) a^2',          # (93)
    'DeltaL2': '-1/2 c2 kappa^2 H^2 d_mu phi d^mu phi',          # (93) (flat contraction in the rescaled frame)
    'DeltaL3': '1/2 c3 kappa^2 H^4 phi^2 a^2',                   # (93)
    'DeltaL4': '-1/2 kappa^2 H^2 grad(phi).grad(phi)',           # (102) (c4 missing in print)
}

# ---------------------------------------------------------------- the dictionary used by derived.assemble
INPUTS = {
    'totals': normalized_totals(TOTALS_PRINTED),
    'local': {'D-2': LOCAL_112, 'D-1': LOCAL_113, 'D': LOCAL_114_DIMFIX},
    'box1': BOX1,
    'box2': BOX2,
    'operators': OPERATORS,
    'kt2_over_k2': KT2_OVER_K2,
    'sign91': SIGN_91,
    'norm91': 1,          # placeholder for a later correction of the (26)/(91) normalization (owner T04)
    'four_point': FOUR_POINT_59['coef_last_line'],
}

SOURCES = {
    'KT2_OVER_K2': 'Paper A (19), v2 p. 4',
    'TOTALS_PRINTED': 'Paper A Tables IX-XIX "Total for f_X(y)", v2 pp. 22-27',
    'LOCAL_112/113/114': 'Paper A (112)-(114), local (delta) parts, v2 p. 13',
    'BOX1/BOX2': 'Paper A (115)-(116), v2 p. 14',
    'OPERATORS': 'Paper A (80)-(90), v2 p. 10',
    'SIGN_91': 'Paper A (91), v2 p. 10',
    'FOUR_POINT_59': 'Paper A (59), v2 p. 8',
    'COUNTERTERM_VERTICES': 'Paper A (93)-(96), (102)-(103), v2 pp. 11-12',
}

# ================================================================ LEDGER CORRECTIONS (sequential pass)
# NOT printed inputs: the corrected inputs established by earlier tasks of the audit (corrections ledger).
#   T04-1  (26)/(91): -iM^2_3pt = -4 kappa-tilde^2 (aa')^(D/2-1) sum_X X f_X (printed -kappa-tilde^2; sign as printed)
#   T07-1 / T08  Table XVI (eps1) Total: (1/y)^(D-2) coefficient (D^4-12D^3+4D^2+24D-32)/(64(D^2-1)) U and
#          1/y coefficient -21/32 (printed (D^4+12D^3-24D^2-20D+16)/(64(D^2-1)) U and +27/32);
#          all other Totals as printed (T08; Table XII third term read literally with Gamma(D/2)^2, as T08 derived)
#   T09-1  local part of (114) with Box^2/H^4 (LOCAL_114_DIMFIX, already the default)
#   T10-3/T10-4  counterterm vertices V[P1] = S1+(D-2)S2+2(D-2)S5, V[P2] = S2+(D-2)S6 = H^2 d^2 delta (not used by assemble)
#   T10-6  insertion sign: counterterm vertices are ADDED to -iM^2 (A (128)-(129) correspond to subtraction)
#   T08-1  (resumed pass) the bracket of (66) vanishes identically for x != x' at D = 4: the CC-CC 3-point kernel has no
#          nonlocal part at D = 4 and the correct Table IV is zero pointwise (no numerical input of assemble() changes;
#          used in corrected_outputs() and confirmed exactly by check_bracket_D4.py)
# V5 = T08's corrected Totals (Table XVI corrected); V5B = T08's equivalent booking of the same correction in the
# gamma1/gamma2 rows (Table XVI as printed; T08 check_totals.py, variant V5b).  Units of all coefficients:
# H^(2D-4) pi^-D Gamma(D/2-1)^2 (= NORM), i.e. the output format of normalized_totals().
TOTALS_CORRECTED = normalized_totals(TOTALS_PRINTED)
TOTALS_CORRECTED['eps1'] = {'D': 0, 'D-1': 0,
                            'D-2': (D**4 - 12 * D**3 + 4 * D**2 + 24 * D - 32) / (64 * (D**2 - 1)),
                            'fin': sp.Rational(-21, 32)}
TOTALS_V5B = normalized_totals(TOTALS_PRINTED)
TOTALS_V5B['gamma1'] = {
    'D': (D - 2) * (D - 1) * (D**3 + 78 * D**2 - 56 * D - 192) / (32 * (D + 1)),
    'D-1': (D - 2) * (D**5 + 61 * D**4 - 360 * D**3 + 460 * D**2 + 320 * D - 512) / (256 * (D + 1)),
    'D-2': (D**7 + 45 * D**6 - 512 * D**5 + 2916 * D**4 - 11568 * D**3 + 13536 * D**2 + 9024 * D - 14336)
           / (4096 * (D + 1)),
    'fin': sp.Rational(-27, 16)}
TOTALS_V5B['gamma2'] = {
    'D': -(D - 2) * (D - 1) * (9 * D**2 - 8 * D - 24) / (8 * (D + 1)),
    'D-1': -(D - 2) * (11 * D**4 - 48 * D**3 + 59 * D**2 + 28 * D - 56) / (64 * (D + 1)),
    'D-2': -(13 * D**7 - 125 * D**6 + 662 * D**5 - 2784 * D**4 + 5948 * D**3 - 2416 * D**2 - 6704 * D + 5568)
           / (1024 * (D - 2) * (D + 1)),
    'fin': sp.Rational(3, 16)}

CORRECTED_INPUTS = dict(INPUTS, totals=TOTALS_CORRECTED, norm91=4)     # the corrected inputs (V5, T04-1)
V5B_INPUTS = dict(INPUTS, totals=TOTALS_V5B, norm91=4)                 # equivalent booking (cross-check only)

# corrected counterterm vertices (T10 corrected outputs), as coefficient vectors over the six table columns
CORRECTED_VERTICES = {
    'c1': {'a2Box2': 1, 'H2a2Box': D - 2, 'Ha_d0Box': 2 * (D - 2)},   # V[P1] = B (132)
    'c2': {'H2a2Box': 1, 'H3a_d0': D - 2},                            # V[P2] = H^2 d^2 delta (replaces A (95))
    'c3': {'H4a2': 1},                                                # (96)
    'c4': {'H2Lap': 1},                                               # (103)
}
LEDGER_SOURCES = {
    'norm91 = 4': 'ledger T04-1 (owner T04)',
    'TOTALS_CORRECTED[eps1]': 'ledger T07-1; T08 corrected outputs (Table XVI Total)',
    'TOTALS_CORRECTED (other operators)': 'T08 corrected outputs: printed Totals confirmed',
    'TOTALS_V5B': 'T08 check_totals.py variant V5b (equivalent booking), expected_output/check_totals.txt',
    'LOCAL_114_DIMFIX': 'ledger T09-1',
    'CORRECTED_VERTICES': 'ledger T10-3, T10-4; T10 corrected outputs (2)',
    'insertion sign': 'ledger T10-6 (vertices added)',
    'no nonlocal CC-CC part at D = 4': 'ledger T08-1 (owner T08); exact confirmation in check_bracket_D4.py',
}

if __name__ == '__main__':
    print('kappa-tilde^2/kappa^2 =', KT2_OVER_K2)
    nt = normalized_totals(TOTALS_PRINTED)
    for X in nt:
        print(X, {k: v for k, v in nt[X].items() if v != 0})
    print('\nLedger-corrected Totals (V5) that differ from the printed ones:')
    for X in TOTALS_CORRECTED:
        for k in ('D', 'D-1', 'D-2', 'fin'):
            if sp.simplify(TOTALS_CORRECTED[X][k] - nt[X][k]) != 0:
                print('  %s %s: corrected %s   printed %s' % (X, k, sp.factor(TOTALS_CORRECTED[X][k]), nt[X][k]))
    print('norm91 (corrected) =', CORRECTED_INPUTS['norm91'])
