"""printed_inputs.py -- every printed input used by T31, as sympy objects, with its source.

Purpose
    Single place for the PRINTED inputs of task T31 (Paper C result Tables VIII-X and Appendix E).
    Nothing here is derived.  All values were read from 200-500 dpi renders of
        Paper C = S. Boran, E. O. Kahya, S. Park, arXiv:1708.01831v3 (10 Jul 2018)
                  = Phys. Rev. D 96, 105003 (2017), and
        Erratum = Phys. Rev. D 98, 029903(E) (2018).
    arXiv v3 already contains the Erratum items 3 (Appendix-A sentence, Table III header and first
    row) and 4 (captions of Tables VIII-X with (4 pi)^4).

Contents
    ROWS        rows of Tables I, II, III without nabla^2 (p. 10-11), as
                  (row number, operator label, E, N, {'lnx/x': alpha, '1/x': beta, 'Laa/x': gamma})
                with E = '33' for (aa')^3 and '22' for (aa')^2 (a^2 + a'^2), N the power of Box/H^2 in
                the external operator written as H^4 (Box/H^2)^N, and 'Laa/x' = ln(aa')/x.
    ROW1_III_PRE_ERRATUM   the first row of Table III before Erratum item 3 (2 ln x/x); it is still
                printed in the first column of Table X of v3.
    KEY         Tables IV-VII (p. 12-13): S_K[f] = -(i H^4/16 pi^2) int d^4x' a'^K {f(y++/4)-f(y+-/4)},
                printed leading terms (H = 1, La = ln a).  The printed remainders are in KEY_REMAINDER.
    WEIGHT      Appendix-A sentence of v3 (= Erratum item 3): Table I in units of
                kt^2 = ((D-2)/(8(D-1)))^2 kappa^2, Table III in units of ktt^2 = (D-2)/(8(D-1)) kappa^2,
                Table II in units of kappa^2.
    BOX_OP      Eq. (47) (p. 7):  Box/H^2 -> -[a^2 d_a^2 + 4 a d_a + k^2/(a^2 H^2)].
    EQ54, EQ55  the simplification (54) and the generic source term (55) (p. 7), as strings and
                as the sympy prefactor of (55).
    CAPTION     caption of Tables VIII-X in v3 and the column unit; ERRATUM4: the published caption
                of Tables VIII and X had (4 pi)^2 (Erratum item 4).

Expected result: no output when imported; running it prints a short listing.
Runtime: < 1 s.
"""
import sympy as sp

a, La, D, k, H = sp.symbols('a L_a D k H', positive=True)   # La stands for ln(a)
R = sp.Rational

SOURCE = {
    'ROWS':   'Paper C v3, Appendix A, Tables I (p. 10), II and III (p. 11); rows without nabla^2',
    'KEY':    'Paper C v3, Appendix B, Tables IV-VI (p. 12) and VII (p. 13)',
    'WEIGHT': 'Paper C v3, Appendix A, first sentence (p. 10) = Erratum item 3',
    'BOX_OP': 'Paper C v3, Eq. (47) (p. 7)',
    'EQ54':   'Paper C v3, Eq. (54) (p. 7)',
    'EQ55':   'Paper C v3, Eq. (55) (p. 7)',
    'EQ12':   'Paper C v3, Eq. (12) (p. 3)',
    'CAPTION': 'Paper C v3, Appendix D, captions and column headers of Tables VIII-X (p. 14-15)',
    'ERRATUM4': 'Erratum PRD 98, 029903(E), item 4 (p. 029903-2)',
}

# ---------------------------------------------------------------------------------------------
# Tables I-III, rows without nabla^2
# ---------------------------------------------------------------------------------------------
OPS = {
    1: ("(aa')^3 Box^3/H^2", '33', 3),
    2: ("(aa')^3 Box^2", '33', 2),
    3: ("(aa')^3 H^2 Box", '33', 1),
    4: ("(aa')^3 H^4", '33', 0),
    5: ("(aa')^2 (a^2+a'^2) Box^3/H^2", '22', 3),
    6: ("(aa')^2 (a^2+a'^2) Box^2", '22', 2),
    7: ("(aa')^2 (a^2+a'^2) H^2 Box", '22', 1),
    8: ("(aa')^2 (a^2+a'^2) H^4", '22', 0),
}

_COEF = {
    'I': {   # Table I, conformal, units kt^2 H^4/(4 pi)^4
        1: {'lnx/x': R(9, 5)},
        2: {'lnx/x': 9, '1/x': -R(21, 5)},
        3: {'lnx/x': -R(267, 5), '1/x': 51},
        4: {'lnx/x': R(258, 5), '1/x': -R(549, 5)},
        5: {'lnx/x': -R(9, 10)},
        6: {'lnx/x': -R(99, 10), '1/x': -R(9, 10)},
        7: {'lnx/x': 36, '1/x': -R(51, 2)},
        8: {'lnx/x': -R(108, 5), '1/x': R(174, 5)},
    },
    'II': {  # Table II, kinetic, units kappa^2 H^4/(4 pi)^4
        1: {'lnx/x': R(1, 3)},
        2: {'lnx/x': -R(3, 2)},
        3: {'lnx/x': 25, '1/x': -R(3, 2)},
        4: {'lnx/x': -44, '1/x': -26, 'Laa/x': -30},
        5: {'lnx/x': -R(1, 6)},
        6: {'lnx/x': R(7, 6), '1/x': -R(1, 6)},
        7: {'lnx/x': R(1, 3), '1/x': R(5, 6)},
        8: {'lnx/x': -4, '1/x': -R(7, 2)},
    },
    'III': {  # Table III (v3, after Erratum item 3), cross, units ktt^2 H^4/(4 pi)^4
        1: {},
        2: {'lnx/x': -27},
        3: {'lnx/x': -378, '1/x': -59},
        4: {'lnx/x': 608, '1/x': -436},
        5: {'lnx/x': 1},
        6: {'lnx/x': -28, '1/x': 1},
        7: {'lnx/x': 178, '1/x': -26},
        8: {'lnx/x': -252, '1/x': -66},
    },
}
ROW1_III_PRE_ERRATUM = {'lnx/x': 2}   # Table III row 1 before Erratum item 3; still in Table X col. 1

# result table <-> input table
RESULT_OF = {'VIII': 'I', 'IX': 'II', 'X': 'III'}


def rows(table):
    """list of (n, label, E, N, coef) for input table 'I', 'II' or 'III'"""
    out = []
    for n in range(1, 9):
        lab, E, N = OPS[n]
        out.append((n, lab, E, N, dict(_COEF[table][n])))
    return out


ROWS = {t: rows(t) for t in ('I', 'II', 'III')}

# ---------------------------------------------------------------------------------------------
# Tables IV-VII: S_K[f], printed leading terms (H = 1), and the printed remainders
# ---------------------------------------------------------------------------------------------
KEY = {
    (1, '1/x'): -1/(2*a),
    (1, 'lnx/x'): -La/(2*a) + R(5, 4)/a,
    (1, 'lnx'): -1/(4*a) + R(1, 18),
    (1, 'ln2x'): La/9 - R(1, 3) - La/(2*a) + R(5, 4)/a,
    (2, '1/x'): -1/a,
    (2, 'lnx/x'): -La/a + 3/a,
    (2, 'lnx'): R(1, 12) - 1/(2*a),
    (2, 'ln2x'): La/6 - R(19, 36) - La/a + 3/a,
    (3, '1/x'): -La/a + 1/a,
    (3, 'lnx/x'): -La**2/(2*a) + 2*La/a - 3/a + sp.pi**2/(3*a),
    (3, 'lnx'): R(1, 6) - La/(2*a) + 1/(4*a),
    (3, 'ln2x'): La/3 - R(11, 9) - La**2/(2*a) + 2*La/a - R(9, 4)/a + sp.pi**2/(3*a),
    (4, '1/x'): -R(1, 2),
    (4, 'lnx/x'): R(3, 4),
    (4, 'lnx'): La/6 - R(11, 36),
    (4, 'ln2x'): La**2/6 - R(8, 9)*La + R(7, 4) - sp.pi**2/9,
}
KEY_REMAINDER = {
    (1, '1/x'): 'O(1/a^2)', (1, 'lnx/x'): 'O(ln a/a^2)', (1, 'lnx'): 'O(1/a^2)', (1, 'ln2x'): 'O(1/a^2)',
    (2, '1/x'): 'O(1/a^2)', (2, 'lnx/x'): 'O(ln a/a^2)', (2, 'lnx'): 'O(1/a^2)', (2, 'ln2x'): 'O(ln a/a^2)',
    (3, '1/x'): 'O(1/a^2)', (3, 'lnx/x'): 'O(ln a/a^2)', (3, 'lnx'): 'O(1/a^2)', (3, 'ln2x'): 'O(ln a/a^2)',
    (4, '1/x'): 'O(1/a)', (4, 'lnx/x'): 'O(1/a)', (4, 'lnx'): 'O(1/a)', (4, 'ln2x'): 'O(ln a/a)',
}
# a-power through which the printed entry is complete (terms a^(-n) with n <= KEY_ORDER[K] are kept)
KEY_ORDER = {1: 1, 2: 1, 3: 1, 4: 0}

# ---------------------------------------------------------------------------------------------
# coupling weights (Appendix-A sentence of v3 = Erratum item 3)
# ---------------------------------------------------------------------------------------------
WEIGHT = {
    'I': ((D - 2)/(8*(D - 1)))**2,    # kt^2/kappa^2
    'II': sp.Integer(1),              # kappa^2/kappa^2
    'III': (D - 2)/(8*(D - 1)),       # ktt^2/kappa^2
}

# ---------------------------------------------------------------------------------------------
# operator (47); (12) for reference
# ---------------------------------------------------------------------------------------------
EQ12 = "nabla^2 = d_i d_i,   Box = a^-2 [ -d_0^2 - 2 a H d_0 + nabla^2 ]"
BOX_OP = "Box/H^2 -> -[ a^2 d_a^2 + 4 a d_a + k^2/(a^2 H^2) ]"


def box_over_H2(f, keep_k2=False):
    """Eq. (47) acting on a function of a (La = ln a is treated through d/da La = 1/a)."""
    def d_a(g):
        return sp.diff(g, a) + sp.diff(g, La)/a
    out = -(a**2*d_a(d_a(f)) + 4*a*d_a(f))
    if keep_k2:
        out += -k**2/(a**2*H**2)*f
    return sp.expand(out)


# ---------------------------------------------------------------------------------------------
# (54), (55), captions
# ---------------------------------------------------------------------------------------------
EQ54 = ("-(1/a^2) int deta' int d^3x' M1^2(x;x') u0(eta',k) e^{ik(x'-x)} "
        "--> -(u0(0,k)/a^2) int deta' int d^3x' M1^2(x;x')")
EQ55 = ("-u0(0,k) (i H^8 a^(4-K)/(4 pi)^4) (Box/H^2)^N int_{eta_i}^0 deta' a'^K int d^3x' "
        "{ f(y++/4) - f(y+-/4) }")
u0 = sp.Symbol('u0', positive=True)
EQ55_PREFACTOR = -u0*sp.I*H**8/(4*sp.pi)**4          # times a^(4-K) (Box/H^2)^N int ...
KEY_HEADER_PREFACTOR = -sp.I*H**4/(16*sp.pi**2)      # Tables IV-VII:  S_K = this * int d^4x' a'^K Delta f
TABLE_I_III_HEADER = {'I': 'kt^2 H^4/(4 pi)^4', 'II': 'kappa^2 H^4/(4 pi)^4', 'III': 'ktt^2 H^4/(4 pi)^4'}

CAPTION = {
    'v3': "-(u(0,k)/a^2) (i H^8/(4 pi)^4) int d^4x' (Ext. opr) x [f(y++/4) - f(y+-/4)]",
    'v3_power_of_4pi': 4,               # Tables VIII, IX and X in v3
    'column_unit': "u(0,k) x H^4/(4 pi)^2",
    'column_power_of_4pi': 2,
}
ERRATUM4 = {'published_power_of_4pi_VIII_X': 2, 'corrected_power_of_4pi': 4}

if __name__ == '__main__':
    for t in ('I', 'II', 'III'):
        print(f"Table {t} ({TABLE_I_III_HEADER[t]}), weight {WEIGHT[t]} -> {WEIGHT[t].subs(D, 4)} at D=4")
        for (n, lab, E, N, c) in ROWS[t]:
            print(f"   {n}  {lab:32s} E={E} N={N}  {c}")
    print("Tables IV-VII (printed leading terms):")
    for key, v in KEY.items():
        print(f"   S_{key[0]}[{key[1]}] = {v}  + {KEY_REMAINDER[key]}")
    print("(47):", BOX_OP)
    print("(55):", EQ55)
    print("caption v3:", CAPTION['v3'], "| column:", CAPTION['column_unit'])
    print("Erratum item 4:", ERRATUM4)
