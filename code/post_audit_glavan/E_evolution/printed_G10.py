# PROVENANCE: unchanged copy of code/G10/printed_G10.py of the audit (copied for task E of the post-audit comparison,
# code/post_audit_glavan/E_evolution). Only these comment lines were added; the code below is byte-identical.
"""printed_G10.py -- G10: the printed Paper C items used by G10, transcribed afresh for G10.

Purpose
    G10's own transcription (from 300-dpi renders of arXiv:1708.01831v3, pp. 5, 8, 10-15, and of the
    Erratum PRD 98, 029903(E)) of every printed item G10 uses.  INPUTS: the rows of Tables I-III without
    nabla^2.  TARGETS (used only for comparison): Tables IV-VII, VIII-X, (E1), (E2), the rules (28)-(33),
    (56) and Erratum (6).  It was checked against the T30/T31 transcriptions only after G10's own
    comparison had been run (they agree; see check_G10b output, last block).

Conventions
    x = y/4, H = 1.  A row of Tables I-III is (label, p, N, alpha, beta, gamma): operator
    (aa')^3 (p = 3) or (aa')^2(a^2+a'^2) (p = 22), times H^4 (Box/H^2)^N, acting on
    alpha ln x/x + beta/x + gamma ln(aa')/x.  Table I/III coefficients are per kt^2, ktt^2 (headers).
    Result entries are (A, B) for a[A ln a + B]; rows printed as '0' are None.

Expected result: no output when imported.  Runtime < 1 s.
"""
import sympy as sp

R = sp.Rational
La = sp.Symbol('La', positive=True)
a = sp.Symbol('a', positive=True)
pi = sp.pi

OPS = [("(aa')^3 Box^3/H^2", 3, 3), ("(aa')^3 Box^2", 3, 2), ("(aa')^3 H^2 Box", 3, 1), ("(aa')^3 H^4", 3, 0),
       ("(aa')^2(a^2+a'^2) Box^3/H^2", 22, 3), ("(aa')^2(a^2+a'^2) Box^2", 22, 2),
       ("(aa')^2(a^2+a'^2) H^2 Box", 22, 1), ("(aa')^2(a^2+a'^2) H^4", 22, 0)]


def _rows(coefs):
    return [(lab, p, N) + tuple(c) for (lab, p, N), c in zip(OPS, coefs)]


# (alpha, beta, gamma) -- C v3 p. 10 (Table I), p. 11 (Tables II, III)
TABLE_I = _rows([(R(9, 5), 0, 0), (9, R(-21, 5), 0), (R(-267, 5), 51, 0), (R(258, 5), R(-549, 5), 0),
                 (R(-9, 10), 0, 0), (R(-99, 10), R(-9, 10), 0), (36, R(-51, 2), 0), (R(-108, 5), R(174, 5), 0)])
TABLE_II = _rows([(R(1, 3), 0, 0), (R(-3, 2), 0, 0), (25, R(-3, 2), 0), (-44, -26, -30),
                  (R(-1, 6), 0, 0), (R(7, 6), R(-1, 6), 0), (R(1, 3), R(5, 6), 0), (-4, R(-7, 2), 0)])
TABLE_III = _rows([(0, 0, 0), (-27, 0, 0), (-378, -59, 0), (608, -436, 0),
                   (1, 0, 0), (-28, 1, 0), (178, -26, 0), (-252, -66, 0)])
# Table X's first column (v3) prints row 1 as 2 ln x/x (T31-7); its result is '0' either way.

# Appendix-A sentence of v3 (= Erratum item 3): kt^2 = ((D-2)/(8(D-1)))^2 kappa^2, ktt^2 = (D-2)/(8(D-1)) kappa^2
W_PRINTED_READING = {'I': R(1, 144), 'II': 1, 'III': R(1, 12)}

# Tables IV-VII (p. 12-13): (retained expression, claimed remainder (a-power, ln-power))
KEY = {
    1: {'W': (-1/(2*a), (-2, 0)), 'L': (-La/(2*a) + R(5, 4)/a, (-2, 1)),
        'ln': (-1/(4*a) + R(1, 18), (-2, 0)), 'ln2': (La/9 - R(1, 3) - La/(2*a) + R(5, 4)/a, (-2, 0))},
    2: {'W': (-1/a, (-2, 0)), 'L': (-La/a + 3/a, (-2, 1)),
        'ln': (R(1, 12) - 1/(2*a), (-2, 0)), 'ln2': (La/6 - R(19, 36) - La/a + 3/a, (-2, 1))},
    3: {'W': (-La/a + 1/a, (-2, 0)), 'L': (-La**2/(2*a) + 2*La/a - 3/a + pi**2/(3*a), (-2, 1)),
        'ln': (R(1, 6) - La/(2*a) + 1/(4*a), (-2, 0)),
        'ln2': (La/3 - R(11, 9) - La**2/(2*a) + 2*La/a - R(9, 4)/a + pi**2/(3*a), (-2, 1))},
    4: {'W': (-R(1, 2) + 0*a, (-1, 0)), 'L': (R(3, 4) + 0*a, (-1, 0)),
        'ln': (La/6 - R(11, 36), (-1, 0)), 'ln2': (La**2/6 - R(8, 9)*La + R(7, 4) - pi**2/9, (-1, 1))},
}

# Tables VIII-X (p. 14-15): rows 1-4 printed '0'; rows 5-8 and Total as (A, B) of a[A ln a + B]
TABLE_VIII = [None]*4 + [(R(1, 20), R(-9, 40)), (R(11, 40), R(-43, 40)), (R(-101, 24), R(101, 48)),
                         (R(3, 20), R(-83, 120))]
TOTAL_VIII = (R(-1, 40), R(9, 80))
TABLE_IX = [None]*4 + [(R(4, 3), -6), (R(-14, 3), R(58, 3)), (R(-4, 3), R(26, 3)), (4, R(-34, 4))]
TOTAL_IX = (R(-2, 3), R(51, 2))
TABLE_X = [None]*4 + [(-8, 36), (112, -452), (-712, 2952), (128, -702)]
TOTAL_X = (-352, 1834)

# Appendix E (p. 15)
E1 = -R(2, 3)*La**2 + 4*La - R(17, 3) + R(4, 9)*pi**2      # times H^4, then '-> 0'
E2 = (R(4, 3), -6)                                          # H^4 a[4/3 ln a - 6]

# rules (28)-(33), p. 5, for [d_t^2 + 3H d_t] (printed operator), H = 1, constants dropped
RULES = {'a': a/4, '1': La/3, '1/a': -1/(2*a), 'a ln a': a*La/4 - a/4, 'ln a': La**2/6 - La/9,
         'ln a/a': -La/(2*a) - 1/(4*a)}

# (56) = Erratum (6): u~ ~ (1/sqrt(2k)){1 - (kappa^2 H^2/pi^2)[c_L a ln a + c_a a]}
EQ56 = {'outer_sign': -1, 'c_L': -R(3603, 2**9*15), 'c_a': R(50033, 2**10*15)}
ERRATUM6 = dict(EQ56)        # identical numbers and sign (PRD 98, 029903(E), eq. (6))
