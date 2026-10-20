"""printed_targets.py -- the PRINTED targets of T31 (used ONLY for comparison, never as inputs).

Purpose
    Paper C v3 (arXiv:1708.01831v3), Appendix D, Tables VIII-X (p. 14-15) and Appendix E,
    Eqs. (E1)-(E2) (p. 15).  Read from 450 dpi renders.  Entries are the printed coefficients of
    u(0,k) H^4/(4 pi)^2; "0" means "sub-dominant" (text below Table X).  Each nonzero entry is
    stored as the pair (coefficient of a ln a, coefficient of a).

    E1_PRINTED: the four lines of (E1); E2_PRINTED: the last line of (E2) (H = 1, La = ln a).

Expected result: no output when imported; running it prints the tables.
Runtime: < 1 s.
"""
import sympy as sp

R = sp.Rational
La = sp.Symbol('L_a', positive=True)
a = sp.Symbol('a', positive=True)

PRINTED = {
    'VIII': {1: (0, 0), 2: (0, 0), 3: (0, 0), 4: (0, 0),
             5: (R(1, 20), -R(9, 40)),
             6: (R(11, 40), -R(43, 40)),
             7: (-R(101, 24), R(101, 48)),
             8: (R(3, 20), -R(83, 120)),
             'Total': (-R(1, 40), R(9, 80))},
    'IX': {1: (0, 0), 2: (0, 0), 3: (0, 0), 4: (0, 0),
           5: (R(4, 3), -6),
           6: (-R(14, 3), R(58, 3)),
           7: (-R(4, 3), R(26, 3)),
           8: (4, -R(34, 4)),            # printed unreduced as -34/4
           'Total': (-R(2, 3), R(51, 2))},
    'X': {1: (0, 0), 2: (0, 0), 3: (0, 0), 4: (0, 0),
          5: (-8, 36),
          6: (112, -452),
          7: (-712, 2952),
          8: (128, -702),
          'Total': (-352, 1834)},
}
# first column of Table X row 1 as printed in v3 (pre-Erratum Table III entry)
TABLE_X_ROW1_LABEL = "(aa')^3 Box^3/H^2 x [2 ln x/x]"

E1_PRINTED = {
    'line2': "(1/3) a^3 H^4 Box^2 [ -ln(a)^2/(2a) + 2 ln(a)/a - 3/a + pi^2/(3a) ]",
    'line3': a**2*(-R(2, 3)*La**2 + 4*La - R(17, 3) + R(4, 9)*sp.pi**2),
    'final': -R(2, 3)*La**2 + 4*La - R(17, 3) + R(4, 9)*sp.pi**2,     # "-> 0"
}
E2_PRINTED = {
    'line2': "-(1/6) a^2 Box^3/H^2 (3/4) - (1/6) a^4 Box^3/H^2 [ -ln(a)/a + 3/a ]",
    'final': a*(R(4, 3)*La - 6),
}

if __name__ == '__main__':
    for t, rows in PRINTED.items():
        print(f"Table {t}:")
        for n, v in rows.items():
            print(f"   {n}: a [ ({v[0]}) ln a + ({v[1]}) ]")
    print("(E1) printed final:", E1_PRINTED['final'])
    print("(E2) printed final:", E2_PRINTED['final'])
