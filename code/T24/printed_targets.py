"""printed_targets.py -- T24: the printed TARGETS of T24 (Paper B, arXiv:1704.05880v3), used ONLY for the
comparison with the derived values.  They are never inputs of derived.assemble().

  TABLE_VI_PRINTED  Table VI, p. 23 (read from a 400 dpi render): 14 rows, coefficients of
                    kappa^2 H^4/(4 pi)^4.  Row 11 is printed as "(aa')^2 H^2 Lap Box^2"; this has mass
                    dimension 8 instead of 4, and the only dimensionally consistent reading is
                    (aa')^2 Lap Box^2 / H^2, which is the key used here (key ('aa2', 2, 1)).
  EQ151_FINITE      the finite nonlocal part (last line) of (151), p. 21, in units H^4/(4 pi)^4
                    (no kappa^2 in (151)).

Paper C (arXiv:1708.01831v3) Table II reproduces Table VI entry by entry (according to the structural map;
not re-read here).  Runtime < 1 s.
"""
import sympy as sp
from printed_inputs import x, lnaa, row_name

R = sp.Rational
lx = sp.log(x)

TABLE_VI_PRINTED = {
    ('aa3', 3, 0): lx/(3*x),                                            # row 1
    ('aa3', 2, 0): -3*lx/(2*x),                                         # row 2
    ('aa3', 1, 0): 25*lx/x - R(3, 2)/x,                                 # row 3
    ('aa3', 0, 0): -44*lx/x - 26/x - 30*lnaa/x,                         # row 4
    ('aa2s', 3, 0): -lx/(6*x),                                          # row 5
    ('aa2s', 2, 0): 7*lx/(6*x) - 1/(6*x),                               # row 6
    ('aa2s', 1, 0): lx/(3*x) + 5/(6*x),                                 # row 7
    ('aa2s', 0, 0): -4*lx/x - R(7, 2)/x,                                # row 8
    ('aa2', 0, 1): 4*lx/x - 14/x + lnaa*(9*lx + 20/x),                  # row 9
    ('aa2', 1, 1): 8*lx/(3*x) + 1/(3*x),                                # row 10
    ('aa2', 2, 1): lx/(3*x),                                            # row 11 (printed "(aa')^2 H^2 Lap Box^2")
    ('aa1s', 0, 1): 22*lx/(3*x) - R(67, 6)/x + 12*lnaa/x,               # row 12
    ('aa1s', 1, 1): -11*lx/(3*x) + R(4, 6)/x,                           # row 13
    ('aa1', 0, 2): -lx + R(16, 3)/x + lnaa*(2*lx - 2/x),                # row 14
}
ROW_ORDER = list(TABLE_VI_PRINTED.keys())

# (151), last line: + H^4/(4pi)^4 { (1/3)(aa')^3 Box^3/H^2 [ln x/x] - (1/3)(aa')^3 Box^2 [2 ln x/x - 1/x] }
EQ151_FINITE = {
    ('aa3', 3, 0): lx/(3*x),
    ('aa3', 2, 0): -R(1, 3)*(2*lx/x - 1/x),
}

if __name__ == '__main__':
    print("Printed Table VI (Paper B v3, p. 23), coefficient of kappa^2 H^4/(4pi)^4:")
    for i, k in enumerate(ROW_ORDER, 1):
        print(f"  row {i:2d}  {row_name(k):34s}: {TABLE_VI_PRINTED[k]}")
    print("\nPrinted finite part of (151), units H^4/(4pi)^4:")
    for k, v in EQ151_FINITE.items():
        print(f"  {row_name(k):34s}: {sp.expand(v)}")
