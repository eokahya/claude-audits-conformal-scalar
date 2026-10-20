"""Comparison only: our k^0 limit (= the result under (54)) versus the printed result Tables VIII-X of Paper C.

Purpose
    The k^0 term of the full calculation is exactly the result under the simplification (54).  Its a ln a
    and a coefficients, row by row, can be compared with the printed Tables VIII-X (p. 14-15 of arXiv v3).
    These tables are targets of task T31, NOT inputs of T33; they are used here only to show that our
    normalization of the source (units u0(0,k) H^4/(4pi)^2, weights 1/144 and 1/12) is the paper's.

Method
    derived.row_structural at k = 0 (F = 1, h = 3), which derived.py checks against the k-expansion.
    Printed entries transcribed from the 150-dpi renders of pp. 14-15.  Table VIII is compared with the
    weight 1/144 included, Table IX with weight 1, Table X WITHOUT the weight 1/12 (the printed Table X
    entries do not contain it: row 5 = (E2)-type evaluation of Table III row 5).

Expected result
    Rows 5, 6, 8 of VIII and IX and rows 5, 6 of X agree; row 7 (all three tables) and row 8 of X differ;
    the printed Total of VIII agrees with ours, the printed Totals of IX and X do not.

Runtime: < 5 s.
"""
import sympy as sp
import printed_inputs as PI
from derived import row_structural, weight_value

R = sp.Rational
# printed (a ln a, a) coefficients, Tables VIII-X rows 5-8 and Total (C pp. 14-15; T31 targets)
PRINTED = {
    'I':   {5: (R(1, 20), R(-9, 40)), 6: (R(11, 40), R(-43, 40)), 7: (R(-101, 24), R(101, 48)),
            8: (R(3, 20), R(-83, 120)), 'Total': (R(-1, 40), R(9, 80))},
    'II':  {5: (R(4, 3), R(-6)), 6: (R(-14, 3), R(58, 3)), 7: (R(-4, 3), R(26, 3)), 8: (R(4), R(-34, 4)),
            'Total': (R(-2, 3), R(51, 2))},
    'III': {5: (R(-8), R(36)), 6: (R(112), R(-452)), 7: (R(-712), R(2952)), 8: (R(128), R(-702)),
            'Total': (R(-352), R(1834))},
}
SHOW_WEIGHT = {'I': True, 'II': True, 'III': False}

if __name__ == '__main__':
    print("our k^0 (= (54)) a ln a and a coefficients vs printed Tables VIII-X (comparison only)")
    for T, rows in PI.TABLES.items():
        w = weight_value(PI.WEIGHTS[T]) if SHOW_WEIGHT[T] else sp.Integer(1)
        totA, totB = 0, 0
        print(f"--- Table {T} rows 5-8 (weight {'included' if SHOW_WEIGHT[T] else 'NOT included'})")
        for i in range(5, 9):
            rs = row_structural(rows[i - 1], w)
            A0 = rs['A_F']
            B0 = rs['B_h']*3 + rs['B_F']
            totA += A0
            totB += B0
            pA, pB = PRINTED[T][i]
            print(f"   row {i}: ours a[{A0} ln a + {B0}]   printed a[{pA} ln a + {pB}]   "
                  f"{'agree' if (A0, B0) == (pA, pB) else 'DIFFER'}")
        pA, pB = PRINTED[T]['Total']
        print(f"   Total: ours a[{totA} ln a + {totB}]   printed a[{pA} ln a + {pB}]   "
              f"{'agree' if (totA, totB) == (pA, pB) else 'DIFFER'}")
        sA = sum(PRINTED[T][i][0] for i in range(5, 9))
        sB = sum(PRINTED[T][i][1] for i in range(5, 9))
        print(f"   (sum of the printed rows: a[{sA} ln a + {sB}])")
