"""g09_tables.py -- the tables used by G09, as row lists for g09lib (data module, no output).

Row format: (coefficient, astruct(a, a'), h, k, j, g) <-> coefficient * astruct * H^h * Lap^j Box^k [g(x)], x = y/4,
g in {'lam' = ln x/x, 'om' = 1/x, 'ell' = ln x, 'w2' = 1/x^2 (only inside a locally integrable (a-a')^2 pair)}.
The operator has mass dimension 4: h + 2k + 2j = 4.  Entries are coefficients of  W H^4/(4pi)^4  in -iM~^2
(rescaled frame, definition sign), with the weight W stated per table.

Sources (corrected = ledger baseline of the sequential pass):
  A_IV_V5, A_IV_V5B : T12 corrected outputs (3) and derived.corrected_outputs() ('table_IV_corrected_V5',
                      'table_IV_corrected_V5b_crosscheck'); W = -4 kappa~^2 = -kappa^2/36 (T04-1, T11-5, T12 (5)).
  A_IV_PRINTED      : Paper A Table IV (p. 16), as transcribed in T12 printed_targets.py; W as printed: +kappa~^2.
  B_VI_R, B_VI_CAN  : T24 corrected outputs (2), (4); W = +kappa^2 (T16-6).
  B_VI_PRINTED      : Paper B Table VI (p. 23), T24 printed_targets.py, row 11 read as Lap Box^2/H^2 (T24-5);
                      'LNAA' marks the ln(aa') entries (rows 4, 9, 12, 14), kept separately.
  B_X_CAN, B_X_R3, B_X_R2 : T26 corrected outputs (2)-(4) (units kappa kappa~); W = kappa kappa~ = kappa^2/12 (T18-1).
                      The 1/x^2 entries of the H^4 rows are kept together as one locally integrable row.
  B_X_PRINTED       : Paper B Table X (p. 26), T26 printed_targets.py; header kappa~^2.
Every corrected table is re-checked pointwise in check_G09_tables.py (null combinations, closed forms).
"""
import sympy as sp
from g09lib import a, ap

R = sp.Rational
p3 = (a*ap)**3
p2s = (a*ap)**2*(a**2 + ap**2)
p2 = (a*ap)**2
p1s = a*ap*(a**2 + ap**2)
p1 = a*ap


def rows_from(spec):
    """spec: list of (astruct, k, j, {g: coefficient}) -> row list (h = 4 - 2k - 2j)."""
    out = []
    for astr, k, j, d in spec:
        for g, c in d.items():
            if c != 0:
                out.append((sp.nsimplify(c), astr, 4 - 2*k - 2*j, k, j, g))
    return out


# ------------------------------- Paper A, Table IV ------------------------------------------------------
A_IV_V5 = rows_from([
    (p3, 3, 0, {'lam': R(9, 5)}),
    (p3, 2, 0, {'lam': 9, 'om': R(-21, 5)}),
    (p3, 1, 0, {'lam': R(-243, 5), 'om': R(243, 5)}),
    (p3, 0, 0, {'lam': R(234, 5), 'om': R(-537, 5)}),
    (p2s, 3, 0, {'lam': R(-9, 10)}),
    (p2s, 2, 0, {'lam': R(-99, 10), 'om': R(-9, 10)}),
    (p2s, 1, 0, {'lam': R(162, 5), 'om': R(-237, 10)}),
    (p2s, 0, 0, {'lam': -18, 'om': 33}),
    (p2, 0, 1, {'lam': R(-32, 5), 'om': R(-234, 5), 'ell': 72}),
    (p2, 1, 1, {'lam': R(16, 5)}),
    (p1s, 0, 1, {'lam': -4, 'om': -2}),
    (p1s, 1, 1, {'lam': 2, 'om': 2}),
    (p1, 0, 2, {'ell': -8}),
])
A_IV_V5B = rows_from([
    (p3, 3, 0, {'lam': R(-11, 5)}),
    (p3, 2, 0, {'lam': 1, 'om': R(-41, 5)}),
    (p3, 1, 0, {'lam': R(397, 5), 'om': R(163, 5)}),
    (p3, 0, 0, {'lam': R(-726, 5), 'om': R(-57, 5)}),
    (p2s, 3, 0, {'lam': R(11, 10)}),
    (p2s, 2, 0, {'lam': R(61, 10), 'om': R(11, 10)}),
    (p2s, 1, 0, {'lam': R(-278, 5), 'om': R(-37, 10)}),
    (p2s, 0, 0, {'lam': 78, 'om': -15}),
    (p2, 0, 1, {'lam': R(128, 5), 'om': R(166, 5), 'ell': 72}),
    (p2, 1, 1, {'lam': R(-64, 5)}),
    (p1s, 0, 1, {'lam': -4, 'om': -2}),
    (p1s, 1, 1, {'lam': 2, 'om': 2}),
    (p1, 0, 2, {'ell': -8}),
])
A_IV_PRINTED = rows_from([
    (p3, 3, 0, {'lam': R(9, 5)}),
    (p3, 2, 0, {'lam': 9, 'om': R(-21, 5)}),
    (p3, 1, 0, {'lam': R(-267, 5), 'om': 51}),
    (p3, 0, 0, {'lam': R(258, 5), 'om': R(-549, 5)}),
    (p2s, 3, 0, {'lam': R(-9, 10)}),
    (p2s, 2, 0, {'lam': R(-99, 10), 'om': R(-9, 10)}),
    (p2s, 1, 0, {'lam': 36, 'om': R(-51, 2)}),
    (p2s, 0, 0, {'lam': R(-108, 5), 'om': R(174, 5)}),
    (p2, 0, 1, {'lam': R(128, 5), 'om': R(166, 5)}),
    (p2, 1, 1, {'lam': R(-64, 5)}),
    (p1s, 0, 1, {'lam': -4, 'om': -2}),
    (p1s, 1, 1, {'lam': 2, 'om': 2}),
])

# ------------------------------- Paper B, Table VI (kinetic) --------------------------------------------
B_VI_R = rows_from([
    (p3, 3, 0, {'lam': R(1, 3)}),
    (p3, 2, 0, {'lam': R(-28, 3), 'om': R(-35, 3)}),
    (p3, 1, 0, {'lam': R(209, 6), 'om': R(-8, 3)}),
    (p3, 0, 0, {'lam': -35, 'om': R(107, 2)}),
    (p2s, 3, 0, {'lam': R(-1, 6)}),
    (p2s, 2, 0, {'lam': R(17, 12), 'om': R(-1, 6)}),
    (p2s, 1, 0, {'lam': R(-11, 3), 'om': R(-23, 12)}),
    (p2s, 0, 0, {'lam': 3, 'om': R(9, 2)}),
    (p2, 0, 1, {'lam': R(16, 3), 'om': R(25, 3)}),
    (p2, 1, 1, {'lam': R(-10, 3), 'om': R(1, 3)}),
    (p2, 2, 1, {'lam': R(1, 3)}),
    (p1s, 0, 1, {'lam': R(-26, 3), 'om': R(-55, 3)}),
    (p1s, 1, 1, {'lam': R(14, 3), 'om': R(49, 6), 'ell': 6}),
    (p1s, 2, 1, {'lam': R(-1, 6)}),
    (p1, 0, 2, {'ell': -16, 'om': R(-2, 3)}),
])
B_VI_CAN = rows_from([
    (p3, 3, 0, {'lam': R(-5, 4)}),
    (p3, 2, 0, {'lam': 8, 'om': R(-5, 4)}),
    (p3, 1, 0, {'lam': -17, 'om': R(11, 2)}),
    (p3, 0, 0, {'lam': 12, 'om': -6}),
    (p2s, 3, 0, {'lam': R(5, 8)}),
    (p2s, 2, 0, {'lam': R(-5, 2), 'om': R(5, 8)}),
    (p2s, 1, 0, {'lam': R(5, 2), 'om': R(-5, 4)}),
])
# printed Table VI without its ln(aa') entries, and the ln(aa') entries separately (coefficient of ln(aa') g)
B_VI_PRINTED = rows_from([
    (p3, 3, 0, {'lam': R(1, 3)}),
    (p3, 2, 0, {'lam': R(-3, 2)}),
    (p3, 1, 0, {'lam': 25, 'om': R(-3, 2)}),
    (p3, 0, 0, {'lam': -44, 'om': -26}),
    (p2s, 3, 0, {'lam': R(-1, 6)}),
    (p2s, 2, 0, {'lam': R(7, 6), 'om': R(-1, 6)}),
    (p2s, 1, 0, {'lam': R(1, 3), 'om': R(5, 6)}),
    (p2s, 0, 0, {'lam': -4, 'om': R(-7, 2)}),
    (p2, 0, 1, {'lam': 4, 'om': -14}),
    (p2, 1, 1, {'lam': R(8, 3), 'om': R(1, 3)}),
    (p2, 2, 1, {'lam': R(1, 3)}),
    (p1s, 0, 1, {'lam': R(22, 3), 'om': R(-67, 6)}),
    (p1s, 1, 1, {'lam': R(-11, 3), 'om': R(2, 3)}),
    (p1, 0, 2, {'ell': -1, 'om': R(16, 3)}),
])
B_VI_PRINTED_LNAA = rows_from([             # multiply by ln(aa') (spatially constant; Lap acts through it)
    (p3, 0, 0, {'om': -30}),
    (p2, 0, 1, {'ell': 9, 'om': 20}),
    (p1s, 0, 1, {'om': 12}),
    (p1, 0, 2, {'ell': 2, 'om': -2}),
])

# ------------------------------- Paper B, Table X (cross), units kappa kappa~ ---------------------------
B_X_CAN = rows_from([
    (p3, 3, 0, {'lam': 2}),
    (p3, 2, 0, {'lam': 4, 'om': 2}),
    (p3, 1, 0, {'lam': -40, 'om': 8}),
    (p3, 0, 0, {'lam': 48, 'om': -24}),
])
B_X_R3 = rows_from([
    (p3, 3, 0, {'lam': 2}),
    (p3, 2, 0, {'lam': 4, 'om': 2}),
    (p3, 1, 0, {'lam': -16, 'om': 8}),
    (p2s, 1, 0, {'lam': -12}),
    (p2s, 0, 0, {'lam': 24, 'om': -12}),
]) + [(-12, p2*(a - ap)**2, 4, 0, 0, 'w2')]          # (aa')^3 24/x^2 + (aa')^2 s (-12/x^2)
B_X_R2 = rows_from([
    (p3, 4, 0, {'lam': R(-5, 36)}),
    (p3, 3, 0, {'lam': R(9, 2), 'om': R(-5, 36)}),
    (p3, 2, 0, {'lam': R(-113, 6), 'om': R(38, 9)}),
    (p3, 1, 0, {'lam': R(178, 9), 'om': R(1541, 18)}),
    (p3, 0, 0, {'lam': 2, 'om': -193}),
    (p2s, 4, 0, {'lam': R(5, 72)}),
    (p2s, 3, 0, {'lam': R(-5, 24), 'om': R(5, 72)}),
    (p2s, 2, 0, {'lam': 6, 'om': R(-5, 72)}),
    (p2s, 1, 0, {'lam': R(-265, 18), 'om': R(211, 36)}),
    (p2s, 0, 0, {'lam': 6, 'om': -3}),
    (p2, 2, 1, {'lam': R(1, 3)}),
    (p2, 1, 1, {'lam': -7, 'om': R(1, 3)}),
    (p2, 0, 1, {'lam': R(38, 3), 'om': 23}),
    (p1s, 2, 1, {'lam': -1}),
    (p1s, 1, 1, {'lam': R(20, 3), 'om': -1}),
    (p1s, 0, 1, {'lam': R(-28, 3), 'om': R(14, 3)}),
    (p1, 0, 2, {'om': -4, 'ell': R(-32, 3)}),
]) + [(9, p2*(a - ap)**2, 4, 0, 0, 'w2')]            # (aa')^3 (-18/x^2) + (aa')^2 s (9/x^2)
B_X_PRINTED = rows_from([
    (p3, 3, 0, {'lam': 2}),
    (p3, 2, 0, {'lam': -27}),
    (p3, 1, 0, {'lam': -378, 'om': -59}),
    (p3, 0, 0, {'lam': 608, 'om': -436}),
    (p2s, 3, 0, {'lam': 1}),
    (p2s, 2, 0, {'lam': -28, 'om': 1}),
    (p2s, 1, 0, {'lam': 178, 'om': -26}),
    (p2s, 0, 0, {'lam': -252, 'om': -66}),
    (p2, 0, 1, {'ell': -24, 'lam': R(-142, 3), 'om': R(508, 3)}),
    (p2, 1, 1, {'lam': R(76, 3)}),
    (p1s, 0, 1, {'lam': -24, 'om': 58}),
    (p1s, 1, 1, {'lam': 12, 'om': 4}),
    (p1, 0, 2, {'om': 4}),
])


def neg(rows):
    return [(-r[0],) + tuple(r[1:]) for r in rows]


WEIGHTS = {'A': R(-1, 36), 'A_printed': R(1, 144), 'B_VI': 1, 'B_X': R(1, 12), 'B_X_printed_header': R(1, 144)}
