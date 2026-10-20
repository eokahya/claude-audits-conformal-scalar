"""check_G09_rows.py -- G09 (d): row-by-row contact content of the corrected and printed tables.

Purpose
    The G09 plan asks, for every row whose operator contains Box or Lap acting on a 1/x component (or on another
    component whose Box contains delta^4 at D = 4), for the delta-function content from A (105)/(109) and the finite
    local terms it generates.  Two levels are given per row:
      [canonical]  Box^k (k >= 1, no Lap) acting on the 1/x component.  Here the pointwise image (2H^2)^k/x is
                   locally integrable, so the split 'function + delta terms' is unique; the delta terms follow from
                   (105)/(109) by iteration.  This part is prescription independent.
      [x-scheme]   the full contact content of the row in the exponent scheme of g09lib (regulator x^-nu).  For
                   ln x/x, ln x components and for rows with Lap the pointwise image is not locally integrable, and
                   the contact content of a single row depends on the finite-part prescription.  Only sums that vanish
                   pointwise are prescription independent (check_G09_content.py).
    Units: coefficients h_j of i kappa^2 S_j/16pi^2 in -iM~^2 (B/C sign), with the weight W/kappa^2 of each table
    (corrected: -1/36 A, 1 B VI, 1/12 B X; printed headers: 1/144 A (+kappa~^2), 1 B VI, 1/144 B X (kappa~^2)).
    A row's content is marked 'ct' if it lies in span{V[P1], V[P2], S3, S4}, 'NON-ct' otherwise.
    The printed ln(aa') entries of B Table VI (rows 4, 9, 12, 14; T15-4) are listed separately: ln(aa') is spatially
    constant, so a Lap row acting on ln(aa') g has the content ln(aa') x content(g) at this order.
Method: exact sympy (g09lib).  Expected: all canonical parts of counterterm form; x-scheme contents symmetric; the
    two Lap Box^2 rows of the corrected B Table VI cancel each other's Lap Box content (T24-4); the printed Table VI
    row 11 alone leaves a Lap Box (S7) and H a^-1 Lap d0 (S9) term.  Runtime: about 10 s.
Run: cd code/G09 && python3 check_G09_rows.py
"""
import sympy as sp

from g09lib import a, ap, row_content, h_values, decompose, symmetric_ok, counterterm_coords, SIGMA_UNIT, ladd
import g09_tables as T

R = sp.Rational
LAB = {sp.expand(T.p3): "(aa')^3", sp.expand(T.p2s): "(aa')^2(a^2+a'^2)", sp.expand(T.p2): "(aa')^2",
       sp.expand(T.p1s): "(aa')(a^2+a'^2)", sp.expand(T.p1): "aa'"}
GLAB = {'lam': 'ln x/x', 'om': '1/x', 'ell': 'ln x', 'w2': '(a-a\')^2/x^2'}


def label(row):
    c, astr, h, k, j, g = row
    base = LAB.get(sp.expand(astr), None)
    if base is None:
        base = "(aa')^2(a-a')^2"
    op = base + ('' if j == 0 else (' Lap' if j == 1 else ' Lap^2')) + ('' if k == 0 else (' Box' if k == 1 else ' Box^%d' % k))
    if h != 0:
        op += ' H^%d' % h if h > 0 else ' /H^%d' % (-h)
    return '%-40s [%s x %s]' % (op, c, GLAB[g])


def fmt(h):
    return '{' + ', '.join('%s: %s' % (k, v) for k, v in h.items() if v != 0) + '}' if h else '{}'


def table(name, rows, w):
    print('== %s  (W/kappa^2 = %s) ==' % (name, w))
    tot_can, tot_x = {}, {}
    for row in rows:
        L = row_content(row)
        tot_x = ladd(tot_x, L)
        is_can = row[4] == 0 and row[3] >= 1 and row[5] == 'om'
        if is_can:
            tot_can = ladd(tot_can, L)
        if not L:
            continue
        h, left = h_values(L, w)
        if h is None:
            print('   %s  content outside S1..S9 (6-derivative terms; cancel only in sums)' % label(row))
            continue
        s, _ = decompose(L, SIGMA_UNIT)
        tag = 'ct' if counterterm_coords(h) is not None else 'NON-ct'
        print('   %s  %s %s%s' % (label(row), '[canonical]' if is_can else '[x-scheme] ', fmt(h),
                                  '' if symmetric_ok(s) else '  (NOT symmetric)') + '  ' + tag)
    for nm, L in (('canonical part (Box^k on 1/x)', tot_can), ('x-scheme total', tot_x)):
        h, left = h_values(L, w)
        if h is None:
            print('   TOTAL %-30s outside S1..S9' % nm)
        else:
            ct = counterterm_coords(h)
            print('   TOTAL %-30s %s  -> %s' % (nm, fmt(h), ('ct ' + str(ct)) if ct is not None else 'NON-ct'))
    print()
    return tot_can, tot_x


print('######## Corrected tables (ledger baseline) ########\n')
table('A Table IV corrected, booking V5 (null table)', T.A_IV_V5, T.WEIGHTS['A'])
table('B Table VI corrected, representation R', T.B_VI_R, T.WEIGHTS['B_VI'])
table('B Table VI corrected, canonical', T.B_VI_CAN, T.WEIGHTS['B_VI'])
table('B Table X corrected, canonical (= R3 as distributions)', T.B_X_CAN, T.WEIGHTS['B_X'])
table('B Table X corrected, R2', T.B_X_R2, T.WEIGHTS['B_X'])

print('######## Printed tables ########\n')
table('A Table IV printed (header +kappa~^2; corrected weight would be -4 kappa~^2)', T.A_IV_PRINTED, T.WEIGHTS['A_printed'])
table('B Table VI printed, without its ln(aa\') entries (row 11 read as Lap Box^2/H^2)', T.B_VI_PRINTED, T.WEIGHTS['B_VI'])
table('B Table VI printed, coefficient of ln(aa\') in rows 4, 9, 12, 14', T.B_VI_PRINTED_LNAA, T.WEIGHTS['B_VI'])
table('B Table X printed (header kappa~^2)', T.B_X_PRINTED, T.WEIGHTS['B_X_printed_header'])

print('######## The Lap Box^2 rows of B Table VI (T24-4) ########')
r11 = (R(1, 3), T.p2, -2, 2, 1, 'lam')
rnew = (R(-1, 6), T.p1s, -2, 2, 1, 'lam')
for nm, rows in (('row 11 alone (printed)', [r11]), ('row 11 + T24-4 row (corrected)', [r11, rnew])):
    L = {}
    for rr in rows:
        L = ladd(L, row_content(rr))
    h, _ = h_values(L, 1)
    print('   %-34s %s' % (nm, fmt(h)))
