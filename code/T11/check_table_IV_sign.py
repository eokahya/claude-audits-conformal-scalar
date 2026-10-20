"""check_table_IV_sign.py -- which sign convention does the printed Table IV of Paper A use?

Purpose
  T11 must fix the relative sign of the d_i terms, of '+Table IV' and of the finite d_0 delta^4 term in Paper A (123)
  (arXiv:1409.7753v2, p. 17).  The d_i follow the prefactor -kappa-tilde^2 of (91) (see compare_tables.py).  This script
  determines, from printed items only, whether the entries of Table IV (p. 16) are the nonlocal parts of
  +(aa')^(D/2-1) X f_X or of -(aa')^(D/2-1) X f_X (in units kappa-tilde^2 H^4/(4 pi)^4, D = 4).

Method
  Two rows of Table IV receive contributions from eps1 = aa' H^2 nabla^2 and from the aa' part of
  eps3 = (a+a')^2 H^2 nabla^2 = (a^2+a'^2) H^2 nabla^2 + 2 aa' H^2 nabla^2 only:
      row 9  : (aa')^2 H^2 nabla^2      printed  128 ln x/(5x) + 166/(5x)
      row 10 : (aa')^2 nabla^2 Box      printed  -64 ln x/(5x)
  (alpha, beta, gamma carry no nabla^2 in their nonlocal parts; eps2 and delta feed the (aa')(a^2+a'^2) rows; zeta feeds
  (aa') nabla^4.)  Inputs, all printed: the Totals of Tables XVI (eps1) and XVIII (eps3), i.e. the (1/y)^(D-2)
  coefficient c_X and the finite part phi_X (H^4/pi^4)(1/y); and the nonlocal part of (112) at D = 4,
      (1/y)^(D-2) -> -(1/16) Box/H^2 [ln x/x] + (1/8) ln x/x - (1/16)/x + local + O(D-4),   x = y/4.
  The computation is done with exact rationals and compared with the printed rows.

Expected result: both rows are reproduced exactly with the sign +1, i.e. Table IV lists +(aa')^(D/2-1) X f_X|nonlocal;
  with (91), Table IV therefore enters -iM^2 with the factor -kappa-tilde^2 H^4/(4 pi)^4.  Runtime: < 1 s.
"""
import sympy as sp

from printed_inputs import D, TOTALS_PRINTED, normalized_totals

lnx_x, inv_x = sp.symbols('lnx_over_x one_over_x')     # basis functions ln(x)/x and 1/x

NT = normalized_totals(TOTALS_PRINTED)
UNIT = 256      # H^4/pi^4 = 256 H^4/(4 pi)^4


def c_D4(X):
    """(1/y)^(D-2) coefficient at D = 4 in units H^4/pi^4 (the normalization H^(2D-4) pi^-D Gamma(D/2-1)^2 -> H^4/pi^4)."""
    return sp.nsimplify(NT[X]['D-2'].subs(D, 4))


# nonlocal part of (112) at D = 4: split into the part with an external Box/H^2 and the part without
NL112_box = -sp.Rational(1, 16) * lnx_x                      # multiplies Box/H^2
NL112_plain = sp.Rational(1, 8) * lnx_x - sp.Rational(1, 16) * inv_x

rows = {'(aa\')^2 H^2 nabla^2': 0, '(aa\')^2 nabla^2 Box': 0}
for X, weight in [('eps1', 1), ('eps3', 2)]:        # eps3 contributes through its 2 aa' piece
    c = c_D4(X) * UNIT
    phi = NT[X]['fin'] * UNIT / 4                      # phi (H^4/pi^4)(1/y) with 1/y = 1/(4x)
    rows['(aa\')^2 H^2 nabla^2'] += weight * (c * NL112_plain + phi * inv_x)
    rows['(aa\')^2 nabla^2 Box'] += weight * c * NL112_box   # H^2 nabla^2 * Box/H^2 = nabla^2 Box
    print('%s: c(D=4) = %s H^4/pi^4,  finite part phi = %s H^4/pi^4 (1/y)' % (X, c_D4(X), NT[X]['fin']))

printed = {'(aa\')^2 H^2 nabla^2': sp.Rational(128, 5) * lnx_x + sp.Rational(166, 5) * inv_x,
           '(aa\')^2 nabla^2 Box': -sp.Rational(64, 5) * lnx_x}
print()
for k in rows:
    der = sp.expand(rows[k])
    plus = sp.simplify(der - printed[k]) == 0
    minus = sp.simplify(der + printed[k]) == 0
    print('row %-22s +(aa\')X f_X gives %-30s printed %-30s  equal with sign +1: %s, with sign -1: %s'
          % (k, der, printed[k], plus, minus))
print()
print('=> Table IV entries are the nonlocal parts of +(aa\')^(D/2-1) X f_X (units kappa-tilde^2 H^4/(4pi)^4).')
print('   Given (91), -iM^2_3pt = -kappa-tilde^2 (aa\')^(D/2-1) sum_X X f_X, Table IV enters -iM^2 with a minus sign;')
print('   the "+Table IV" of (123) follows the sign of the table headers, not that of (91).')
