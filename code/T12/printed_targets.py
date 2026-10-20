"""printed_targets.py -- the PRINTED TARGETS of task T12 (used only for comparison, never as inputs).

Paper A = arXiv:1409.7753v2 (PDF compiled 8 Nov 2018), p. 16-18.

TABLE_IV  : the 13 rows of Table IV, "All Finite Nonlocal Contributions with x = y/4", entries are the
            "Coef. of kappa_tilde^2 H^4/(4 pi)^4"; key = (astruct, nbox, nlap) with
            astruct in {'p3' = (aa')^3, 'p2s' = (aa')^2(a^2+a'^2), 'p2' = (aa')^2,
                        'p1s' = (aa')(a^2+a'^2), 'p1' = aa'};
            the row operator is astruct * Box^nbox * Lap^nlap * H^(4 - 2 nbox - 2 nlap).
EQ122     : the alpha example (122): coefficients of (H^2/pi^4)(aa')^3 Box^3 [ln x/x] and of
            (H^4/pi^4)(aa')^3 Box^2 [...].
EQ129     : the structure of the renormalized result (129).
"""
import sympy as sp

x = sp.Symbol('x', positive=True)
R = sp.Rational
lx = sp.log(x)

ROW_LABELS = {
    ('p3', 3, 0): "(aa')^3 Box^3/H^2",
    ('p3', 2, 0): "(aa')^3 Box^2",
    ('p3', 1, 0): "(aa')^3 H^2 Box",
    ('p3', 0, 0): "(aa')^3 H^4",
    ('p2s', 3, 0): "(aa')^2(a^2+a'^2) Box^3/H^2",
    ('p2s', 2, 0): "(aa')^2(a^2+a'^2) Box^2",
    ('p2s', 1, 0): "(aa')^2(a^2+a'^2) H^2 Box",
    ('p2s', 0, 0): "(aa')^2(a^2+a'^2) H^4",
    ('p2', 0, 1): "(aa')^2 H^2 Lap",
    ('p2', 1, 1): "(aa')^2 Lap Box",
    ('p1s', 0, 1): "(aa')(a^2+a'^2) H^2 Lap",
    ('p1s', 1, 1): "(aa')(a^2+a'^2) Lap Box",
    ('p1', 0, 2): "(aa') Lap^2",
}
ROW_ORDER = list(ROW_LABELS.keys())

TABLE_IV = {
    ('p3', 3, 0): R(9, 5)*lx/x,
    ('p3', 2, 0): 9*lx/x - R(21, 5)/x,
    ('p3', 1, 0): -R(267, 5)*lx/x + 51/x,
    ('p3', 0, 0): R(258, 5)*lx/x - R(549, 5)/x,
    ('p2s', 3, 0): -R(9, 10)*lx/x,
    ('p2s', 2, 0): -R(99, 10)*lx/x - R(9, 10)/x,
    ('p2s', 1, 0): 36*lx/x - R(51, 2)/x,
    ('p2s', 0, 0): -R(108, 5)*lx/x + R(174, 5)/x,
    ('p2', 0, 1): R(128, 5)*lx/x + R(166, 5)/x,
    ('p2', 1, 1): -R(64, 5)*lx/x,
    ('p1s', 0, 1): -4*lx/x - 2/x,
    ('p1s', 1, 1): 2*lx/x + 2/x,
    ('p1', 0, 2): sp.Integer(0),
}

# (122): = (3/1280)(H^2/pi^4)(aa')^3 Box^3 (ln x/x) - (3/640)(H^4/pi^4)(aa')^3 Box^2 (ln x/x + 9/(2x))
EQ122 = {('p3', 3, 0): R(3, 1280)*lx/x,
         ('p3', 2, 0): -R(3, 640)*(lx/x + R(9, 2)/x)}

EQ129 = dict(local='-i kappa^2 a^2 (Dc1 Box^2 + Dc2 H^2 Box + Dc3 H^4 + Dc4 H^2 Lap/a^2) delta^4',
             tableIV_sign=+1, fourpt_coeff_kappa2=2, d0_term_coeff_kappa2=R(9, 40),
             src='(129), p. 17')

DISCUSSION = dict(
    nabla4_row_zero='"the last check is getting zero for nabla^4 in TABLE IV" (p. 18)',
    h4_removable='"the H^4 a^2 delta^4(x-x\') term in Eq. (129) ... can be removed by the conformal '
                 'counterterm, a^2 Delta c3 H^4 delta^4(x-x\')" (p. 18)')
