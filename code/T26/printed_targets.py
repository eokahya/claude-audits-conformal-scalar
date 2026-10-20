"""printed_targets.py -- T26: the printed TARGETS, used only for comparison (never as inputs).

  TABLE_X        Paper B (arXiv:1704.05880v3), Table X, PDF p. 26: coefficients of kappa~^2 H^4/(4pi)^4.
  EQ158_FINITE   Paper B, last line of (158), PDF p. 24: finite part of beta1 f_beta1, unit H^4/(4pi)^4.
  C_TABLE_III    Paper C (arXiv:1708.01831v3), Table III, PDF p. 11 (row 1 = 0 = Erratum item 3; rows 2-13 equal
                 Paper B Table X).  Header there: kappa~~^2 H^4/(4pi)^4.

Row keys (astructure, nBox, nLap): operator astructure*Box^nBox*Lap^nLap*H^(4-2nBox-2nLap); x = y/4.
All entries were read from 400 dpi renders.  Data module (no output); runtime negligible.
"""
import sympy as sp
from printed_inputs import x

R = sp.Rational
lam, om, lnx = sp.log(x)/x, 1/x, sp.log(x)

TABLE_X_ORDER = [('p3', 3, 0), ('p3', 2, 0), ('p3', 1, 0), ('p3', 0, 0),
                 ('p2s', 3, 0), ('p2s', 2, 0), ('p2s', 1, 0), ('p2s', 0, 0),
                 ('p2', 0, 1), ('p2', 1, 1), ('p1s', 0, 1), ('p1s', 1, 1), ('p1', 0, 2)]
TABLE_X_TEXT = ["(aa')^3 Box^3/H^2", "(aa')^3 Box^2", "(aa')^3 H^2 Box", "(aa')^3 H^4",
                "(aa')^2(a^2+a'^2) Box^3/H^2", "(aa')^2(a^2+a'^2) Box^2", "(aa')^2(a^2+a'^2) H^2 Box",
                "(aa')^2(a^2+a'^2) H^4", "(aa')^2 H^2 Lap", "(aa')^2 Lap Box", "(aa')(a^2+a'^2) H^2 Lap",
                "(aa')(a^2+a'^2) Lap Box", "(aa') Lap^2"]

TABLE_X = {
    ('p3', 3, 0): 2*lam,
    ('p3', 2, 0): -27*lam,
    ('p3', 1, 0): -378*lam - 59*om,
    ('p3', 0, 0): 608*lam - 436*om,
    ('p2s', 3, 0): lam,
    ('p2s', 2, 0): -28*lam + om,
    ('p2s', 1, 0): 178*lam - 26*om,
    ('p2s', 0, 0): -252*lam - 66*om,
    ('p2', 0, 1): -24*lnx - R(142, 3)*lam + R(508, 3)*om,
    ('p2', 1, 1): R(76, 3)*lam,
    ('p1s', 0, 1): -24*lam + 58*om,
    ('p1s', 1, 1): 12*lam + 4*om,
    ('p1', 0, 2): 4*om,
}
C_TABLE_III = dict(TABLE_X)
C_TABLE_III[('p3', 3, 0)] = sp.Integer(0)

EQ158_FINITE = {('p3', 2, 0): 24*lam, ('p3', 1, 0): -24*(2*lam + 3*om)}
