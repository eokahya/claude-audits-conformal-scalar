"""printed_targets.py -- the printed Totals of Paper A Tables IX-XIX (TARGETS, used only for comparison).

Source: arXiv:1409.7753v2, pp. 22-27, read from 300-dpi page renders.
Each Total is stored as
    lead[p] : coefficient of (1/y)^p, p in {'D','D-1','D-2'}, in units U = H^{2D-4} pi^{-D} Gamma(D/2-1)^2
              (Totals printed with Gamma(D/2)^2 -- Tables XII and XVIII, third terms -- are converted
               with Gamma(D/2)^2 = (D-2)^2/4 Gamma(D/2-1)^2)
    fin     : coefficient of 1/y at D=4, in units H^4/pi^4
Runtime: negligible.
"""
import sympy as sp

D = sp.Symbol("D")
G2 = (D - 2) ** 2 / 4          # Gamma(D/2)^2 / Gamma(D/2-1)^2

PRINTED = {
    "alpha": {"lead": {"D": 0, "D-1": 0, "D-2": -(D + 2) * (D + 4) / (128 * (D - 2) * (D + 1))},
              "fin": sp.Rational(-3, 32), "table": "IX"},
    "beta1": {"lead": {"D": 0, "D-1": 0, "D-2": (D - 1) * (D + 2) * (D + 4) / (128 * (D + 1))},
              "fin": sp.Rational(9, 16), "table": "X"},
    "beta2": {"lead": {"D": 0, "D-1": 0, "D-2": -(D - 2) * (D + 2) * (D + 4) / (256 * (D + 1))},
              "fin": sp.Rational(-3, 16), "table": "XI"},
    "gamma1": {"lead": {"D": (D - 20) * (D - 2) * (D - 1) * D * (D + 2) / (32 * (D + 1)),
                        "D-1": (D - 2) * (D**5 - 35 * D**4 + 72 * D**3 - 100 * D**2 - 320 * D + 256) / (256 * (D + 1)),
                        "D-2": (D**7 - 51 * D**6 + 240 * D**5 + 532 * D**4 - 5008 * D**3 + 7072 * D**2 + 1472 * D - 5632)
                        * G2 / (1024 * (D - 2) ** 2 * (D + 1))},
               "fin": sp.Rational(-27, 16), "table": "XII"},
    "gamma2": {"lead": {"D": 3 * (D - 2) * D * (D**2 + D - 2) / (8 * (D + 1)),
                        "D-1": (D - 2) * (D**4 + 18 * D**3 - 17 * D**2 + 8 * D + 8) / (64 * (D + 1)),
                        "D-2": -(D**7 - 55 * D**6 + 536 * D**5 - 2424 * D**4 + 4916 * D**3 - 1840 * D**2 - 5552 * D + 4544)
                        / (1024 * (D - 2) * (D + 1))},
               "fin": sp.Rational(3, 16), "table": "XIII"},
    "gamma3": {"lead": {"D": 0, "D-1": 0, "D-2": 0}, "fin": sp.Rational(3, 16), "table": "XIV"},
    "delta": {"lead": {"D": 0, "D-1": 0, "D-2": 0}, "fin": sp.Rational(1, 32), "table": "XV"},
    "eps1": {"lead": {"D": 0, "D-1": 0, "D-2": (D**4 + 12 * D**3 - 24 * D**2 - 20 * D + 16) / (64 * (D**2 - 1))},
             "fin": sp.Rational(27, 32), "table": "XVI"},
    "eps2": {"lead": {"D": 0, "D-1": 0, "D-2": -(D - 2) * (13 * D**2 + 6 * D - 16) / (128 * (D**2 - 1))},
             "fin": sp.Integer(0), "table": "XVII"},
    "eps3": {"lead": {"D": 0, "D-1": 0, "D-2": (D + 2) * (D + 4) * G2 / (32 * (D**2 - 1))},
             "fin": sp.Rational(-1, 16), "table": "XVIII"},
    "zeta": {"lead": {"D": 0, "D-1": 0, "D-2": 0}, "fin": sp.Integer(0), "table": "XIX"},
}
