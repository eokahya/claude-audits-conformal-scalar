"""printed_targets.py -- the printed Totals of Paper B Tables XXI-XXXI (arXiv:1704.05880v3, pp. 37-44).

These are TARGETS.  They are used only for comparison in check_totals.py, never as inputs.
Read from page images at 200 and 300 dpi.  Units as printed:
    c_D, c_Dm1, c_Dm2 multiply H^{2D-4} pi^{-D} Gamma(D/2-1)^2 (1/y)^D, (1/y)^{D-1}, (1/y)^{D-2};
    fin multiplies H^4/pi^4 * 1/y.
No Total prints a (1/y)^D term or a ln(y)/y term.  'fin_printed' records whether a 1/y term is printed
at all (Table XXIII prints '+ 0 1/y' explicitly; Tables XXV, XXVI, XXVIII print no 1/y term; Table XXI
prints 'Total: 0').  An absent term is compared as 0.
"""
import sympy as sp

D = sp.Symbol("D")
R = sp.Rational

PRINTED = {
    "alpha": {"c_D": 0, "c_Dm1": 0, "c_Dm2": 0, "fin": 0, "fin_printed": "Total printed as 0"},
    "beta1": {"c_D": 0, "c_Dm1": 0, "c_Dm2": -(D - 1) / 2, "fin": R(-3, 2), "fin_printed": "yes"},
    "beta2": {"c_D": 0, "c_Dm1": -(D - 2) ** 2 / 8, "c_Dm2": -(D / 2 - 1) * (D / 2) * (D - 1) / 16, "fin": 0,
              "fin_printed": "yes, '+0 1/y'"},
    "gamma1": {"c_D": 0, "c_Dm1": -(D**2 + 3 * D + 1) * (D / 2 - 1) ** 2 / 2,
               "c_Dm2": -(D - 2) * (D**4 + 5 * D**3 - 57 * D**2 - 162 * D + 348) / 64, "fin": R(3, 32),
               "fin_printed": "yes"},
    "gamma2": {"c_D": 0, "c_Dm1": (D**2 + 6 * D - 2) * (D / 2 - 1) ** 2 / 8,
               "c_Dm2": (D - 2) * (D**4 - 3 * D**3 + 4 * D**2 - 212 * D - 304) / 256, "fin": 0,
               "fin_printed": "no"},
    "gamma3": {"c_D": 0, "c_Dm1": (D**2 + 4 * D - 10) * (D / 2 - 1) ** 2 / 8,
               "c_Dm2": (D - 2) * (D**4 + 25 * D**3 - 204 * D**2 + 372 * D - 192) / 256, "fin": 0,
               "fin_printed": "no"},
    "delta": {"c_D": 0, "c_Dm1": 0, "c_Dm2": 0, "fin": R(-1, 16), "fin_printed": "yes"},
    "eps1": {"c_D": 0, "c_Dm1": 0, "c_Dm2": -(D - 2) * (D - 6) / 16, "fin": 0, "fin_printed": "no"},
    "eps2": {"c_D": 0, "c_Dm1": 0, "c_Dm2": -D * (D - 8) * (D - 2) / (64 * (D - 1)), "fin": R(3, 4),
             "fin_printed": "yes"},
    "eps3": {"c_D": 0, "c_Dm1": 0, "c_Dm2": -(D - 2) * (D**3 - 3 * D**2 + 22 * D - 16) / (64 * (D - 3) * (D - 1)),
             "fin": R(9, 8), "fin_printed": "yes"},
    "zeta": {"c_D": 0, "c_Dm1": 0, "c_Dm2": 0, "fin": R(-1, 16), "fin_printed": "yes"},
}
