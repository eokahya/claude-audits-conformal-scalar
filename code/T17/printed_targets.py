"""printed_targets.py -- the printed Totals of Paper B Tables XI-XX (arXiv:1704.05880v3, pp. 32-36).

These are TARGETS.  They are used only for comparison in check_totals.py, never as inputs.
Read from page images at 400 dpi.  Units as printed:
    c_Dm1, c_Dm2 multiply H^{2D-4} pi^{-D} Gamma(D/2-1)^2 (1/y)^{D-1}, (1/y)^{D-2};
    fin multiplies H^4/pi^4 * 1/y.
No Total prints a (1/y)^D term (c_D = 0 everywhere) and none prints a ln(y)/y term.
"""
import sympy as sp

D = sp.Symbol("D")
R = sp.Rational

PRINTED = {
    # Table XI, p.32
    "alpha": {"c_Dm1": 0, "c_Dm2": -D / (64 * (D - 1)), "fin": 0},
    # Table XII, p.32
    "beta2": {"c_Dm1": (D - 2) ** 2 * D / (64 * (D - 1)), "c_Dm2": -(D - 2) * (D * (D - 4) - 4) / 512, "fin": 0},
    # Table XIII, p.33
    "gamma1": {"c_Dm1": (D - 4) / (8 * (D - 1)),
               "c_Dm2": (D - 2) * (D**5 - 9 * D**4 + 16 * D**3 + 84 * D**2 - 136 * D + 32) / (1024 * (D - 1)),
               "fin": R(-3, 128)},
    # Table XIV, p.33
    "gamma2": {"c_Dm1": -(D - 2) ** 2 * D / 32, "c_Dm2": -(D / 2 - 1) ** 2 * (D**2 - 17 * D + 12) / 64,
               "fin": R(3, 256)},
    # Table XV, p.34
    "gamma3": {"c_Dm1": (D - 2) ** 2 * (D + 2) / 64,
               "c_Dm2": -(D / 2 - 1) ** 2 * (2 * D**3 - 8 * D**2 + 9 * D + 14) / 64, "fin": R(3, 256)},
    # Table XVI, p.34
    "delta": {"c_Dm1": 0, "c_Dm2": D / (128 * (D - 1)), "fin": R(1, 96)},
    # Table XVII, p.35
    "eps1": {"c_Dm1": -(D - 2) ** 2 * D / (32 * (D - 1)), "c_Dm2": -(D - 2) * (D**3 - 16 * D + 16) / (256 * (D - 1)),
             "fin": R(-1, 192)},
    # Table XVIII, p.35
    "eps2": {"c_Dm1": 0, "c_Dm2": -(D - 2) * (D * (2 * D - 7) + 4) / (128 * (D - 1)), "fin": R(-1, 96)},
    # Table XIX, p.36   (printed power is (1/y)^{D-1})
    "eps3": {"c_Dm1": -(D - 2) ** 2 / 64, "c_Dm2": 0, "fin": R(-5, 384)},
    # Table XX, p.36
    "zeta": {"c_Dm1": 0, "c_Dm2": 0, "fin": R(-1, 48)},
}
