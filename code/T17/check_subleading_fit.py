"""check_subleading_fit.py -- can a different subleading propagator coefficient explain the printed
(1/y)^{D-2} Totals of Tables XII-XV?  (diagnostic for T17)

Purpose
    The (1/y)^{D-2} coefficient of f_beta2, f_gamma1, f_gamma2, f_gamma3 is linear in the subleading
    half-integer coefficients x2^X of the propagators X = A, B, C (coefficient of y^{2-D/2} in units
    N Gamma(D/2-1) 4^{D/2}; from (46)-(48): x2^A = D(D-2)/(32(D-4)), x2^B = (D-2)/32, x2^C = (D-6)/32).
    For these four tables the A and C rows are the same template, so only u = C_A x2^A - C_C x2^C and
    x2^B enter (with -C_C as in (62)).  Fit u, x2^B to the printed beta2 and gamma2 Totals and test
    the fit on gamma1 and gamma3.
Expected result: the fitted values differ from (46)-(48) and do not reproduce gamma1, gamma3
    (residuals nonzero), i.e. no choice of subleading coefficients explains the printed Totals.
Runtime: about 10 s.
"""
import sympy as sp
from engine import Fn, K, F_fn, evaluate, to_expr, D
import printed_inputs as pi_
from printed_targets import PRINTED

u, xB = sp.symbols("u x2B")
CA, CC = pi_.C_A_printed, pi_.C_C_printed
rs = pi_.rows()
Fs = F_fn()
h1, h2 = Fn({(-1, 1): K(1)}), Fn({(-1, 2): K(1)})
scal = {pi_.CAi: 1 / CA}


def c2(expr, X):
    return sp.factor(to_expr(evaluate(expr, X, Fs, scal).coeff(-2, 2)))


model = {}
for op in ["beta2", "gamma1", "gamma2", "gamma3"]:
    a1, a2 = c2(rs[op]["A"], h1), c2(rs[op]["A"], h2)
    b1, b2 = c2(rs[op]["B"], h1), c2(rs[op]["B"], h2)
    assert sp.simplify(rs[op]["A"] - rs[op]["C"]) == 0
    model[op] = (CA - CC) * a1 / 4 + u * a2 + b1 / 4 + xB * b2
uT = sp.factor(CA * D * (D - 2) / (32 * (D - 4)) - CC * (D - 6) / 32)
xBT = (D - 2) / 32
print("(46)-(48): u =", uT, "  x2^B =", xBT)
for op in model:
    print("  %-6s with (46)-(48): %s   printed: %s" % (op, sp.factor(model[op].subs({u: uT, xB: xBT})),
                                                     sp.factor(PRINTED[op]["c_Dm2"])))
sol = sp.solve([model["beta2"] - PRINTED["beta2"]["c_Dm2"], model["gamma2"] - PRINTED["gamma2"]["c_Dm2"]],
               [u, xB], dict=True)
for s in sol:
    print("fit to printed beta2, gamma2: u =", sp.factor(s[u]), "  x2^B =", sp.factor(s[xB]))
    for op in model:
        print("  residual %-6s %s" % (op, sp.factor(model[op].subs(s) - PRINTED[op]["c_Dm2"])))
