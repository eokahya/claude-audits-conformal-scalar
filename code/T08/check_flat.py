"""check_flat.py -- flat-space structure of the seven coefficients and its consequences for the Totals.

Purpose
    (a) In the flat limit A, B, C -> F and d0' -> -d0 on functions of x - x', so the bracket of (66)
        becomes F [ (C1a+C1c) d0^4 + (C2a+C2c) nabla^4 + (2(C3a+C3c) - Cb) nabla^2 d0^2 ] F.
        Lorentz invariance (the flat <R1 R1> structure, T04 (e)) requires it to be k (partial^2)^2
        = k (d0^4 - 2 nabla^2 d0^2 + nabla^4), i.e.
            C1a + C1c = C2a + C2c = -(2(C3a+C3c) - Cb)/2  (= k).
        Test this for the coefficients from printed (60) and for printed (67).
    (b) Consequences for the leading (1/y)^{D-2} coefficients: all four identity tables have the same
        leading function L4 = lead[I^4[F X^(4)]] for X = A, B, C (their leading terms coincide with F),
        so  lead f_alpha = (C1a+C1c) L4,  lead f_delta = [-(C1a+C1c) - (C3a+C3c) + Cb/2] L4,
            lead f_zeta  = [(C1a+C1c) + (C2a+C2c) + 2(C3a+C3c) - Cb] L4.
        Flat structure => lead f_delta = lead f_zeta = 0 and lead f_alpha = k L4.
Method: exact sympy algebra; L4 from the power rule.
Expected result: (60) coefficients satisfy (a) with k = -2(D-1)/(D-2); (67) do not.
Runtime: < 5 s.
"""
import sympy as sp
from derived import coeff_from_60
import printed_inputs as PI

D = sp.Symbol("D")
# leading function: F = X = y^{1-D/2}/4 (units N Gamma(D/2-1)4^{D/2});  I^4[F X''''] = L4 * y^{2-D}
p = 1 - D / 2
num = sp.Rational(1, 16) * p * (p - 1) * (p - 2) * (p - 3)
s = 2 * p - 4
L4 = sp.factor(num / ((s + 1) * (s + 2) * (s + 3) * (s + 4)))

if __name__ == "__main__":
    print("L4 = lead coefficient of I^4[F X^(4)] (units H^{2D-4} pi^-D Gamma(D/2-1)^2):", L4)
    for name, C in [("from (60)", coeff_from_60()), ("printed (67)", PI.COEFF_67)]:
        k1 = sp.factor(C["1a"] + C["1c"])
        k2 = sp.factor(C["2a"] + C["2c"])
        k3 = sp.factor(-(2 * (C["3a"] + C["3c"]) - C["b"]) / 2)
        flat = sp.simplify(k1 - k2) == 0 and sp.simplify(k1 - k3) == 0
        print(f"\n{name}: C1a+C1c = {k1};  C2a+C2c = {k2};  -(2(C3a+C3c)-Cb)/2 = {k3};  flat structure holds: {flat}")
        print("   lead f_alpha =", sp.factor(k1 * L4))
        print("   lead f_delta =", sp.factor((-(C['1a'] + C['1c']) - (C['3a'] + C['3c']) + C['b'] / 2) * L4))
        print("   lead f_zeta  =", sp.factor(((C['1a'] + C['1c']) + (C['2a'] + C['2c']) + 2 * (C['3a'] + C['3c']) - C['b']) * L4))
