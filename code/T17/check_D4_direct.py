"""check_D4_direct.py -- second method for the D=4 parts of the kinetic Totals (Paper B Tables XI-XX).

Purpose
    Recompute f_X directly at D=4 with closed-form D=4 propagators and exact antiderivatives
    (sympy.integrate on y^k ln^l y, no integration constants), and compare with the D->4 limit
    of the exact-D results of derived.py:
        coefficient of 1/y^3   <->  c_Dm1(D=4)
        coefficient of 1/y^2   <->  c_Dm2(D=4)
        coefficient of 1/y     <->  finite part (constant, in the ln(y/4) basis)
        coefficient of ln(y)/y <->  ln(y/4)/y coefficient
    D=4 propagators in units N = H^2/(16 pi^2):  F4 = B4 = C4 = 4/y  (the sums in (47), (48) vanish
    term by term at D=4),  A4 = 4/y - 2 ln(y/4) - 1  (D->4 limit of (46); checked numerically below
    against the series (46) at D = 4 +- 1e-7).  Units of the results: H^4/pi^4 (= N^2 * 256).
    Rows are taken from printed_inputs.py; C_A = 3, C_C = 4 at D=4.

Equations: Paper B (46)-(48), (32), (63), Tables XI-XX rows.
Expected result: 'ALL AGREE: True' for both signs of C_C.   Runtime: about 2-3 min.
"""
import sympy as sp
import mpmath as mp
import printed_inputs as pi_
import derived
from engine import Xf, Ff, Iop, y, D

A4 = 4 / y - 2 * sp.log(y / 4) - 1
F4 = sp.Integer(4) / y


def ev(expr, Xe, Fe):
    def rec(e):
        if isinstance(e, Iop):
            g = rec(e.args[0])
            for _ in range(int(e.args[1])):
                g = sp.integrate(sp.expand(g), y)
            return g
        if e.is_Add:
            return sp.Add(*[rec(a) for a in e.args])
        if e.is_Mul:
            return sp.Mul(*[rec(a) for a in e.args])
        if isinstance(e, sp.Derivative):
            n = sum(c for v, c in e.variable_count)
            return sp.diff(rec(e.expr), y, n)
        if e.func == Xf:
            return Xe
        if e.func == Ff:
            return Fe
        if e.is_Pow:
            return rec(e.base) ** e.exp
        return e
    return sp.expand(rec(sp.sympify(expr)))


def coeffs(g):
    g = sp.expand(sp.expand_log(g, force=True))
    L = sp.Symbol("L")
    g = sp.expand(g.subs(sp.log(y), L))
    out = {}
    for k, name in [(-3, "y^-3"), (-2, "y^-2"), (-1, "y^-1")]:
        c = sp.expand(g.coeff(y, k))
        out[name] = sp.expand(c.coeff(L, 0) / 256)
        if k == -1:
            out["ln y/y"] = sp.expand(c.coeff(L, 1) / 256)
            out["ln^2 y/y"] = sp.expand(c.coeff(L, 2) / 256)
    out["y^-4"] = sp.expand(sp.expand(g.coeff(y, -4)) / 256)
    return out


def check_A4():
    """Numerical check that (46) -> A4 at D=4 (units N)."""
    mp.mp.dps = 30
    worst = 0
    for yv in (mp.mpf("0.3"), mp.mpf("1.7"), mp.mpf("3.1")):
        vals = []
        for Dv in (4 + mp.mpf("1e-7"), 4 - mp.mpf("1e-7")):
            s = mp.gamma(Dv / 2 - 1) * (4 / yv) ** (Dv / 2 - 1) + mp.gamma(Dv / 2 + 1) / (Dv / 2 - 2) * (4 / yv) ** (Dv / 2 - 2) \
                - mp.pi * mp.cot(mp.pi * Dv / 2) * mp.gamma(Dv - 1) / mp.gamma(Dv / 2)
            for n in range(1, 60):
                s += mp.gamma(n + Dv - 1) / (n * mp.gamma(n + Dv / 2)) * (yv / 4) ** n \
                    - mp.gamma(n + Dv / 2 + 1) / ((n - Dv / 2 + 2) * mp.gamma(n + 2)) * (yv / 4) ** (n - Dv / 2 + 2)
            vals.append(s)
        num = (vals[0] + vals[1]) / 2
        ex = 4 / yv - 2 * mp.log(yv / 4) - 1
        worst = max(worst, abs(num - ex))
    print("A4 check: max |series(46) at D=4+-1e-7 - A4| over y in {0.3,1.7,3.1} = %s" % mp.nstr(worst, 5))
    return worst < 1e-10


def main():
    ok = check_A4()
    rs = pi_.rows()
    for sC in (+1, -1):
        res = derived.assemble({"s_C": sC})
        print("\n=== s_C = %+d ===" % sC)
        for op in pi_.OPERATORS:
            tot = 0
            for comp, Xe, c in [("A", A4, 3), ("B", F4, 1), ("C", F4, 4 * sC)]:
                e = rs[op][comp]
                if e == 0:
                    continue
                e = e.subs({pi_.CAi: sp.Rational(1, 3)}).subs(D, 4)
                Xu = A4 if (comp == "C" and rs[op]["C_uses_A"]) else Xe
                tot += c * ev(e, Xu, F4)
            c4 = coeffs(tot)
            t = res[op]
            l = t["log"]
            cst = sp.expand(sp.simplify(t["fin"] + 2 * l * sp.log(2)))   # constant in ln(y/4) basis
            # ln(y/4)/y = ln y / y - 2 ln2 / y : the D=4 direct 1/y constant (ln y basis) = cst - 2 l ln 2
            exp_const_lny = sp.expand(cst - 2 * l * sp.log(2))
            checks = [
                ("y^-3 vs c_Dm1(4)", c4["y^-3"], sp.simplify(t["c_Dm1"].subs(D, 4))),
                ("y^-2 vs c_Dm2(4)", c4["y^-2"], sp.simplify(t["c_Dm2"].subs(D, 4))),
                ("1/y const", sp.simplify(c4["y^-1"]), sp.simplify(exp_const_lny)),
                ("ln y/y", c4["ln y/y"], l),
                ("ln^2 y/y", c4["ln^2 y/y"], 0),
                ("y^-4", c4["y^-4"], sp.simplify(t["c_D"].subs(D, 4))),
            ]
            good = all(sp.simplify(a - b) == 0 for _, a, b in checks)
            ok &= good
            print("%-6s agree=%s  D=4 direct: 1/y^3 %s, 1/y^2 %s, 1/y %s, ln(y)/y %s" %
                  (op, good, c4["y^-3"], c4["y^-2"], c4["y^-1"], c4["ln y/y"]))
            if not good:
                for nm, a, b in checks:
                    print("     ", nm, a, b)
    print("\nALL AGREE:", ok)


if __name__ == "__main__":
    main()
