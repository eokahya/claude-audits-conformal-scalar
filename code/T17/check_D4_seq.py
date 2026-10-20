"""check_D4_seq.py -- D=4 checks of the corrected Totals and of the printed finite 1/y parts (T17 seq. pass).

Purpose
    (1) Independent D=4 evaluation of the CORRECTED coefficient functions: the T16 unit brackets are
        executed directly at D=4 on sympy expressions, with the closed-form propagators (units
        N = H^2/(16 pi^2))  F4 = B4 = C4 = 4/y,  A4 = 4/y - 2 ln(y/4) - 1  (checked in check_D4_direct.py),
        exact antiderivatives (sympy.integrate) and C_A = 3, C_C = 4.  The coefficients of 1/y^3, 1/y^2,
        1/y and ln(y)/y are compared with the D -> 4 limit of the exact-D results of derived.py
        (CORRECTED_INPUTS).  This is a third arithmetic layer (sympy at D=4) for the T16 formulas.
    (2) Diagnostic: can a prescription reproduce the printed finite 1/y coefficients?  Family
        A4 = 4/y + lam ln y + kap'  (lam, kap' free), with y-calculus (s=1) or with the x = y/4 calculus
        of ledger T15-5 (s=4: d/dy -> 4 d/dy, I -> I/4, explicit y kept), applied to
          (a) the corrected (T16) rows and (b) the typo-corrected printed rows.
Expected result: '(1) ALL AGREE: True'; (2) no common (lam, kap') in any of the four cases.
Runtime: about 2-4 min.
"""
import os
import sympy as sp
import printed_inputs as pi_
from printed_targets import PRINTED
from engine import Xf, Ff, Iop, y, D
import derived

HERE = os.path.dirname(os.path.abspath(__file__))
L = sp.Symbol("L")
lam, kap = sp.symbols("lam kap")


def make_units(s=1):
    """Execute corrected_rows.py in a fresh namespace and rebind its arithmetic to sympy at D=4."""
    ns = {"__name__": "cr_d4"}
    src = open(os.path.join(HERE, "corrected_rows.py")).read()
    exec(compile(src, "corrected_rows.py", "exec"), ns)

    def dd(f, n=1):
        return sp.expand(s**n * sp.diff(f, y, n))

    def II(f, n=1):
        for _ in range(n):
            f = sp.expand(sp.integrate(sp.expand(f), y) / s)
        return f

    def Bop4(g):
        return dd(g, 2) * (4 * y - y**2) + dd(g) * (4 * (2 - y))

    def add4(*dicts, coeffs=None):
        out = {}
        coeffs = coeffs or [1] * len(dicts)
        for dct, c in zip(dicts, coeffs):
            for k, g in dct.items():
                out[k] = sp.expand(out.get(k, 0) + g * c)
        return out
    ns.update({"d": dd, "I": II, "Bop": Bop4, "add": add4, "D": sp.Integer(4), "Y": y,
               "n0": sp.Integer(1), "m2": sp.Integer(2)})
    return ns


def derived_f4(A4, F4, s=1):
    ns = make_units(s)
    B4 = C4 = F4
    u1, u2, u34 = ns["U1"](A4, F4), ns["U2"](A4, F4), ns["U34"](A4, F4)
    u5, u67, u8, u9 = ns["U5"](B4, F4), ns["U67"](B4, F4), ns["U8"](B4, F4), ns["U2"](C4, F4)
    out = {}
    for op in pi_.OPERATORS:
        out[op] = sp.expand(3 * u2.get(op, 0) - u1.get(op, 0) - u34.get(op, 0) + u5.get(op, 0)
                            + u67.get(op, 0) + u8.get(op, 0) - 4 * u9.get(op, 0))
    return out


def ev(expr, Xe, Fe, s=1):
    def rec(e):
        if isinstance(e, Iop):
            g = rec(e.args[0])
            for _ in range(int(e.args[1])):
                g = sp.integrate(sp.expand(g), y) / s
            return g
        if e.is_Add:
            return sp.Add(*[rec(a) for a in e.args])
        if e.is_Mul:
            return sp.Mul(*[rec(a) for a in e.args])
        if isinstance(e, sp.Derivative):
            n = sum(c for v, c in e.variable_count)
            return s**n * sp.diff(rec(e.expr), y, n)
        if e.func == Xf:
            return Xe
        if e.func == Ff:
            return Fe
        if e.is_Pow:
            return rec(e.base) ** e.exp
        return e
    return sp.expand(rec(sp.sympify(expr)))


def printed_f4(A4, F4, s=1):
    g = pi_.printed_groups(alpha_factor=1, XIX_C="corrected", eps2_yBFprime=True)
    out = {}
    for op in pi_.OPERATORS:
        r = g[op]
        tot = 0
        for grp, X4, c in [("A_CA", A4, 3), ("A_unit", A4, 1), ("B", F4, 1), ("C", F4, -4)]:
            e = r[grp]
            if e == 0:
                continue
            tot += c * ev(sp.sympify(e).subs({pi_.CAi: sp.Rational(1, 3)}).subs(D, 4), X4, F4, s)
        out[op] = sp.expand(tot)
    return out


def coeffs(g):
    g = sp.expand(sp.expand_log(g, force=True))
    g = sp.expand(g.subs(sp.log(y), L))
    out = {}
    for k in (-4, -3, -2, -1):
        c = sp.expand(g.coeff(y, k))
        out[k] = sp.expand(c.coeff(L, 0) / 256)
        if k == -1:
            out["ln"] = sp.expand(c.coeff(L, 1) / 256)
            out["ln2"] = sp.expand(c.coeff(L, 2) / 256)
    return out


def part1():
    print("(1) corrected rows at D=4 (sympy) vs D->4 limit of exact-D derived.py")
    A4 = 4 / y - 2 * sp.log(y / 4) - 1
    F4 = sp.Integer(4) / y
    f4 = derived_f4(A4, F4)
    ref = derived.corrected_outputs()
    ok = True
    for op in pi_.OPERATORS:
        c = coeffs(f4[op])
        t = ref[op]
        cst_lny = sp.expand(t["c_fin"] - 2 * t["l_fin"] * sp.log(2))
        pairs = [(c[-4], t["c_D"].subs(D, 4)), (c[-3], t["c_Dm1"].subs(D, 4)), (c[-2], t["c_Dm2"].subs(D, 4)),
                 (c[-1], cst_lny), (c["ln"], t["l_fin"]), (c["ln2"], 0)]
        good = all(sp.simplify(a - b) == 0 for a, b in pairs)
        ok &= good
        print("  %-6s agree=%s  1/y^3 %s, 1/y^2 %s, 1/y %s, ln(y)/y %s" % (op, good, c[-3], c[-2],
                                                                        sp.nsimplify(c[-1]), c["ln"]))
    print("(1) ALL AGREE:", ok)
    return ok


def part2():
    print("\n(2) prescription scan for the printed finite 1/y parts (A4 = 4/y + lam ln y + kap')")
    A4 = 4 / y + lam * sp.log(y) + kap
    F4 = sp.Integer(4) / y
    for lab, fun in [("corrected rows", derived_f4), ("typo-corrected printed rows", printed_f4)]:
        for s in (1, 4):
            f4 = fun(A4, F4, s)
            eqs = []
            print("  --- %s, %s-calculus ---" % (lab, "y" if s == 1 else "x=y/4"))
            for op in pi_.OPERATORS:
                c = coeffs(f4[op])
                eqs.append(c[-1] - PRINTED[op]["fin"])
                print("    %-6s 1/y: %-30s ln(y)/y: %-14s printed: %s" % (op, c[-1], c["ln"], PRINTED[op]["fin"]))
            sol = sp.solve(eqs, [lam, kap], dict=True)
            print("    common (lam, kap'):", sol if sol else "none")


if __name__ == "__main__":
    part1()
    part2()
