"""compare_seq.py -- printed Totals of Tables XI-XX against the CORRECTED Totals (T17 sequential pass).

Purpose
    1. Per Total: printed vs corrected (T16 derived rows, header -C_C) for (1/y)^D, (1/y)^{D-1},
       (1/y)^{D-2} (exact in D), the finite D=4 1/y constant and the ln(y/4)/y coefficient.
    2. Redundancy-invariant combinations (gamma3 = 2 gamma1 + gamma2, eps3 = 2 eps1 + eps2 as operators):
       f_g1 + 2 f_g3, f_g2 + f_g3, f_e1 + 2 f_e3, f_e2 + f_e3.
    3. Representation-independent test: the canonical form (aa')^{D/2-1} H^4 [p^2 Phi_pp + p s Phi_ps +
       s^2 Phi_ss] (opmaps.canon of T16, copy in t16ref/) of sum_X X[f_X], built from the printed and from
       the corrected leading coefficients, with unknown symbols for the unprinted y^{3-D}, y^{4-D}
       coefficients.  Only the powers of Phi that do not involve the unknowns are compared.
    4. Exact-D data of the 1/y slot of the corrected Totals for the localization (T23/T24):
       a(D) (coefficient of y^{3-D}, unit U) and b(D) (coefficient of y^{1-D/2}, unit U G1/g).
Expected result: expected_output/compare_seq.txt.   Runtime: about 1 min.
"""
import os
import sys
import sympy as sp
import derived
import printed_inputs as pi_
from printed_targets import PRINTED
from engine import D, P, to_expr
import corrected_rows as cr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "t16ref"))
from powcalc import PS, Y  # noqa: E402
from opmaps import canon   # noqa: E402

COR = derived.corrected_outputs()


def part1():
    print("1. Printed Totals vs corrected Totals (Delta = printed - corrected)")
    for op in pi_.OPERATORS:
        t, p = COR[op], PRINTED[op]
        print("Table %-5s %-6s" % (pi_.TABLE_OF[op], op))
        print("   (1/y)^D      corrected %s ; printed 0" % t["c_D"])
        for k, lab in [("c_Dm1", "(1/y)^{D-1}"), ("c_Dm2", "(1/y)^{D-2}")]:
            dlt = sp.factor(sp.sympify(p[k]) - t[k])
            print("   %-12s corrected %-55s printed %-50s Delta %s" % (lab, sp.factor(t[k]), sp.factor(p[k]),
                                                                      "0" if dlt == 0 else dlt))
            if dlt != 0:
                print("                Delta at D=4: %s" % sp.simplify(dlt.subs(D, 4)))
        print("   D=4 1/y      corrected [%s + (%s) ln(y/4)] ; printed %s (no ln term)"
              % (t["c_fin"], t["l_fin"], p["fin"]))


def part2():
    print("\n2. Redundancy-invariant combinations")
    for name, (o1, w1, o2, w2) in {"gamma1+2gamma3": ("gamma1", 1, "gamma3", 2),
                                    "gamma2+gamma3": ("gamma2", 1, "gamma3", 1),
                                    "eps1+2eps3": ("eps1", 1, "eps3", 2),
                                    "eps2+eps3": ("eps2", 1, "eps3", 1)}.items():
        for k in ("c_Dm1", "c_Dm2"):
            cv = sp.factor(w1 * COR[o1][k] + w2 * COR[o2][k])
            pv = sp.factor(w1 * sp.sympify(PRINTED[o1][k]) + w2 * sp.sympify(PRINTED[o2][k]))
            print("   %-15s %-6s corrected %-50s printed %-45s %s" % (name, k, cv, pv,
                                                                       "=" if sp.simplify(cv - pv) == 0 else "DIFF"))
        cv = w1 * COR[o1]["c_fin"] + w2 * COR[o2]["c_fin"]
        pv = w1 * PRINTED[o1]["fin"] + w2 * PRINTED[o2]["fin"]
        print("   %-15s D=4 1/y corrected %s, printed %s" % (name, cv, pv))


def part3():
    print("\n3. Canonical form, coefficients free of the unprinted y^{3-D}, y^{4-D} coefficients")
    us = {}

    def series(src, op):
        u3, u4 = sp.symbols("u3_%s_%s u4_%s_%s" % (op, src, op, src))
        us.setdefault(src, []).extend([u3, u4])
        if src == "P":
            c1, c2 = sp.sympify(PRINTED[op]["c_Dm1"]), sp.sympify(PRINTED[op]["c_Dm2"])
        else:
            c1, c2 = COR[op]["c_Dm1"], COR[op]["c_Dm2"]
        return PS({1 - D: c1, 2 - D: c2, 3 - D: u3, 4 - D: u4})
    cp = canon({op: series("P", op) for op in pi_.OPERATORS})
    cc = canon({op: series("C", op) for op in pi_.OPERATORS})
    unknowns = set(us["P"]) | set(us["C"])
    for name, a, b in zip(("Phi_pp", "Phi_ps", "Phi_ss"), cp, cc):
        diff = a - b
        for s, c in sorted(diff.d.items(), key=lambda kv: sp.sympify(kv[0]).subs(D, 4)):
            c = sp.factor(sp.simplify(c))
            if c.free_symbols & unknowns:
                continue
            pv = sp.factor(sp.simplify(a.d.get(s, 0)))
            cv = sp.factor(sp.simplify(b.d.get(s, 0)))
            print("   %s  y^(%s):  printed %s | corrected %s | %s" % (name, s, pv, cv, "=" if c == 0 else "DIFF"))


def part4():
    print("\n4. Exact-D 1/y slot of the corrected Totals: a(D) y^{3-D} [unit U] + b(D) y^{1-D/2} [unit U G1/g]")
    f = cr.derived_f()
    for op in pi_.OPERATORS:
        a = sp.factor(to_expr(f[op].coeff(-2, 3)))
        b = sp.factor(to_expr(f[op].coeff(-1, 1)))
        print("   %-6s a = %s" % (op, a))
        print("   %-6s b = %s" % ("", b))


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
