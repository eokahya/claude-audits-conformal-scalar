"""diagnose_groups.py -- which rows were the printed Totals of Tables XI-XX computed from?  (T17 seq. pass)

Purpose
    Every f_X splits into four row groups (header implied by (62), ledger T16-7):
        f_X = C_A * A_CA + A_unit + B - C_C * C
    A_CA: C_A part of f_X(A) (term 2 of (62)); A_unit: C_A^{-1} part of f_X(A) (terms 1, 3, 4);
    B: f_X(B) (terms 5-8); C: f_X(C) (term 9).
    For each group we have two versions:
        'P' = the printed row with the ledger typo corrections (T16-8 alpha factor 1, T16-9 Table XIX C row
              with C, Table XVIII y[BF'], and the two open readings: XIX glyph I^1 / I^2, gamma1(B) 1/4 / 1/2);
        'D' = the T16 derived row (corrected_rows.py; ledger T16-10..12).
    For all 2^4 choices (and the open readings) we compute the exact-D coefficients of (1/y)^{D-1},
    (1/y)^{D-2} and list the choices that reproduce the printed Total.  This decides, Total by Total,
    whether the printed Total was computed from the printed rows, from the correct (derived) rows, or
    from neither.
Equations: Tables XI-XX (rows, Totals), (32), (46)-(48), (62), (63); T16 derived rows.
Expected result: expected_output/diagnose_groups.txt.   Runtime: about 1 min.
"""
import itertools
import sympy as sp
from engine import Fn, K, toK, to_expr, F_fn, prop, evaluate, D
import printed_inputs as pi_
from printed_targets import PRINTED
import corrected_rows as cr

CA = toK(pi_.C_A_printed)
CC = toK(pi_.C_C_printed)
GROUPS = ["A_CA", "A_unit", "B", "C"]
MULT = {"A_CA": CA, "A_unit": K(1), "B": K(1), "C": -CC}


def ev(expr, which):
    if expr == 0:
        return Fn()
    scal = {pi_.CAi: 1 / pi_.C_A_printed, pi_.CA: pi_.C_A_printed}
    return evaluate(expr, prop(which), F_fn(), scal)


def printed_group_fns(**kw):
    opts = dict(alpha_factor=1, XIX_C="corrected", eps2_yBFprime=True)
    opts.update(kw)
    g = pi_.printed_groups(**opts)
    out = {}
    for op in pi_.OPERATORS:
        r = g[op]
        out[op] = {"A_CA": ev(r["A_CA"], "A"), "A_unit": ev(r["A_unit"], "A"), "B": ev(r["B"], "B"),
                   "C": ev(r["C"], "A" if r["C_uses_A"] else "C")}
    return out


def lead(f):
    return f.coeff(-2, 1), f.coeff(-2, 2)


def main():
    der = {op: {k: v.f for k, v in grp.items()} for op, grp in cr.derived_parts().items()}
    variants = {}
    for glyph in (1, 2):
        for g1b in (sp.Rational(1, 4), sp.Rational(1, 2)):
            variants[(glyph, g1b)] = printed_group_fns(XIX_glyph=glyph, gamma1_B=g1b)
    print("Group contributions (times header factor) to [(1/y)^{D-1}, (1/y)^{D-2}], unit U")
    print("P = printed row (typo-corrected, XIX glyph I^1, gamma1(B) 1/4), D = T16 derived row\n")
    base = variants[(1, sp.Rational(1, 4))]
    for op in pi_.OPERATORS:
        print("Table %-5s %s" % (pi_.TABLE_OF[op], op))
        for gname in GROUPS:
            p = [sp.factor(to_expr(c * MULT[gname])) for c in lead(base[op][gname])]
            dd = [sp.factor(to_expr(c * MULT[gname])) for c in lead(der[op][gname])]
            same = all(sp.simplify(a - b) == 0 for a, b in zip(p, dd))
            print("   %-7s P: %-60s D: %s %s" % (gname, p, dd, "(same)" if same else ""))
    print("\nChoices reproducing the printed Totals (exact in D):")
    summary = {}
    for op in pi_.OPERATORS:
        tgt = (sp.sympify(PRINTED[op]["c_Dm1"]), sp.sympify(PRINTED[op]["c_Dm2"]))
        hits = []
        for (glyph, g1b), pv in variants.items():
            if op != "eps3" and glyph == 2:
                continue
            if op != "gamma1" and g1b != sp.Rational(1, 4):
                continue
            for choice in itertools.product("PD", repeat=4):
                tot = [K(0), K(0)]
                for gname, ch in zip(GROUPS, choice):
                    src = pv[op][gname] if ch == "P" else der[op][gname]
                    l1, l2 = lead(src)
                    tot[0] += l1 * MULT[gname]
                    tot[1] += l2 * MULT[gname]
                ok1 = sp.simplify(to_expr(tot[0]) - tgt[0]) == 0
                ok2 = sp.simplify(to_expr(tot[1]) - tgt[1]) == 0
                if ok1 and ok2:
                    hits.append(("".join(choice), glyph, g1b))
        # collapse choices that differ only in groups where P = D
        summary[op] = hits
        print("Table %-5s %-6s %s" % (pi_.TABLE_OF[op], op, hits if hits else "NONE"))
    # full derived and full printed (typo-corrected) Totals
    print("\nAll-D (corrected rows) and all-P (typo-corrected printed rows) leading coefficients vs printed:")
    for op in pi_.OPERATORS:
        for lab, src in [("all-D", der[op]), ("all-P", base[op])]:
            l1 = sum((lead(src[g])[0] * MULT[g] for g in GROUPS), K(0))
            l2 = sum((lead(src[g])[1] * MULT[g] for g in GROUPS), K(0))
            e1, e2 = sp.factor(to_expr(l1)), sp.factor(to_expr(l2))
            ok1 = sp.simplify(e1 - PRINTED[op]["c_Dm1"]) == 0
            ok2 = sp.simplify(e2 - PRINTED[op]["c_Dm2"]) == 0
            print("Table %-5s %-6s %s: (1/y)^{D-1} %s [%s]  (1/y)^{D-2} %s [%s]"
                  % (pi_.TABLE_OF[op], op, lab, e1, "=" if ok1 else "x", e2, "=" if ok2 else "x"))


if __name__ == "__main__":
    main()
