"""check_totals.py -- compare the derived Totals of Paper B Tables XI-XX with the printed ones.

Purpose
    1. For s_C = +1 (header sign) and s_C = -1 (sign of (62)), and for both readings of the Table XIX
       C row, compare every derived coefficient [(1/y)^D, (1/y)^{D-1}, (1/y)^{D-2}, finite 1/y,
       ln(y/4)/y] with printed_targets.PRINTED.
    2. Redundancy of the operator basis: gamma3 = gamma2 + 2 gamma1 and eps3 = eps2 + 2 eps1 (as operators,
       from the definitions in the table captions), so only f_gamma1 + 2 f_gamma3, f_gamma2 + f_gamma3,
       f_eps1 + 2 f_eps3, f_eps2 + f_eps3 are unambiguous.  Compare these combinations too.
    3. Diagnostics for every mismatching divergent coefficient: printed - derived, and the
       single-term (or same-term-in-A-and-C-rows) sign flips / omissions / doublings that would
       reproduce the printed value.
Inputs: printed rows (printed_inputs.py) via derived.assemble; printed Totals (printed_targets.py).
Expected result: see expected_output/check_totals.txt.   Runtime: about 3-5 min.
"""
import sympy as sp
import derived
import printed_inputs as pi_
from printed_targets import PRINTED
from engine import evaluate, F_fn, prop, to_expr, toK, D

KEYS = ["c_Dm1", "c_Dm2", "fin"]


def const_lnx(t):
    """Finite D=4 part c/y + l ln(y/4)/y : return (c, l)."""
    l = t["log"]
    c = sp.expand(sp.simplify(t["fin"] + 2 * l * sp.log(2)))
    return c, l


def compare(res, label):
    print("\n=== %s ===" % label)
    n_ok = 0
    n = 0
    for op in pi_.OPERATORS:
        t = res[op]
        c, l = const_lnx(t)
        der = {"c_Dm1": t["c_Dm1"], "c_Dm2": t["c_Dm2"], "fin": c}
        flags = []
        for k in KEYS:
            ok = sp.simplify(der[k] - PRINTED[op][k]) == 0
            n += 1
            n_ok += ok
            flags.append("%s:%s" % (k, "ok" if ok else "DIFF"))
        print("Table %-5s %-6s c_D=%s  %s   ln(y/4)/y: %s" % (pi_.TABLE_OF[op], op, t["c_D"], " ".join(flags), l))
        for k in KEYS:
            if sp.simplify(der[k] - PRINTED[op][k]) != 0:
                print("      %-6s derived %s   printed %s" % (k, sp.factor(der[k]), sp.factor(PRINTED[op][k])))
    print("  agreement: %d of %d printed numbers" % (n_ok, n))
    return n_ok


def combos(res, label):
    print("\n--- redundancy-invariant combinations (%s) ---" % label)

    def get(op, k):
        t = res[op]
        if k == "fin":
            return const_lnx(t)[0]
        return t[k]
    for name, (o1, w1, o2, w2) in {"gamma1+2gamma3": ("gamma1", 1, "gamma3", 2),
                                    "gamma2+gamma3": ("gamma2", 1, "gamma3", 1),
                                    "eps1+2eps3": ("eps1", 1, "eps3", 2),
                                    "eps2+eps3": ("eps2", 1, "eps3", 1)}.items():
        for k in KEYS:
            dv = sp.factor(w1 * get(o1, k) + w2 * get(o2, k))
            pv = sp.factor(w1 * PRINTED[o1][k] + w2 * PRINTED[o2][k])
            ok = sp.simplify(dv - pv) == 0
            print("  %-15s %-6s %s  derived %s | printed %s" % (name, k, "ok  " if ok else "DIFF", dv, pv))


def term_contribs(op, inputs):
    """Contributions of every top-level term of every row to c_Dm1 and c_Dm2 (with header factors)."""
    rs = pi_.rows(inputs["variant"])
    r = rs[op]
    CA, CC, sC = inputs["C_A"], inputs["C_C"], inputs["s_C"]
    scal = {pi_.CAi: 1 / CA}
    Fs = F_fn()
    out = []
    for comp, fac, X in [("A", CA, "A"), ("B", 1, "B"), ("C", sC * CC, "A" if r["C_uses_A"] else "C")]:
        e = sp.expand(r[comp]) if r[comp] != 0 else 0
        if e == 0:
            continue
        terms = e.args if e.is_Add else [e]
        for i, tm in enumerate(terms):
            f = evaluate(tm, prop(X), Fs, scal)
            out.append((comp, i, tm, sp.simplify(fac * to_expr(f.coeff(-2, 1))), sp.simplify(fac * to_expr(f.coeff(-2, 2)))))
    return out


def diagnose(res, inputs):
    print("\n--- diagnostics for mismatching divergent coefficients (s_C = %+d) ---" % inputs["s_C"])
    for op in pi_.OPERATORS:
        bad = [k for k in ("c_Dm1", "c_Dm2") if sp.simplify(res[op][k] - PRINTED[op][k]) != 0]
        if not bad:
            continue
        tc = term_contribs(op, inputs)
        for k in bad:
            idx = 3 if k == "c_Dm1" else 4
            diff = sp.factor(PRINTED[op][k] - res[op][k])
            print("  %s %s: printed - derived = %s" % (op, k, diff))
            hits = []
            for t in tc:
                for lab, m in (("sign flip", -2), ("omitted", -1), ("doubled", 1)):
                    if t[idx] != 0 and sp.simplify(diff - m * t[idx]) == 0:
                        hits.append("%s of %s-row term %s" % (lab, t[0], t[2]))
            # same term in A and C rows (rows share a template)
            for ta in [t for t in tc if t[0] == "A"]:
                for tcn in [t for t in tc if t[0] == "C"]:
                    if sp.simplify(ta[2].subs(pi_.CAi, 0) - tcn[2]) == 0 and ta[2].subs(pi_.CAi, 0) != 0:
                        s = ta[idx] + tcn[idx]
                        for lab, m in (("sign flip", -2), ("omitted", -1), ("doubled", 1)):
                            if s != 0 and sp.simplify(diff - m * s) == 0:
                                hits.append("%s of the A- and C-row term %s" % (lab, tcn[2]))
            if sp.simplify(diff + 2 * res[op][k]) == 0:
                hits.append("overall sign of the coefficient")
            if res[op][k] != 0 and sp.simplify(PRINTED[op][k] / res[op][k]).is_number:
                hits.append("ratio printed/derived = %s" % sp.simplify(PRINTED[op][k] / res[op][k]))
            print("      single-change explanations:", hits if hits else "none found")


if __name__ == "__main__":
    base = dict(pi_.DEFAULT_INPUTS)
    for sC in (+1, -1):
        for v in ("literal", "corrected"):
            inp = dict(base, s_C=sC, variant={"XIX_C": v})
            res = derived.assemble(inp)
            compare(res, "s_C = %+d (%s), Table XIX C row %s" % (sC, "header" if sC > 0 else "(62)", v))
            combos(res, "s_C = %+d, XIX C %s" % (sC, v))
            if v == "literal":
                diagnose(res, inp)
