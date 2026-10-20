"""check_totals.py -- compare the derived Totals of Paper B Tables XXI-XXXI with the printed ones, and
diagnose the mismatches.

Purpose
    1. Default readings: compare every derived coefficient [(1/y)^D, (1/y)^{D-1}, (1/y)^{D-2}, finite 1/y]
       with printed_targets.PRINTED.  The finite part is given both as c/y + l ln(y)/y and as
       c'/y + l ln(y/4)/y (c' = c + 2 l ln 2; x = y/4 is the variable of the paper's Tables II, X).
    2. Reading variants (Table XXIV f(B) with the sign of +2(D^2-1)(yI[F'B'']) reversed; Table XXVIII f(4C) A'' -> C'', missing sign in f_eps1(B), the 'regular' header
       of Table XXVIII; Table XXX with +C4 f(4A); Table XXXI with I^3[FX^(3)], and with f_delta(4A)).
    3. Redundancy of the operator basis: gamma3 = gamma2 + 2 gamma1, eps3 = eps2 + 2 eps1 (from the
       captions), so only f_g1 + 2 f_g3, f_g2 + f_g3, f_e1 + 2 f_e3, f_e2 + f_e3 are unambiguous.
    4. Row-by-row contributions to each divergent coefficient and to the D=4 1/y slot.
    5. Single-change diagnostics: which one sign flip / omission / doubling of a printed term (in one
       row, or in an nA row and its nC copy together), or which change of one header coefficient,
       would reproduce the printed exact-D coefficients.
    6. The hypothesis 'printed 1/y = (1/y)^{D-3} coefficient at D=4, integer-power parts dropped'.
Inputs: printed rows/headers (printed_inputs.py) via derived; printed Totals (printed_targets.py).
Expected result: see expected_output/check_totals.txt.   Runtime: about 3-6 min.
"""
import itertools
import sympy as sp
import derived
import printed_inputs as pi_
from printed_targets import PRINTED
from engine import Fn, toK, to_expr, D

KEYS = ["c_D", "c_Dm1", "c_Dm2"]
OPS = pi_.OPERATORS
C = pi_.C_PRINTED


def same(a, b):
    return sp.simplify(sp.sympify(a) - sp.sympify(b)) == 0


def lnx_form(t):
    return sp.nsimplify(sp.simplify(t["fin"] + 2 * t["log"] * sp.log(2))), t["log"]


def compare(res, label, ops=OPS):
    print("\n=== %s ===" % label)
    n_ok = n = 0
    for op in ops:
        t, p = res[op], PRINTED[op]
        flags = []
        for k in KEYS:
            ok = same(t[k], p[k])
            n += 1
            n_ok += ok
            flags.append("%s:%s" % (k, "ok" if ok else "DIFF"))
        cx, l = lnx_form(t)
        okf = (l == 0 and same(t["fin"], p["fin"]))
        n += 1
        n_ok += okf
        flags.append("1/y:%s" % ("ok" if okf else "DIFF"))
        print("Table %-6s %-6s %s" % (pi_.TABLE_OF[op], op, " ".join(flags)))
        for k in KEYS:
            if not same(t[k], p[k]):
                print("      %-6s derived %s   printed %s   (printed-derived = %s)"
                      % (k, sp.factor(t[k]), sp.factor(p[k]), sp.factor(sp.sympify(p[k]) - t[k])))
        print("      1/y    derived %s/y + %s ln(y)/y  =  %s/y + %s ln(y/4)/y   printed %s/y  [1/y printed: %s]"
              % (t["fin"], t["log"], cx, l, p["fin"], p["fin_printed"]))
        if t["pole"] != 0 or t["extra"]:
            print("      WARNING pole %s extra %s" % (t["pole"], t["extra"]))
    print("  agreement: %d of %d compared numbers" % (n_ok, n))


def combos(res, label):
    print("\n--- redundancy-invariant combinations (%s) ---" % label)
    for a, b, w, name in [("gamma1", "gamma3", 2, "g1+2g3"), ("gamma2", "gamma3", 1, "g2+g3"),
                          ("eps1", "eps3", 2, "e1+2e3"), ("eps2", "eps3", 1, "e2+e3")]:
        for k in KEYS + ["fin"]:
            der = sp.factor(res[a][k] + w * res[b][k]) if k != "fin" else None
            if k == "fin":
                la = res[a]["log"] + w * res[b]["log"]
                der = sp.simplify(res[a]["fin"] + w * res[b]["fin"])
                pr = PRINTED[a]["fin"] + w * PRINTED[b]["fin"]
                print("  %-7s 1/y    derived %s/y + %s ln(y)/y | printed %s/y" % (name, der, la, pr))
                continue
            pr = sp.factor(PRINTED[a][k] + w * PRINTED[b][k])
            print("  %-7s %-6s %s  derived %s | printed %s" % (name, k, "ok  " if same(der, pr) else "DIFF", der, pr))


def contrib(op, label, expr, coef):
    f = derived.eval_row(expr, "4A" if label == "delta4A" else label).scale(toK(sp.sympify(coef).subs(C)))
    return f


def vec(f):
    return [sp.factor(to_expr(f.coeff(-2, j))) for j in (0, 1, 2)]


def row_table(op, rowset, hdrs):
    print("\n  Table %s (%s): row contributions [(1/y)^D, (1/y)^{D-1}, (1/y)^{D-2}] and D=4 1/y slot pieces"
          % (pi_.TABLE_OF[op], op))
    for coef, lab in hdrs[op]:
        f = contrib(op, lab, rowset[op][lab], coef)
        v = vec(f)
        a3 = sp.factor(to_expr(f.coeff(-2, 3)))
        b1 = sp.factor(to_expr(f.coeff(-1, 1)))
        print("    %-4s * f(%-3s): %s ; (1/y)^{D-3}: %s ; half x int y^{1-D/2}: %s" % (coef, lab, v, a3, b1))


def diagnostics(op, res, rowset, hdrs):
    target = [sp.sympify(PRINTED[op][k]) - res[op][k] for k in KEYS]
    if all(same(x, 0) for x in target):
        return
    print("\n  Table %s (%s): printed - derived = %s" % (pi_.TABLE_OF[op], op, [sp.factor(x) for x in target]))
    cands = []
    # single terms and A/C-paired terms
    terms = {}
    for coef, lab in hdrs[op]:
        for t in sp.Add.make_args(rowset[op][lab]):
            v = vec(contrib(op, lab, t, coef))
            terms[(lab, t)] = v
    pairs = {}
    for (lab, t), v in terms.items():
        if lab in ("3A", "4A") and (lab[0] + "C", t) in terms:
            v2 = terms[(lab[0] + "C", t)]
            pairs[(lab + "+" + lab[0] + "C", t)] = [sp.factor(a + b) for a, b in zip(v, v2)]
    for dct, kind in ((terms, "term"), (pairs, "pair")):
        for (lab, t), v in dct.items():
            if all(same(x, 0) for x in v):
                continue
            for mult, name in ((-2, "flip"), (-1, "drop"), (1, "double")):
                m = [same(mult * a - b, 0) for a, b in zip(v, target)]
                cands.append((sum(m), m, "%s %s of %s in f(%s)" % (kind, name, t, lab)))
    # header coefficients
    Cs = [pi_.C1, pi_.C2, pi_.C3, pi_.C4]
    for i, (coef, lab) in enumerate(hdrs[op]):
        f1 = derived.eval_row(rowset[op][lab], "4A" if lab == "delta4A" else lab)
        base = vec(f1)
        alts = [(-coef, "flip"), (0, "drop")] + [(s * c, "replace by %s" % (s * c)) for c in Cs for s in (1, -1)
                                                    if s * c != coef]
        for newc, name in alts:
            dc = sp.sympify(newc - coef).subs(C)
            v = [sp.factor(dc * b) for b in base]
            m = [same(a - b, 0) for a, b in zip(v, target)]
            cands.append((sum(m), m, "header %s of %s*f(%s)" % (name, coef, lab)))
    full = [c for c in cands if c[0] == 3]
    print("    single changes reproducing all three printed exact-D coefficients: %s"
          % ([c[2] for c in full] if full else "none"))
    for j, k in enumerate(KEYS):
        if same(target[j], 0):
            continue
        part = [c[2] for c in cands if c[1][j]]
        print("    single changes reproducing printed %s alone: %d%s" % (k, len(part), (": " + "; ".join(part[:6])) if part else ""))


if __name__ == "__main__":
    res = derived.assemble()
    compare(res, "printed rows and headers, default readings")
    variants = [({"XXIV_B": "flipped"}, ["gamma1"]), ({"XXVIII_4C": "corrected"}, ["eps1"]), ({"XXVIII_B": "minus"}, ["eps1"]),
                ({"XXVIII_hdr": "regular"}, ["eps1"]), ({"XXVIII_hdr": "regular", "XXVIII_4C": "corrected"}, ["eps1"]),
                ({"XXX_4A": "added"}, ["eps3"]), ({"XXXI_4A": "corrected"}, ["zeta"]),
                ({"XXXI_hdr": "delta4A"}, ["zeta"])]
    allvar = {}
    for var, ops in variants:
        r = derived.assemble({"variant": var})
        compare(r, "variant %s" % var, ops)
    combos(res, "default readings")
    rall = derived.assemble({"variant": {"XXIV_B": "flipped", "XXVIII_4C": "corrected", "XXX_4A": "added",
                                         "XXXI_4A": "corrected"}})
    combos(rall, "XXIV f(B) sign flipped, XXVIII 4C corrected, XXX +C4 f(4A), XXXI I^3[FX^(3)]")

    print("\n=== hypothesis: printed 1/y = (1/y)^{D-3} coefficient at D=4 (integer-power parts dropped) ===")
    for op in OPS:
        a3 = res[op]["a3"]
        lim = sp.limit(a3, D, 4)
        print("  Table %-6s %-6s a3(D->4) = %s   full finite = %s + %s ln y   printed %s"
              % (pi_.TABLE_OF[op], op, lim, res[op]["fin"], res[op]["log"], PRINTED[op]["fin"]))

    print("\n=== row-by-row contributions (default readings) ===")
    rowset, hdrs = pi_.rows(), pi_.headers()
    for op in OPS:
        row_table(op, rowset, hdrs)

    print("\n=== single-change diagnostics for the exact-D coefficients (default readings) ===")
    for op in OPS:
        diagnostics(op, res, rowset, hdrs)
