"""compare_seq.py -- T22 sequential pass: printed Totals of Tables XXI-XXXI against the corrected Totals.

Purpose
  1. Per Table: the printed Total against the Totals of (a) the literal printed rows (first draft),
     (b) the typo-corrected printed rows/headers, (c) R1 (paper decomposition, minimally completed),
     (d) R2 (T20/T21 derived rows), (e) R3 (unique {gamma1, gamma2, eps2} form of the corrected kernel):
     exact-D coefficients of (1/y)^{D+1}, (1/y)^D, (1/y)^{D-1}, (1/y)^{D-2}, and the D=4 1/y term.
  2. Which rows were the printed Totals computed from?  For every Table and every choice of the row groups
     (2A), (B), (3A,3C), (4A,4C) among {typo-fixed printed 'P', literal printed 'L', R1, R2}, and of the
     open header/reading switches (XXIV f(B) sign; XXVIII 2A and 3A header coefficients, 4C A'' and the
     f(B) line-2 sign; XXX +C4 f(4A); XXXI f(4A) readings), test whether the exact-D (1/y)^D, (1/y)^{D-1},
     (1/y)^{D-2} coefficients reproduce the printed Total.
Equations: Tables XXI-XXXI (rows, headers, Totals), (32), (46)-(48), (105); corrected rows of
  corrected_rows.py (ledger T20-2..4, T21-1..3).
Expected: expected_output/compare_seq.txt.   Runtime: about 3 min.
"""
import itertools
import sympy as sp
import corrected_rows as cr
import derived
import printed_inputs as pi_
from printed_targets import PRINTED
from engine import Fn, toK, to_expr, D

OPS = pi_.OPERATORS
CV = cr.CVAL


def cf(f, j, m=-2):
    return sp.factor(to_expr(f.coeff(m, j))) if f is not None else 0


def part1():
    print("1. Printed Totals against the Totals of the various row sets")
    print("   slots: c_{D+1}, c_D, c_{D-1}, c_{D-2} exact in D (unit U); D=4 1/y as [c + l ln(y/4)] (unit H^4/pi^4)")
    srcs = [("literal printed rows", None), ("typo-fixed printed", "typofixed"), ("R1", "R1"), ("R2", "R2"),
            ("R3", "R3")]
    res = {}
    for name, s in srcs:
        res[name] = derived.assemble({"source": s} if s else None)
    tots = {name: (cr.totals(s) if s else cr.totals("printed")) for name, s in srcs}
    for op in OPS:
        p = PRINTED[op]
        print("\nTable %s (%s): printed c_D %s | c_{D-1} %s | c_{D-2} %s | 1/y %s"
              % (pi_.TABLE_OF[op], op, p["c_D"], sp.factor(p["c_Dm1"]), sp.factor(p["c_Dm2"]), p["fin"]))
        for name, s in srcs:
            t = res[name][op]
            l = t["log"]
            c4 = sp.nsimplify(sp.simplify(t["fin"] + 2 * sp.log(2) * l))
            cD1 = cf(tots[name][op], -1)
            m = ["=" if sp.simplify(sp.sympify(p[k]) - t[k]) == 0 else "x" for k in ("c_D", "c_Dm1", "c_Dm2")]
            mf = "=" if (l == 0 and sp.simplify(c4 - p["fin"]) == 0) else "x"
            print("   %-21s c_{D+1} %s | c_D %s [%s] | c_{D-1} %s [%s] | c_{D-2} %s [%s] | 1/y %s + %s ln(y/4) [%s]"
                  % (name, cD1, t["c_D"], m[0], t["c_Dm1"], m[1], t["c_Dm2"], m[2], c4, l, mf))


def label_rows(variant):
    return {lab: cr.label_fn(r, lab) for lab, r in cr.printed_label_rows(variant).items()}


def part2():
    print("\n\n2. Which rows reproduce the printed Total?  Exact-D (c_D, c_{D-1}, c_{D-2}) and the D=4 1/y term")
    print("   groups (2A), (B), (3A,3C), (4A,4C), each from P = typo-fixed printed, L = literal printed, R1, R2;")
    print("   (1A), (7A) printed (confirmed by T20).  'div' = exact-D coefficients reproduced, '1/y' = D=4 term reproduced")
    print("   (finite part c and no ln(y/4) term).")
    base_var = dict(cr.TYPO_FIXED)
    sources = {"P": cr.build("typofixed"), "R1": cr.build("R1"), "R2": cr.build("R2"),
               "L": label_rows(pi_.VARIANT_DEFAULTS)}
    extra = {"Bflip": label_rows(dict(base_var, XXIV_B="flipped"))["B"],
             "Bminus": label_rows(dict(base_var, XXVIII_B="minus"))["B"]}
    groups = {"2A": ["2A"], "B": ["B"], "3": ["3A", "3C"], "4": ["4A", "4C"]}
    choices = ["P", "L", "R1", "R2"]
    Hc0 = {lab: toK(sp.sympify(c).subs(CV)) for lab, c in cr.HEAD_COEF.items()}
    fcache = {}

    def piece(op, lab, src, Bsrc, c):
        """weighted row of one label: (c_D, c_{D-1}, c_{D-2}) and (pole, fin, log) of its D=4 1/y slot"""
        key = (op, lab, src, Bsrc, str(c))
        if key not in fcache:
            if lab == "B" and Bsrc and src in ("P", "L"):
                row = extra[Bsrc].get(op, Fn())
            else:
                row = sources[src].get(lab, {}).get(op, Fn())
            row = row.scale(c)
            div = [row.coeff(-2, 0), row.coeff(-2, 1), row.coeff(-2, 2)]
            fp = derived.finite_part(row.coeff(-2, 3), row.coeff(-1, 1)) if (row.coeff(-2, 3) != 0 or row.coeff(-1, 1) != 0) else (0, 0, 0)
            fcache[key] = (div, fp)
        return fcache[key]

    hdr_vars = {"eps1": [("printed hdr -C2 f(2A) +C2 f(3A)", {"2A": toK(-CV[cr.C2]), "3A": toK(CV[cr.C2])}),
                         ("-C2 f(2A), -C2 f(3A)", {"2A": toK(-CV[cr.C2])}),
                         ("-C1 f(2A), +C2 f(3A)", {"3A": toK(CV[cr.C2])}),
                         ("corrected hdr -C1 f(2A), -C2 f(3A)", {})],
                "eps3": [("printed hdr (no f(4A))", {"4A": toK(0)}), ("corrected hdr +C4 f(4A)", {})]}
    summary = {}
    for op in OPS:
        p = PRINTED[op]
        target = [sp.sympify(p["c_D"]), sp.sympify(p["c_Dm1"]), sp.sympify(p["c_Dm2"])]
        hv = hdr_vars.get(op, [("corrected headers", {})])
        Bs = [None, "Bflip"] if op == "gamma1" else ([None, "Bminus"] if op == "eps1" else [None])
        hits_div, hits_fin, hits_both, n = [], [], [], 0
        for (hname, hdr) in hv:
            for Bsrc in Bs:
                for combo in itertools.product(choices, repeat=4):
                    pick = dict(zip(groups, combo))
                    div = [K0 for K0 in (toK(0), toK(0), toK(0))]
                    pole = fin = log = 0
                    parts = [("1A", "P"), ("7A", "P")] + [(lab, pick[g]) for g, labs in groups.items() for lab in labs]
                    for lab, src in parts:
                        c = hdr.get(lab, Hc0[lab])
                        dv, fp = piece(op, lab, src, Bsrc, c)
                        div = [a + b for a, b in zip(div, dv)]
                        pole, fin, log = pole + fp[0], fin + fp[1], log + fp[2]
                    n += 1
                    okd = all(sp.simplify(to_expr(a) - b) == 0 for a, b in zip(div, target))
                    log = sp.simplify(log)
                    c4 = sp.nsimplify(sp.simplify(fin + 2 * sp.log(2) * log))
                    okf = (sp.simplify(pole) == 0 and log == 0 and sp.simplify(c4 - p["fin"]) == 0)
                    lab_ = "%s; B-reading %s; %s" % (hname, Bsrc or "default", "".join("%s:%s " % kv for kv in pick.items()))
                    if okd:
                        hits_div.append(lab_)
                    if okf:
                        hits_fin.append(lab_)
                    if okd and okf:
                        hits_both.append(lab_)
        summary[op] = (n, len(hits_div), len(hits_fin), len(hits_both))
        print("\nTable %-6s %-6s: %d combinations; div reproduced by %d, 1/y by %d, both by %d"
              % (pi_.TABLE_OF[op], op, n, len(hits_div), len(hits_fin), len(hits_both)))
        for name, hl in (("both", hits_both), ("div only", [h for h in hits_div if h not in hits_both]),
                         ("1/y only", [h for h in hits_fin if h not in hits_both])):
            if hl:
                print("    %s (%d):" % (name, len(hl)))
                for h in hl[:8]:
                    print("       ", h)
                if len(hl) > 8:
                    print("        ... (%d more)" % (len(hl) - 8))
    return summary


if __name__ == "__main__":
    import time
    t0 = time.time()
    part1()
    part2()
    print("\nruntime %.0f s" % (time.time() - t0))
