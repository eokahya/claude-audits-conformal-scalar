"""check_canon_D4.py -- representation-independent D=4 test of the printed Totals of Tables XI-XX (T17, seq.).

Purpose
    The ten Totals f_X enter only through the kernel  sum_X X[f_X], and the operators are redundant
    (gamma3 = 2 gamma1 + gamma2, eps3 = 2 eps1 + eps2, and more).  A difference between a printed Total and
    our Total is a real (pointwise, x != x') error only if it changes the canonical form
        sum_X X[f_X] = (aa')^{D/2-1} H^4 [p^2 Phi_pp + p s Phi_ps + s^2 Phi_ss],  p = aa', s = a^2 + a'^2,
    which is unique because p, s and y are independent.  In general D the printed data fix only the
    orders y^{-D-3}, y^{-D-2} of Phi (compare_seq.py, part 3: both vanish for printed and corrected).
    At D = 4 the printed finite 1/y coefficient is the y^{3-D} slot, so more orders are fixed:
    every operator term is y^k d^n with n <= 4, k >= 0, hence the orders y^{-7}, y^{-6}, y^{-5} and
    y^{-5} ln y of Phi involve only the y^{-3}, y^{-2}, y^{-1} and ln(y)/y coefficients of the f_X.
    The unprinted terms (y^0 ln y, y^0, y^1, ...) start contributing at y^{-4}.
Equations   Totals of Tables XI-XX (printed_targets.py); corrected Totals (derived.corrected_outputs());
            operator maps of B (90)-(100) from T16 (t16ref/opmaps.py, re-coded here at D = 4 with sympy).
Method      D = 4, H = 1, units H^4/pi^4.  f_X = c3/y^3 + c2/y^2 + (c + l ln(y/4))/y (printed: l = 0, as no
            printed Total has a ln term).  Apply the canonical maps, collect the orders above.
Expected    see expected_output/check_canon_D4.txt.  Runtime about 1 min (derived.corrected_outputs()).
"""
import sympy as sp
import derived
from printed_targets import PRINTED

y = sp.Symbol("y", positive=True)
Dv = 4


def Bop(g):
    return (4 * y - y**2) * sp.diff(g, y, 2) + Dv * (2 - y) * sp.diff(g, y)


def Lop(g):
    return (4 * y - 8) * sp.diff(g, y, 2) + 2 * (Dv - 1) * sp.diff(g, y)


def d(g, n=1):
    return sp.diff(g, y, n)


def canon(rows):
    pp = ps = ss = 0
    for op, g in rows.items():
        if op == "alpha":
            pp += Bop(Bop(g))
        elif op == "beta2":
            ps += Bop(g)
        elif op == "gamma1":
            pp += g
        elif op == "gamma2":
            ps += g
        elif op == "gamma3":
            pp += 2 * g; ps += g
        elif op == "delta":
            Bg = Bop(g); ss += 4 * d(Bg, 2); ps += Lop(Bg)
        elif op == "eps1":
            ps += 4 * d(g, 2); pp += Lop(g)
        elif op == "eps2":
            ss += 4 * d(g, 2); ps += Lop(g)
        elif op == "eps3":
            ps += 8 * d(g, 2); pp += 2 * Lop(g); ss += 4 * d(g, 2); ps += Lop(g)
        elif op == "zeta":
            ss += 16 * d(g, 4); ps += 4 * (Lop(d(g, 2)) + d(Lop(g), 2)); pp += Lop(Lop(g))
        else:
            raise KeyError(op)
    return {"pp": pp, "ps": ps, "ss": ss}


def orders(expr):
    """coefficients of y^-7, y^-6, y^-5 and y^-5 ln y of an expression in y and ln y."""
    L = sp.Symbol("L")
    e = sp.expand(sp.expand_log(sp.sympify(expr), force=True).subs(sp.log(y), L))
    out = {}
    for k in (-7, -6, -5):
        ck = sp.expand(e.coeff(y, k))
        out["y^%d" % k] = sp.nsimplify(ck.coeff(L, 0))
        if k == -5:
            out["y^-5 ln y"] = sp.nsimplify(ck.coeff(L, 1))
        else:
            assert sp.simplify(ck.coeff(L, 1)) == 0
    return out


def build(src, cor):
    rows = {}
    for op in PRINTED:
        if src == "printed":
            c3 = sp.sympify(PRINTED[op]["c_Dm1"]).subs(sp.Symbol("D"), 4)
            c2 = sp.sympify(PRINTED[op]["c_Dm2"]).subs(sp.Symbol("D"), 4)
            c, l = sp.sympify(PRINTED[op]["fin"]), 0
        else:
            c3 = sp.sympify(cor[op]["c_Dm1"]).subs(sp.Symbol("D"), 4)
            c2 = sp.sympify(cor[op]["c_Dm2"]).subs(sp.Symbol("D"), 4)
            c, l = cor[op]["c_fin"], cor[op]["l_fin"]
        rows[op] = c3 / y**3 + c2 / y**2 + (c + l * sp.log(y / 4)) / y
    return rows


def main():
    cor = derived.corrected_outputs()
    res = {}
    for src in ("printed", "corrected"):
        res[src] = {k: orders(v) for k, v in canon(build(src, cor)).items()}
    print("Canonical form at D=4, orders fixed by the printed data (unit H^4/pi^4):")
    alleq = True
    for comp in ("pp", "ps", "ss"):
        for k in ("y^-7", "y^-6", "y^-5", "y^-5 ln y"):
            a, b = res["printed"][comp][k], res["corrected"][comp][k]
            eq = sp.simplify(a - b) == 0
            alleq &= eq
            print("  Phi_%s %-10s printed %-10s corrected %-10s %s" % (comp, k, a, b, "=" if eq else "DIFF"))
    print("PRINTED = CORRECTED at these orders:", alleq)
    # which Totals are responsible: replace one printed Total at a time by the corrected one
    print("\nSwap test: printed Totals with one operator replaced by the corrected Total;")
    print("listed: components/orders that still differ from the corrected canonical form.")
    base = build("printed", cor)
    corr = build("corrected", cor)
    for op in PRINTED:
        rows = dict(base); rows[op] = corr[op]
        r = {k: orders(v) for k, v in canon(rows).items()}
        bad = [("%s %s" % (c, k)) for c in ("pp", "ps", "ss") for k in r[c]
               if sp.simplify(r[c][k] - res["corrected"][c][k]) != 0]
        print("  swap %-6s -> %d differences" % (op, len(bad)))


if __name__ == "__main__":
    main()


def free_fin_test():
    """Is there ANY choice of the ten finite 1/y constants c_X and ln(y/4)/y coefficients l_X that makes the
    printed divergent coefficients (D=4 values) reproduce the corrected canonical form at y^-5, y^-5 ln y?"""
    cor = derived.corrected_outputs()
    cs = {op: sp.Symbol("c_" + op) for op in PRINTED}
    ls = {op: sp.Symbol("l_" + op) for op in PRINTED}
    rows = {}
    for op in PRINTED:
        c3 = sp.sympify(PRINTED[op]["c_Dm1"]).subs(sp.Symbol("D"), 4)
        c2 = sp.sympify(PRINTED[op]["c_Dm2"]).subs(sp.Symbol("D"), 4)
        rows[op] = c3 / y**3 + c2 / y**2 + (cs[op] + ls[op] * sp.log(y / 4)) / y
    r = {k: orders(v) for k, v in canon(rows).items()}
    rc = {k: orders(v) for k, v in canon(build("corrected", cor)).items()}
    eqs = [sp.expand(r[c][k] - rc[c][k]) for c in r for k in r[c]]
    eqs = [e for e in eqs if e != 0]
    print("\nFree-finite-part test: unknowns c_X, l_X; equations (printed divergent coefficients):")
    for e in eqs:
        print("   ", e, "= 0")
    sol = sp.solve(eqs, list(cs.values()) + list(ls.values()), dict=True)
    print("  solvable:", bool(sol), sol[:1])
    # contribution of the divergent coefficients alone (all c_X = l_X = 0 in both)
    rows0 = {op: rows[op].subs({cs[op]: 0, ls[op]: 0}) for op in PRINTED}
    rowsc0 = {}
    for op in PRINTED:
        c3 = sp.sympify(cor[op]["c_Dm1"]).subs(sp.Symbol("D"), 4)
        c2 = sp.sympify(cor[op]["c_Dm2"]).subs(sp.Symbol("D"), 4)
        rowsc0[op] = c3 / y**3 + c2 / y**2
    a = {k: orders(v) for k, v in canon(rows0).items()}
    b = {k: orders(v) for k, v in canon(rowsc0).items()}
    print("  y^-5 from the divergent coefficients alone (printed | corrected):")
    for c in ("pp", "ps", "ss"):
        print("    Phi_%s  %s | %s" % (c, a[c]["y^-5"], b[c]["y^-5"]))


def per_operator():
    """y^-5 contribution of (printed - corrected) divergent coefficients, operator by operator."""
    cor = derived.corrected_outputs()
    Dsym = sp.Symbol("D")
    print("\nPer-operator y^-5 contribution of Delta = printed - corrected (divergent coefficients, D=4):")
    tot = {"pp": 0, "ps": 0, "ss": 0}
    for op in PRINTED:
        d3 = (sp.sympify(PRINTED[op]["c_Dm1"]) - cor[op]["c_Dm1"]).subs(Dsym, 4)
        d2 = (sp.sympify(PRINTED[op]["c_Dm2"]) - cor[op]["c_Dm2"]).subs(Dsym, 4)
        r = {k: orders(v)["y^-5"] for k, v in canon({op: d3 / y**3 + d2 / y**2}).items()}
        for k in tot:
            tot[k] += r[k]
        print("  %-6s Delta c3 = %-6s Delta c2 = %-6s -> (pp, ps, ss) = (%s, %s, %s)"
              % (op, sp.nsimplify(d3), sp.nsimplify(d2), r["pp"], r["ps"], r["ss"]))
    print("  sum -> (%s, %s, %s); a finite c_zeta/y contributes c_zeta*(1536, -1536, 384), l_zeta enters with ln y"
          % (tot["pp"], tot["ps"], tot["ss"]))


if __name__ == "__main__":
    free_fin_test()
    per_operator()
