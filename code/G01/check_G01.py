"""check_G01.py -- global test G01: pointwise test of Paper A's operator decomposition (appendix).

Paper A = S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2.

Purpose
    Test, at points x != x' (spacelike), the whole chain from the 3-point expression (26) to the
    coefficient functions of Tables IX-XIX:
        LHS = F(y) x {bracket of (26)}            [common factor -kappa~^2 (aa')^(D/2-1) dropped]
        RHS = sum_X X[f_X],   f_X = sum_slots C_slot f_X(slot)      [(91), Tables IX-XIX]
    with generic power functions F = y^p, A = y^qA, B = y^qB, C = y^qC (non-integer, pairwise
    generic exponents), so that every I^n is a pure power, the canonical antiderivative has no
    integration constant, and every integration-by-parts identity holds exactly.
LHS (built without (60), (66), (67)):
    graviton two-point function  sum_I T^I_{mu nu rho sigma} f_I(y)  with T^I of A (32), (44)-(46);
    the four terms of (26) contracted numerically, all indices explicit, with true partial derivatives
    d/dx and d/dx' (no use of (61)), in explicit conformal coordinates, eta = diag(-1, 1, ...).
    Both index placements of the middle term are evaluated (literal (26), and the placement of
    (24)-(25); ledger T04-3).
RHS versions
    (i)    printed rows of Tables IX-XIX, printed header slots, printed (67)
    (ii)   printed rows and slots, coefficients implied by printed (60)
    ladder (ii) -> (iii-a), adding one ledger correction at a time
    (iii-a) ledger-corrected rows (T04-2, T05-2, T06-1, T06-2, T07-1, T08-2) with (60) coefficients
    (iii-b) the audit's own decompositions (T05 Table V, T06 derived Table VI, T07 Tables VII-VIII)
    leave-one-out from (iii-a): undo one correction at a time (is each correction necessary?)
Diagnostics
    level 0: (26) vs the bracket of (60) evaluated directly; (26) vs (66) with (67) and with (60) values
    level 1: structure by structure of (66): F x structure(X) vs sum_X X[row of Table V/VI/VII/VIII],
             for the literal tables, the ledger-corrected tables and the T06-derived Table VI
    side S1: the operators of OpNum against the closed-form dS d'Alembertian (cross-check of the RHS engine)
    side S2: (independent of the decomposition) the bracket of (26) at D = 4 with the closed-form D = 4
             propagators F = B = C = 4N/y, A = 4N/y - 2N ln y (N = H^2/16pi^2; constants and k ln(aa')
             drop out of (26)), relative to its largest term; ledger T08-1 claims it vanishes.
Method
    D = 4 and D = 5; three random spacelike pairs per D (random.Random(seed), seed = 20261019); H = 7/10;
    mp.dps = 30; exact rational y-derivatives; multivariate Faa di Bruno for the derivatives of f(y);
    the external operators (80)-(90) with Box of (62) expanded in conformal coordinates.
Expected result
    (ii.5) = (iii-a) and (iii-b): relative residual <~ 1e-27 at every point.  (i), (ii) and every
    leave-one-out variant: O(1e-3 .. 1e2).  Level 0: (60) and (66)+(60)-coefficients pass, (67) fails.
    Level 1: literal Tables V (label delta), VI and VII fail; corrected ones pass.  S1 ~ 1e-28.
    S2 ~ 1e-28 or smaller relative to the largest term.
Runtime: about 5 s (single process).
"""
import itertools
import sympy as sp
import mpmath as mp
from g01lib import Ctx, PowFn, Point, OpNum, OPS, random_points, tensors, box_closed, SymFn, ZERO
import printed_tables as PT
from derived_rows import CORRECTED, DERIVED_TABLES

mp.mp.dps = 30
R = sp.Rational
H = R(7, 10)
SEED = 20261019
POWERS = dict(p=R(-7, 10), q={"A": R(-11, 7), "B": R(-9, 13), "C": R(-13, 9)})


def fnum(x):
    return mp.mpf(x.p) / x.q if isinstance(x, sp.Rational) else mp.mpf(str(sp.N(x, 40)))


# ------------------------------------------------------------------------------------------------
def lhs26(pt, fns, Dv):
    """bracket of (26) at the point; returns (literal placement, (24)-(25) placement, list of all terms)."""
    T, eta = tensors(Dv)
    e = [eta[m][m] for m in range(Dv)]
    Rg = range(Dv)
    out_lit = out_alt = mp.mpf(0)
    terms = []
    for I in "ABC":
        f = fns[I]
        M = {}
        for (m, n) in itertools.combinations_with_replacement(Rg, 2):
            for (r, s) in itertools.combinations_with_replacement(Rg, 2):
                M[(m, n, r, s)] = pt.deriv(f, [m, n, Dv + r, Dv + s])
        Mf = lambda m, n, r, s: M[(min(m, n), max(m, n), min(r, s), max(r, s))]
        Tu = lambda m, n, r, s: e[m] * e[n] * e[r] * e[s] * T[I](m, n, r, s)         # all indices up
        trtr = sum(e[m] * e[r] * T[I](m, m, r, r) for m in Rg for r in Rg)          # T^a_a^b_b
        tr_x = lambda m, n: sum(e[g] * e[m] * e[n] * T[I](g, g, m, n) for g in Rg)   # T^a_a^{mn}
        tr_xp = lambda m, n: sum(e[g] * e[m] * e[n] * T[I](m, n, g, g) for g in Rg)  # T^{mn b}_b
        boxbox = sum(e[m] * e[r] * Mf(m, m, r, r) for m in Rg for r in Rg)
        t1 = fnum(trtr) * boxbox
        t2_lit = -sum(fnum(tr_x(m, n)) * sum(e[r] * Mf(m, n, r, r) for r in Rg) for m in Rg for n in Rg)
        t2_alt = -sum(fnum(tr_xp(m, n)) * sum(e[r] * Mf(m, n, r, r) for r in Rg) for m in Rg for n in Rg)
        t3 = -sum(fnum(tr_x(m, n)) * sum(e[g] * Mf(g, g, m, n) for g in Rg) for m in Rg for n in Rg)
        t4 = sum(fnum(Tu(m, n, r, s)) * Mf(m, n, r, s) for m in Rg for n in Rg for r in Rg for s in Rg)
        out_lit += t1 + t2_lit + t3 + t4
        out_alt += t1 + t2_alt + t3 + t4
        terms += [t1, t2_lit, t3, t4]
    return out_lit, out_alt, terms


def structures(pt, f, Dv):
    """the four derivative structures of (65)/(66), naive, nabla^2 = unprimed spatial Laplacian."""
    sp_ = range(1, Dv)
    return {
        "1": pt.deriv(f, [0, 0, Dv, Dv]),
        "2": sum(pt.deriv(f, [i, i, j, j]) for i in sp_ for j in sp_),
        "3": sum(pt.deriv(f, [i, i, 0, 0]) + pt.deriv(f, [i, i, Dv, Dv]) for i in sp_),
        "b": sum(pt.deriv(f, [i, i, 0, Dv]) for i in sp_),
    }


def eq60_direct(pt, fns, Dv):
    """the bracket of (60), each monomial d0^i d0'^j (nabla^2)^k evaluated directly (nabla^2 unprimed)."""
    tot = mp.mpf(0)
    sp_ = list(range(1, Dv))
    for c, op, X in PT.EQ60(Dv):
        P = sp.Poly(sp.expand(op), PT.d0, PT.d0p, PT.L)
        for (i, j, k), cc in zip(P.monoms(), P.coeffs()):
            base = [0] * i + [Dv] * j
            val = mp.mpf(0)
            for idx in itertools.product(sp_, repeat=k):
                vs = list(base)
                for q in idx:
                    vs += [q, q]
                val += pt.deriv(fns[X], vs)
            tot += fnum(sp.Rational(c * cc)) * val
    return tot


# ------------------------------------------------------------------------------------------------
def assemble_printed(c, Dv, coeff, var):
    """f_X for every operator from the printed Tables IX-XIX (with the switches of var)."""
    f = {}
    for op in OPS:
        tot = ZERO
        for slot, cl in PT.HEADERS[op]:
            if op == "delta" and slot == "1c" and var.get("XV_1c_slot", "1a") == "1c":
                cl = "1c"
            row = PT.printed_row(c, Dv, op, slot, var)
            if row is None:
                raise RuntimeError(f"no row for {op} {slot}")
            tot = tot + row * coeff[cl]
        f[op] = tot
    return f


def assemble_from_tables(c, Dv, coeff, tables, var):
    """f_X = sum over the seven structures of C_k x (row X of the identity table for structure k)."""
    f = {op: ZERO for op in OPS}
    for k, (tab, X) in tables.items():
        rows = tab(c, X, Dv, var)
        for op, row in rows.items():
            f[op] = f[op] + row * coeff[k]
    return f


def rhs(on, f):
    return mp.fsum(on.apply(op, f[op]) for op in OPS)


def rel(a, b, scale=None):
    sc = abs(a) if scale is None else scale
    return abs(a - b) / sc


def main():
    print(__doc__.split("Method")[0].strip().splitlines()[0])
    print(f"generic powers: F = y^{POWERS['p']}, A = y^{POWERS['q']['A']}, B = y^{POWERS['q']['B']},"
          f" C = y^{POWERS['q']['C']};  H = {H};  seed = {SEED};  mp.dps = {mp.mp.dps}\n")
    c = Ctx(POWERS["p"], POWERS["q"])
    fns = {"A": c.X["A"], "B": c.X["B"], "C": c.X["C"]}
    summary = {}
    for Dv in (4, 5):
        C67 = PT.COEFF_67(Dv)
        C60 = PT.coeff_from_60(Dv)
        print(f"==================== D = {Dv} ====================")
        print("coefficients (67) printed :", {k: str(v) for k, v in C67.items()})
        print("coefficients from (60)    :", {k: str(v) for k, v in C60.items()})
        coeff_only = lambda **kw: dict(C60, **kw)
        versions = {}
        versions["(i)    printed rows, printed slots, (67)"] = ("P", C67, dict(PT.LITERAL))
        versions["(ii)   printed rows, printed slots, (60)"] = ("P", C60, dict(PT.LITERAL))
        v = dict(PT.LITERAL, XV_1c_slot="1c")
        versions["(ii.1)  + XV (1c) slot C1a->C1c   [T08-2]"] = ("P", C60, dict(v))
        v["VI_gamma1_last"] = "primed"
        versions["(ii.2)  + XII prime restored      [T06-2]"] = ("P", C60, dict(v))
        v["VI_gamma2_32y"] = "primed"
        versions["(ii.3)  + XIII prime restored     [T06-2]"] = ("P", C60, dict(v))
        v["XIII_1c_first"] = "C"
        versions["(ii.4)  + XIII (1c) FB4 -> FC4    [T08-2]"] = ("P", C60, dict(v))
        v["VII_eps1_sign"] = "flipped"
        versions["(ii.5)  + XVI (3a),(3c) sign      [T07-1]"] = ("P", C60, dict(v))
        versions["(iii-a) ledger-corrected rows, (60)"] = ("T", C60, dict(CORRECTED))
        versions["(iii-b) T05/T06/T07 derived tables, (60)"] = ("D", C60, dict(CORRECTED))
        # leave-one-out from (iii-a) (printed-row assembly with all corrections but one)
        full = dict(v)
        loo = {
            "LOO: C1c printed (67)             [T04-2]": (C60 | {"1c": C67["1c"]}, full),
            "LOO: C3c printed (67)             [T04-2]": (C60 | {"3c": C67["3c"]}, full),
            "LOO: C1c, C3c printed = (67)      [T04-2]": (C67, full),
            "LOO: XV (1c) slot C1a             [T08-2]": (C60, dict(full, XV_1c_slot="1a")),
            "LOO: XII unprimed                 [T06-2]": (C60, dict(full, VI_gamma1_last="printed")),
            "LOO: XIII unprimed                [T06-2]": (C60, dict(full, VI_gamma2_32y="printed")),
            "LOO: XIII (1c) FB4                [T08-2]": (C60, dict(full, XIII_1c_first="B")),
            "LOO: XVI sign as printed          [T07-1]": (C60, dict(full, VII_eps1_sign="printed")),
            "LOO: X/XI rows = literal Table VI [T06-1]": (C60, dict(full, X_XI_rows="as_VI_printed")),
        }
        for k, (cf, vv) in loo.items():
            versions[k] = ("P", cf, vv)
        # build all f_X once per D (exact)
        fX = {}
        for name, (kind, cf, vv) in versions.items():
            if kind == "P":
                fX[name] = assemble_printed(c, Dv, cf, vv)
            elif kind == "T":
                tabs = {k: (PT.STRUCTURES[k][0], PT.STRUCTURES[k][1]) for k in PT.STRUCTURES}
                fX[name] = assemble_from_tables(c, Dv, cf, tabs, vv)
            else:
                fX[name] = assemble_from_tables(c, Dv, cf, DERIVED_TABLES, vv)
        # exact comparison of (ii.5) with (iii-a): same functions?
        a_, b_ = fX["(ii.5)  + XVI (3a),(3c) sign      [T07-1]"], fX["(iii-a) ledger-corrected rows, (60)"]
        same = all((a_[op] - b_[op]).is_zero() for op in OPS)
        print("exact identity of the f_X of (ii.5) and of (iii-a) (printed-row assembly vs identity-table assembly):", same)
        pts = random_points(Dv, 3, SEED + Dv, H)
        for ip, pt in enumerate(pts):
            on = OpNum(pt)
            Fv = pt.fk(c.F, 0)
            b_lit, b_alt, terms = lhs26(pt, fns, Dv)
            L = Fv * b_lit
            Lalt = Fv * b_alt
            scaleL = Fv * max(abs(t) for t in terms)
            print(f"\n-- point {ip + 1}: y = {sp.N(pt.y0, 12)}  (x = {[str(x) for x in pt.coords[:Dv]]}, x' = {[str(x) for x in pt.coords[Dv:]]})")
            print(f"   LHS = F x bracket(26) = {mp.nstr(L, 20)}   [largest single term of (26) x F: {mp.nstr(scaleL, 6)}]")
            print(f"   middle-term placement (24)-(25) vs literal (26): rel. diff = {mp.nstr(rel(L, Lalt), 3)}")
            # level 0
            S = {X: structures(pt, fns[X], Dv) for X in "ABC"}
            def seven(cf):
                return Fv * (fnum(cf["1a"]) * S["A"]["1"] + fnum(cf["2a"]) * S["A"]["2"] + fnum(cf["3a"]) * S["A"]["3"]
                             + fnum(cf["b"]) * S["B"]["b"]
                             + fnum(cf["1c"]) * S["C"]["1"] + fnum(cf["2c"]) * S["C"]["2"] + fnum(cf["3c"]) * S["C"]["3"])
            e60 = Fv * eq60_direct(pt, fns, Dv)
            print(f"   level 0: (26) vs (60) direct           rel. res. = {mp.nstr(rel(L, e60), 3)}")
            print(f"   level 0: (26) vs (66) with (60) values  rel. res. = {mp.nstr(rel(L, seven(C60)), 3)}")
            print(f"   level 0: (26) vs (66) with printed (67) rel. res. = {mp.nstr(rel(L, seven(C67)), 3)}")
            # side S1: operator engine vs closed-form box
            g = PowFn({R(-17, 11): 1})
            ops = on.all_ops(g)
            m2 = (on.a * on.ap) ** 2
            b1 = pt.fk(box_closed(g, Dv, H), 0)
            b2 = pt.fk(box_closed(box_closed(g, Dv, H), Dv, H), 0)
            s1 = max(rel(ops["beta1"] / (m2 * on.H ** 2), b1), rel(ops["alpha"] / m2, b2))
            print(f"   side S1: OpNum Box, Box^2 vs closed form  max rel. diff = {mp.nstr(s1, 3)}")
            # level 1: structure by structure
            for lab, tabs_var in (("literal", PT.LITERAL), ("corrected", CORRECTED)):
                line = []
                for k, (tab, X) in PT.STRUCTURES.items():
                    rows = tab(c, X, Dv, tabs_var)
                    rv = mp.fsum(on.apply(op, r) for op, r in rows.items())
                    sk = {"1a": "1", "2a": "2", "3a": "3", "b": "b", "1c": "1", "2c": "2", "3c": "3"}[k]
                    lv = Fv * S[X][sk]
                    line.append(f"{k}:{mp.nstr(rel(lv, rv), 2)}")
                print(f"   level 1 ({lab:9s} Tables V-VIII): " + "  ".join(line))
            line = []
            for k in ("1a", "1c"):
                rows = DERIVED_TABLES[k][0](c, DERIVED_TABLES[k][1], Dv)
                rv = mp.fsum(on.apply(op, r) for op, r in rows.items())
                line.append(f"{k}:{mp.nstr(rel(Fv * S[DERIVED_TABLES[k][1]]['1'], rv), 2)}")
            print("   level 1 (T06-derived Table VI):         " + "  ".join(line))
            # level 2: the global test
            print("   level 2: LHS(26) vs sum_X X[f_X]      rel. residual  |RHS-LHS|/|LHS|")
            for name in versions:
                Rv = rhs(on, fX[name])
                r_ = rel(L, Rv)
                summary.setdefault((Dv, name), []).append(r_)
                print(f"     {name:48s} {mp.nstr(r_, 3):>10}")
        print()
    print("==================== summary: max relative residual over the three points ====================")
    names = list(dict.fromkeys(n for (_, n) in summary))
    for n in names:
        print(f"  {n:48s}  D=4: {mp.nstr(max(summary[(4, n)]), 3):>9}   D=5: {mp.nstr(max(summary[(5, n)]), 3):>9}")

    # side S2 (D = 4, closed-form propagators, independent of the decomposition)
    print("\n==================== side check S2: bracket of (26) at D = 4 with the actual propagators ====================")
    y = sp.Symbol("y", positive=True)
    N = H ** 2 / (16 * sp.pi ** 2)
    Fd = SymFn(4 * N / y, y)
    fns4 = {"A": SymFn(4 * N / y - 2 * N * sp.log(y), y), "B": SymFn(4 * N / y, y), "C": SymFn(4 * N / y, y)}
    fns4c = {"A": fns4["A"], "B": fns4["B"], "C": SymFn(4 * N / y * R(101, 100), y)}
    for ip, pt in enumerate(random_points(4, 3, SEED + 40, H)):
        b_lit, _, terms = lhs26(pt, fns4, 4)
        bc, _, termsc = lhs26(pt, fns4c, 4)
        sc = max(abs(t) for t in terms)
        print(f"  point {ip + 1} (y = {sp.N(pt.y0, 8)}): |bracket(26)| / largest term = {mp.nstr(abs(b_lit) / sc, 3)}"
              f"   control (C -> 1.01 C): {mp.nstr(abs(bc) / max(abs(t) for t in termsc), 3)}")


if __name__ == "__main__":
    main()
