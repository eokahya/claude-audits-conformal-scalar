"""check_canon.py -- representation-independent tests of the cross Totals (T22 sequential pass).

Purpose
  The Totals enter only through the kernel  sum_op op[f_op] = (aa')^{D/2-1} H^4 [p^2 Phi_pp + p s Phi_ps + s^2 Phi_ss]
  (p = aa', s = a^2 + a'^2), which is unique; the per-operator Totals are not (gamma3 = 2gamma1 + gamma2,
  eps3 = 2eps1 + eps2, and a large kernel of further relations).
  1. The three corrected representations R1, R2, R3 give the same canonical form (all orders y^{j-D}, y^{j-D/2},
     j <= 4, exact in D).  For the labels 3, 4 of R1 this holds by construction; for (2A) and (B) it is a test of
     T20's minimal correction against T20's canonical decomposition, and for R3 a test of the construction.
  2. The leading coefficients of the corrected canonical form (exact in D).
  3. General D: the canonical form built from the printed Totals, with unknown symbols for the unprinted
     y^{3-D}, y^{4-D} coefficients: which orders are fixed by printed data, and do they agree?
  4. D = 4: orders y^-7, y^-6, y^-5 and y^-5 ln y of Phi involve only the printed D=4 values of the divergent
     coefficients and of the 1/y term (every operator term is y^k d^n with n <= 4, k >= 0; unprinted terms
     y^0 ln y, y^0, y, ... enter first at y^-4).  Compare printed with corrected; solve for the finite parts
     c_X, l_X that would be needed.
Equations: Tables XXI-XXXI Totals (printed_targets.py); corrected rows (corrected_rows.py); operator maps
  (B 90)-(B 100) (T16 opmaps, T20 rowcalc, T21 struct).
Expected: expected_output/check_canon.txt.   Runtime: about 2 min.
"""
import sympy as sp
import corrected_rows as cr
import printed_inputs as pi_
from printed_targets import PRINTED
from engine import to_expr, D, P

OPS = pi_.OPERATORS


def part1():
    print("1. Canonical form: R1 = R2 = R3 ?")
    cs = {s: cr.total_canon(s) for s in ("R1", "R2")}
    cs["R3"] = cr.canon(cr.totals("R3"))
    ok_all = True
    for s in ("R1", "R3"):
        for nm, a, b in zip(("pp", "ps", "ss"), cs[s], cs["R2"]):
            dd = a - b
            bad = [k for k, v in dd.t.items() if k[1] <= 4 and sp.simplify(to_expr(v)) != 0]
            ok_all &= not bad
            print("   Phi_%s  %s - R2 (orders j<=4): %s" % (nm, s, "0" if not bad else bad))
    print("   ALL EQUAL:", ok_all)
    return cs["R2"]


def part2(Phi):
    print("\n2. Corrected canonical form, leading coefficients (exact in D).  (-2, j): y^{j-D} [unit U];"
          " (-1, j): y^{j-D/2} [unit U G1/g]")
    for nm, a in zip(("pp", "ps", "ss"), Phi):
        print("   Phi_%s" % nm)
        for k in sorted(a.t, key=lambda k: (k[0], k[1])):
            if (k[0] == -2 and k[1] <= 2) or (k[0] == -1 and k[1] <= 1):
                print("      %s : %s" % (k, sp.factor(to_expr(a.t[k]))))
        hasP = any(to_expr(v).has(P) for k, v in a.t.items() if k[1] <= 4)
        print("      pi cot(pi D/2) present at orders j<=4:", hasP)


# ------------------------------------------------------------------ symbolic canonical maps
y = sp.Symbol("y", positive=True)


def Bop(g, Dv):
    return (4 * y - y**2) * sp.diff(g, y, 2) + Dv * (2 - y) * sp.diff(g, y)


def Lop(g, Dv):
    return (4 * y - 8) * sp.diff(g, y, 2) + 2 * (Dv - 1) * sp.diff(g, y)


def canon_sym(rows, Dv):
    pp = ps = ss = 0
    d = lambda g, n=1: sp.diff(g, y, n)
    for op, g in rows.items():
        if op == "alpha":
            pp += Bop(Bop(g, Dv), Dv)
        elif op == "beta1":
            pp += Bop(g, Dv)
        elif op == "beta2":
            ps += Bop(g, Dv)
        elif op == "gamma1":
            pp += g
        elif op == "gamma2":
            ps += g
        elif op == "gamma3":
            pp += 2 * g; ps += g
        elif op == "delta":
            Bg = Bop(g, Dv); ss += 4 * d(Bg, 2); ps += Lop(Bg, Dv)
        elif op == "eps1":
            ps += 4 * d(g, 2); pp += Lop(g, Dv)
        elif op == "eps2":
            ss += 4 * d(g, 2); ps += Lop(g, Dv)
        elif op == "eps3":
            ps += 8 * d(g, 2) + Lop(g, Dv); pp += 2 * Lop(g, Dv); ss += 4 * d(g, 2)
        elif op == "zeta":
            ss += 16 * d(g, 4); ps += 4 * (Lop(d(g, 2), Dv) + d(Lop(g, Dv), 2)); pp += Lop(Lop(g, Dv), Dv)
    return pp, ps, ss


def part3(Phi):
    print("\n3. General D: canonical form of the printed Totals (unknown u3, u4 for the unprinted y^{3-D}, y^{4-D})")
    t = sp.Symbol("t", positive=True)   # t = y^{-D}
    rows, unk = {}, set()
    for op in OPS:
        u3, u4 = sp.symbols("u3_%s u4_%s" % (op, op))
        unk |= {u3, u4}
        pr = PRINTED[op]
        rows[op] = y**(-D) * (pr["c_D"] + pr["c_Dm1"] * y + pr["c_Dm2"] * y**2 + u3 * y**3 + u4 * y**4)
    cp = canon_sym(rows, D)
    for nm, a, b in zip(("pp", "ps", "ss"), cp, Phi):
        e = sp.expand(sp.powsimp(sp.expand(a * y**D)))
        print("   Phi_%s:" % nm)
        for j in range(-4, 1):
            c = sp.factor(sp.simplify(e.coeff(y, j)))
            cc = sp.factor(to_expr(b.coeff(-2, j))) if j >= 0 else 0
            fixed = not (c.free_symbols & unk)
            print("      y^(%d-D): printed %s | corrected %s | %s" % (j, c if fixed else "(involves unknowns)", cc,
                  ("=" if sp.simplify(c - cc) == 0 else "DIFF") if fixed else "not testable"))


def part4(Phi):
    print("\n4. D = 4: orders y^-7, y^-6, y^-5, y^-5 ln y (unit H^4/pi^4; U -> 1, G1/g -> 3/4)")
    G1g = sp.Rational(3, 4)
    corr = []
    for a in Phi:
        e = 0
        for (m, j), v in a.t.items():
            v4 = sp.limit(to_expr(v), D, 4) if to_expr(v).has(D) else to_expr(v)
            e += v4 * (y**(j - 4) if m == -2 else G1g * y**(j - 2))
        corr.append(sp.expand(e))
    Ly = sp.log(y / 4)
    cs = {op: sp.symbols("c_%s l_%s" % (op, op)) for op in OPS}
    unk = {op: sp.symbols("w0_%s w1_%s w2_%s" % (op, op, op)) for op in OPS}

    def rows4(fin):
        r = {}
        for op in OPS:
            pr = PRINTED[op]
            c, l = fin(op)
            w0, w1, w2 = unk[op]
            r[op] = (pr["c_D"] * y**-4 + pr["c_Dm1"] * y**-3 + pr["c_Dm2"] * y**-2 + (c + l * Ly) / y
                     + w0 * sp.log(y) + w1 + w2 * y).subs(D, 4)
        return r
    cp = canon_sym(rows4(lambda op: (PRINTED[op]["fin"], 0)), 4)
    cf = canon_sym(rows4(lambda op: cs[op]), 4)
    eqs, all_ok = [], True
    for nm, a, b, f in zip(("pp", "ps", "ss"), cp, corr, cf):
        a, f = sp.expand(sp.expand_log(a, force=True)), sp.expand(sp.expand_log(f, force=True))
        for k in (7, 6, 5):
            pa = sp.nsimplify(sp.simplify(a.coeff(sp.log(y), 0).coeff(y, -k)))
            pl = sp.simplify(a.coeff(sp.log(y), 1).coeff(y, -k))
            cb = sp.simplify(b.coeff(y, -k))
            ok = (sp.simplify(pa - cb) == 0 and pl == 0)
            all_ok &= ok
            print("   Phi_%s y^-%d: printed %s (ln y: %s) | corrected %s | %s" % (nm, k, pa, pl, cb, "=" if ok else "DIFF"))
            eqs += [sp.expand(f.coeff(sp.log(y), 0).coeff(y, -k) - cb), sp.expand(f.coeff(sp.log(y), 1).coeff(y, -k))]
    print("   PRINTED = CORRECTED at these orders:", all_ok)
    eqs = [e for e in eqs if e != 0]
    print("\n   Free-finite-part test: unknown c_X, l_X for all eleven Totals, printed divergent coefficients kept.")
    for e in eqs:
        print("      %s = 0" % sp.nsimplify(e))
    unknowns = sorted({s for e in eqs for s in e.free_symbols}, key=str)
    sol = sp.solve(eqs, unknowns, dict=True)
    print("      unknowns entering:", unknowns, " solution:", sol)
    print("      printed c_zeta =", PRINTED["zeta"]["fin"], ", printed l_zeta = 0")


if __name__ == "__main__":
    import time
    t0 = time.time()
    Phi = part1()
    part2(Phi)
    part3(Phi)
    part4(Phi)
    print("\nruntime %.0f s" % (time.time() - t0))
