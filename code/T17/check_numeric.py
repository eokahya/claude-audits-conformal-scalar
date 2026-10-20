"""check_numeric.py -- numerical checks of the D=4 finite parts of the kinetic Totals (T17).

Purpose
    (1) Limit check.  For every f_X and both signs of C_C, the exact-D 1/y slot
            S(D,y) = [a(D) y^{3-D} + b(D) (G1/g)(D) y^{1-D/2}] * U(D)/U(4)
        (a, b from derived.py, with pi cot(pi D/2) and the Gamma functions evaluated numerically,
        U(D) = pi^{-D} Gamma(D/2-1)^2 at H=1) is evaluated with mpmath at D = 4 +- 1e-6 and averaged,
        at y = 0.37, 1.9, 6.2, and compared with the derived finite part  c/y + l ln(y/4)/y.
    (2) Antiderivative check.  For every iterated integral I^n[g] occurring in the rows (evaluated at
        D=4 with the closed-form propagators of check_D4_direct.py), the exact sympy antiderivative G
        is differentiated n times numerically (mpmath.diff) and compared with g at y = 0.37, 1.9, 6.2.

Equations: Paper B Tables XI-XX, (46)-(48), (32), (63).
Expected result: max deviations ~1e-10 or smaller; 'ALL OK: True'.   Runtime: about 1-2 min.
"""
import sympy as sp
import mpmath as mp
import derived
import printed_inputs as pi_
from engine import to_expr, D, P, Iop, y
from check_D4_direct import A4, F4, ev

mp.mp.dps = 30
YS = [mp.mpf("0.37"), mp.mpf("1.9"), mp.mpf("6.2")]


def limit_check():
    ok = True
    worst = 0
    for sC in (+1, -1):
        res = derived.assemble({"s_C": sC})
        for op in pi_.OPERATORS:
            f, _ = derived.f_series(op, dict(pi_.DEFAULT_INPUTS, s_C=sC))
            a = sp.lambdify((D, P), to_expr(f.coeff(-2, 3)), "mpmath")
            b = sp.lambdify((D, P), to_expr(f.coeff(-1, 1)), "mpmath")
            t = res[op]
            l = float(t["log"])
            c = sp.expand(sp.simplify(t["fin"] + 2 * t["log"] * sp.log(2)))
            for yv in YS:
                vals = []
                for Dv in (4 + mp.mpf("1e-6"), 4 - mp.mpf("1e-6")):
                    Pv = mp.pi * mp.cot(mp.pi * Dv / 2)
                    G1g = mp.gamma(Dv + 1) / (mp.gamma(Dv / 2 + 1) * mp.gamma(Dv / 2 - 1) * 4 ** (Dv / 2))
                    U = mp.pi ** (-Dv) * mp.gamma(Dv / 2 - 1) ** 2 / mp.pi ** (-4)
                    vals.append((a(Dv, Pv) * yv ** (3 - Dv) + b(Dv, Pv) * G1g * yv ** (1 - Dv / 2)) * U)
                num = (vals[0] + vals[1]) / 2
                pred = mp.mpf(sp.N(c, 30)) / yv + mp.mpf(sp.N(t["log"], 30)) * mp.log(yv / 4) / yv
                dev = abs(num - pred)
                worst = max(worst, dev)
                ok &= dev < 1e-9
            print("s_C=%+d %-6s  c=%s  l=%s  (sample y: max dev so far %s)" % (sC, op, c, t["log"], mp.nstr(worst, 3)))
    print("limit check: max deviation %s" % mp.nstr(worst, 3))
    return ok


def antideriv_check():
    rs = pi_.rows()
    seen = set()
    worst = 0
    count = 0
    for op in pi_.OPERATORS:
        for comp in "ABC":
            e = rs[op][comp]
            if e == 0:
                continue
            Xe = A4 if comp == "A" or (comp == "C" and rs[op]["C_uses_A"]) else F4
            for node in sp.preorder_traversal(e):
                if isinstance(node, Iop) and (node, Xe) not in seen:
                    seen.add((node, Xe))
                    g = ev(node.args[0].subs(D, 4), Xe, F4)
                    G = ev(node.subs(D, 4), Xe, F4)
                    n = int(node.args[1])
                    gf = sp.lambdify(y, g, "mpmath")
                    Gf = sp.lambdify(y, G, "mpmath")
                    for yv in YS:
                        dv = mp.diff(Gf, yv, n)
                        worst = max(worst, abs(dv - gf(yv)) / (1 + abs(gf(yv))))
                    count += 1
    print("antiderivative check: %d distinct I^n[...] nodes, max relative deviation %s" % (count, mp.nstr(worst, 3)))
    return worst < 1e-12


if __name__ == "__main__":
    ok1 = limit_check()
    ok2 = antideriv_check()
    print("ALL OK:", ok1 and ok2)
