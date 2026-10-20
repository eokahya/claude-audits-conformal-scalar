"""check_totals.py -- the Totals of Paper A Tables IX-XIX, recomputed under several input variants.

Purpose
    Recompute every Total (exact-D coefficients of (1/y)^D, (1/y)^{D-1}, (1/y)^{D-2}, and the
    finite D=4 coefficient of 1/y) from the printed identity Tables V-VIII, the coefficients of (66)
    and the propagator series (48)-(50), (63), and compare with the printed Totals.
Variants (see printed_inputs.DEFAULT_VARIANT for the switches)
    V1  coefficients (67) as printed, identity tables read literally
    V2  coefficients from (60),       identity tables read literally
    V3  coefficients from (60),       typographic fixes: Table V third row = zeta, the two missing
                                      primes of Table VI restored; Table VI beta rows as printed
    V4  = V3 + Table VI beta1/beta2 rows exchanged      (expected: reproduces every printed Total)
    V5  = V4 + Table VII eps1 sign flipped               (the corrected inputs; our derived Totals)
    V5b = V4 + the same Table VII correction written in the gamma1/gamma2 rows (equivalent decomposition)
    V6  coefficients (67) as printed with the V4 tables  (which coefficients did the appendix use?)
    Slot tests: Table XV with C1a in the (1c) slot; Table XIII (1c) row with F B^(4) instead of F C^(4).
Also: the printed relations between Totals (X = -(D-2)(D-1) IX, XI = (1/2)(D-2)^2 IX, XIV, XIX = 0),
      and the D->4 structure of the first dropped orders (y^0 and y^1 at D=4) of each f_X.
Expected result: V4 matches all 44 printed numbers; V5 differs only in eps1 (Table XVI).
Runtime: about 2-3 minutes.
"""
import sympy as sp
from derived import assemble, coeff_from_60, dropped_D4, build_f, totals
from engine import Ctx, K, Dq, D, to_expr
import printed_inputs as PI
from printed_targets import PRINTED

LIT = {"V_third_label": "delta", "VI_gamma1_last": "printed", "VI_gamma2_32y": "printed",
       "VI_beta_swap": False, "VI_eps1_first": "DD2", "VII_eps1_sign": "printed"}
FIX = dict(LIT, V_third_label="zeta", VI_gamma1_last="primed", VI_gamma2_32y="primed")
V4v = dict(FIX, VI_beta_swap=True)
V5v = dict(V4v, VII_eps1_sign="flipped")
V5bv = dict(V4v, VII_eps1_sign="gamma_equiv")
C60 = coeff_from_60()
C67 = PI.COEFF_67
VARIANTS = [("V1", C67, LIT), ("V2", C60, LIT), ("V3", C60, FIX), ("V4", C60, V4v), ("V5", C60, V5v), ("V5b", C60, V5bv), ("V6", C67, V4v)]


def compare(tot):
    """Return per-op (match flags for the 3 leading coefficients and the 1/y part)."""
    out = {}
    for op, t in tot.items():
        pr = PRINTED[op]
        fl = [sp.simplify(sp.sympify(t["lead"][p]) - pr["lead"][p]) == 0 for p in ["D", "D-1", "D-2"]]
        fl.append(sp.simplify(t["fin"] - pr["fin"]) == 0)
        out[op] = fl
    return out


def fmt(e):
    return str(sp.factor(e))


if __name__ == "__main__":
    print("Coefficients of (66): printed (67) vs from printed (60)")
    for k in C60:
        print(f"  C{k:3s}  (67): {fmt(C67[k]):35s} (60): {fmt(C60[k]):35s} equal: {sp.simplify(C67[k]-C60[k])==0}")
    results = {}
    for name, cf, var in VARIANTS:
        r = assemble({"coeff": cf, "variant": var})
        results[name] = r
        cmp = compare(r["totals"])
        nmatch = sum(sum(v) for v in cmp.values())
        print(f"\n=== {name}: {nmatch}/44 printed numbers reproduced")
        for op in PI.OPS:
            t = r["totals"][op]
            flags = "".join("Y" if f else "n" for f in cmp[op])
            print(f"  {op:7s} [{flags}]  (1/y)^D: {fmt(t['lead']['D'])};  (1/y)^(D-1): {fmt(t['lead']['D-1'])};"
                  f"  (1/y)^(D-2): {fmt(t['lead']['D-2'])};  1/y at D=4: {t['fin']}  (full {t['fin_parts'][0]}, half {t['fin_parts'][1]})")
            if t["bad"]:
                print("      UNEXPECTED singular terms:", t["bad"])

    # ---- slot tests --------------------------------------------------------
    print("\n=== slot tests (coefficients from (60), V4 tables)")
    slots = {"delta": {"1a": ("1a", "A"), "3a": ("3a", "A"), "b": ("b", "B"), "1c": ("1a", "C"), "3c": ("3c", "C")}}
    r = assemble({"coeff": C60, "variant": V4v, "slots": slots})
    t = r["totals"]["delta"]
    print("  Table XV with C1a in the (1c) slot:", {k: fmt(v) for k, v in t["lead"].items()}, "1/y:", t["fin"])
    cC = Ctx("C"); cB = Ctx("B")
    diff = (cB.P(0, 4).I(3).ymul(1) - cC.P(0, 4).I(3).ymul(1)) * (K(1) / 2 * (Dq - 2) ** 2) * K.from_expr(C60["1c"])
    fg2 = results["V4"]["f"]["gamma2"] + diff
    t2 = totals({"gamma2": fg2})["gamma2"]
    print("  Table XIII with F B^(4) in the (1c) row:", {k: fmt(v) for k, v in t2["lead"].items()}, "1/y:", t2["fin"],
          " match printed:", compare({"gamma2": t2})["gamma2"])

    # ---- relations between Totals -------------------------------------------
    print("\n=== relations between Totals (V5)")
    T = results["V5"]["totals"]
    for op, fac in [("beta1", -(D - 2) * (D - 1)), ("beta2", (D - 2) ** 2 / 2)]:
        ok = all(sp.simplify(T[op]["lead"][p] - fac * T["alpha"]["lead"][p]) == 0 for p in ["D", "D-1", "D-2"])
        okf = sp.simplify(T[op]["fin"] - fac.subs(D, 4) * T["alpha"]["fin"]) == 0
        fexact = results["V5"]["f"][op] - results["V5"]["f"]["alpha"] * K.from_expr(fac)
        print(f"  f_{op} = ({fmt(fac)}) f_alpha : leading {ok}, 1/y {okf}, exact as functions: {len(fexact.t)==0}")
    print("  f_gamma3 divergent part zero:", all(T["gamma3"]["lead"][p] == 0 for p in ["D", "D-1", "D-2"]))
    fz = results["V5"]["f"]["zeta"]
    nz = {k: fmt(to_expr(v)) for k, v in fz.t.items() if k[1] <= 4}
    print("  f_zeta: Total zero:", all(T["zeta"]["lead"][p] == 0 for p in ["D", "D-1", "D-2"]) and T["zeta"]["fin"] == 0,
          "; lowest nonzero terms (m,j)->coeff:", dict(list(sorted(nz.items()))[:4]))

    # ---- dropped orders at D=4 -----------------------------------------------
    print("\n=== D->4 structure of the first dropped orders (units H^4/pi^4): (pole, constant, ln y)")
    for name in ["V4", "V5", "V5b"]:
        print(f"  [{name}]")
        for op in PI.OPS:
            f = results[name]["f"][op]
            y0 = dropped_D4(f, 4, 2)
            y1 = dropped_D4(f, 5, 3)
            y2 = dropped_D4(f, 6, 4)
            print(f"   {op:7s} y^0: pole {y0[0]}, const {sp.nsimplify(y0[1])}, ln y {sp.nsimplify(y0[2])}"
                  f" | y^1: pole {y1[0]}, ln y {sp.nsimplify(y1[2])} | y^2: pole {y2[0]}, ln y {sp.nsimplify(y2[2])}")
