"""seq_check.py -- T08 sequential pass: Totals of Tables IX-XIX with the ledger-corrected inputs.

Purpose
    Sequential pass of the audit. Every input of T08 is taken in its CORRECTED form from the
    corrections ledger of the earlier tasks, and the Totals of Tables IX-XIX are recomputed:
      T04-2  C1c = 2(D-1)^2/((D-3)(D-2)), C3c = -2(D-1)/((D-3)(D-2))  (= coefficients from (60))
      T05-2  Table V third row acts with zeta
      T06-1  Table VI beta1/beta2 rows exchanged
      T06-2  Table VI primes restored (gamma1 last term, gamma2 -32y term)
      T07-1  Table VII eps1 term -4(D-1)(I^3[F'X''] + I^4[F'X''']) (sign corrected)
    (T04-1, the overall factor -4 kappa~^2, does not enter: Tables IX-XIX are bracket coefficients.)
    Sections:
      A. corrected Totals vs printed Totals (expected: 42/44, only Table XVI differs, inherited from T07-1)
      B. T06-2 confirmation: the printed XII / XIII Totals need the primed form (toggle each prime alone)
      C. D=4 direct: complete list of non-analytic (ln y) terms of every f_X (corrected inputs)
      D. the dropped ln y terms are not annihilated: Delta = eps1[(9/32) ln y] + zeta[-(1/32) ln y]
         evaluated in closed form at D=4 on functions of y (nabla^2 g = H^2 aa'[4(y+u-2) g'' + 6 g'],
         u = (a^2+a'^2)/(aa')), and converted to Table IV units kappa~^2 H^4/(4 pi)^4.
Method: exact series engine (engine.py, derived.py) over QQ(D); exact D=4 log-basis evaluation
    (check_D4_direct.py); sympy for section D.
Expected result: see expected_output/seq_check.txt.
Runtime: about 1 minute (four assemble() calls). Run alone (single process).
"""
import sympy as sp
from fractions import Fraction
from derived import assemble, coeff_from_60, VARIANT_APPENDIX, VARIANT_CORRECTED, corrected_outputs
from printed_targets import PRINTED
import printed_inputs as PI
from check_D4_direct import f_D4

D = sp.Symbol("D")
OPS = PI.OPS


def cmp(tot):
    out = {}
    for op in OPS:
        t, pr = tot[op], PRINTED[op]
        fl = [sp.simplify(sp.sympify(t["lead"][p]) - pr["lead"][p]) == 0 for p in ("D", "D-1", "D-2")]
        fl.append(sp.simplify(t["fin"] - pr["fin"]) == 0)
        out[op] = fl
    return out


if __name__ == "__main__":
    C = coeff_from_60()
    # ---------------- A
    print("A. Corrected inputs (ledger T04-2, T05-2, T06-1, T06-2, T07-1)")
    C_T04 = {"1a": -4*(D-1)/(D-3), "2a": -2*(D-2)/(D-3), "3a": 4*(D-2)/(D-3), "b": sp.Integer(4),
             "1c": 2*(D-1)**2/((D-3)*(D-2)), "2c": 2/((D-3)*(D-2)), "3c": -2*(D-1)/((D-3)*(D-2))}
    print("   coefficients from (60) equal the T04 corrected values:",
          all(sp.simplify(C[k] - C_T04[k]) == 0 for k in C_T04))
    rC = assemble({"coeff": C, "variant": VARIANT_CORRECTED})["totals"]
    m = cmp(rC)
    n = sum(sum(v) for v in m.values())
    print(f"   matches with the printed Totals: {n}/44")
    for op in OPS:
        t = rC[op]
        print(f"   {op:7s} [{PRINTED[op]['table']:5s}] (1/y)^D: {sp.factor(t['lead']['D'])};  (1/y)^(D-1): {sp.factor(t['lead']['D-1'])};"
              f"  (1/y)^(D-2): {sp.factor(t['lead']['D-2'])};  1/y: {t['fin']};  match {m[op]}")
    de = sp.factor(sp.sympify(rC["eps1"]["lead"]["D-2"]) - PRINTED["eps1"]["lead"]["D-2"])
    print("   Table XVI: corrected - printed, (1/y)^(D-2):", de, " expected -(2D-3)(3D+4)/(16(D+1)):",
          sp.simplify(de + (2*D-3)*(3*D+4)/(16*(D+1))) == 0, "; at D=4:", de.subs(D, 4))
    print("   Table XVI: corrected - printed, 1/y:", rC["eps1"]["fin"] - PRINTED["eps1"]["fin"])
    co = corrected_outputs()["totals"]
    ok = all(sp.simplify(sp.sympify(rC[op]["lead"][p]) - co[op][p]) == 0 for op in OPS for p in ("D", "D-1", "D-2")) \
        and all(sp.simplify(rC[op]["fin"] - co[op]["1/y"]) == 0 for op in OPS)
    print("   derived.corrected_outputs() agrees with this computation:", ok)

    # ---------------- B
    print("\nB. T06-2: do the printed XII/XIII Totals use the primed Table VI terms?")
    rApp = assemble({"coeff": C, "variant": VARIANT_APPENDIX})["totals"]
    mApp = cmp(rApp)
    print("   appendix variant (primes restored, Table VII as printed): XII", mApp["gamma1"], " XIII", mApp["gamma2"])
    r1 = assemble({"coeff": C, "variant": dict(VARIANT_APPENDIX, VI_gamma1_last="printed")})["totals"]
    m1 = cmp(r1)
    print("   gamma1 last term unprimed only : XII", m1["gamma1"], " XIII", m1["gamma2"],
          " gamma1 (1/y)^D:", sp.factor(r1["gamma1"]["lead"]["D"]), " 1/y:", r1["gamma1"]["fin"])
    r2 = assemble({"coeff": C, "variant": dict(VARIANT_APPENDIX, VI_gamma2_32y="printed")})["totals"]
    m2 = cmp(r2)
    print("   gamma2 -32y term unprimed only : XII", m2["gamma1"], " XIII", m2["gamma2"],
          " gamma2 (1/y)^D:", sp.factor(r2["gamma2"]["lead"]["D"]), " 1/y:", r2["gamma2"]["fin"])

    # ---------------- C
    print("\nC. D=4 direct, corrected inputs: all terms y^k ln^l y with l>0 (units H^4/pi^4)")
    f4 = f_D4(C, VARIANT_CORRECTED)
    N2 = Fraction(1, 256)
    for op in OPS:
        logs = {k: v * N2 for k, v in f4[op].t.items() if k[1] > 0}
        print(f"   {op:7s}", {f"y^{k[0]} ln^{k[1]}y": str(v) for k, v in sorted(logs.items())} or "none")

    # ---------------- D
    print("\nD. Dropped ln y terms acting with their operators (D=4, functions of y)")
    y, u = sp.symbols("y u", positive=True)

    def lap(g):          # nabla^2 g(y) / (H^2 aa')
        return 4*(y + u - 2)*sp.diff(g, y, 2) + 6*sp.diff(g, y)

    G = sp.log(y)
    eps1_part = lap(G)                    # eps1[g] = aa' H^2 nabla^2 g  ->  (aa')^2 H^4 lap(g)
    zeta_part = lap(lap(G))               # zeta[g] = nabla^4 g          ->  (aa')^2 H^4 lap(lap(g))
    Delta = sp.expand(sp.Rational(9, 32)*eps1_part - sp.Rational(1, 32)*zeta_part)
    print("   eps1[ln y]/((aa')^2 H^4) =", sp.factor(eps1_part))
    print("   zeta[ln y]/((aa')^2 H^4) =", sp.factor(zeta_part))
    print("   Delta/((aa')^2 H^4 * H^4/pi^4) =", sp.factor(Delta))
    print("   coefficient of 1/y^4:", sp.factor(Delta.coeff(y, -4)), "  (nonzero unless a = a')")
    print("   Delta at y=1/3, u=5/2:", sp.nsimplify(Delta.subs({y: sp.Rational(1, 3), u: sp.Rational(5, 2)})))
    print("   ln 4 shift is annihilated: lap(1) =", lap(sp.Integer(1)))
    print("   Table IV units (kappa~^2 H^4/(4pi)^4 = H^4/(256 pi^4)), x = y/4:")
    print("     (aa')^2 H^2 nabla^2 (eps1) row: +", 256*sp.Rational(9, 32), "ln x ;  (aa') nabla^4 (zeta) row:", 256*sp.Rational(-1, 32), "ln x")
