"""derived.py -- assemble(inputs): recompute every T08 target from an inputs dictionary.

Purpose
    From the printed identity Tables V-VIII, the coefficients of (66) and the propagator
    series (48)-(50), (63), build the eleven coefficient functions
        f_X = C1a VI_X[A] + C2a V_X[A] + C3a VII_X[A] + Cb VIII_X[B]
            + C1c VI_X[C] + C2c V_X[C] + C3c VII_X[C]                 (Paper A (66), (91))
    as exact power series in y (engine.py) and extract the 'Totals' in the paper's sense:
      * exact-D coefficients of (1/y)^D, (1/y)^{D-1}, (1/y)^{D-2}  [units H^{2D-4} pi^{-D} Gamma(D/2-1)^2]
      * the finite D=4 coefficient of 1/y                           [units H^4/pi^4]
    plus diagnostics: any half-family power more singular than y^{1-D/2}, and the
    D->4 structure (pole / constant / ln y) of the first dropped orders.

inputs dictionary (all optional; defaults = our corrected inputs, VARIANT_CORRECTED below, with the
coefficients obtained from printed (60))
    'coeff'   : dict '1a','2a','3a','b','1c','2c','3c' -> sympy expression in D
    'variant' : dict of switches, see printed_inputs.DEFAULT_VARIANT; ready-made:
                VARIANT_LITERAL   -- Tables V-VIII exactly as printed
                VARIANT_APPENDIX  -- what the appendix evidently used (reproduces all printed Totals):
                                     Table V third row = zeta, the two primes of Table VI restored,
                                     Table VI beta1/beta2 rows exchanged, Table VII as printed
                VARIANT_CORRECTED -- VARIANT_APPENDIX + Table VII eps1 sign flipped (identity holds)
                VARIANT_CORRECTED_GAMMA -- same correction placed in the gamma1/gamma2 rows
    'slots'   : optional per-operator override {op: {component: (coeff_key, propagator)}}
                (used to test slot labels such as C1a vs C1c in Table XV, or FB vs FC in XIII)
    'nmax'    : truncation of propagator series (default engine.NMAX)

Expected result: see check_totals.py / expected_output.
Runtime: about 10-20 s per call.
"""
import sympy as sp
from engine import Fn, K, Dq, D, Ctx, NMAX, to_expr, G1_over_g_expr
import printed_inputs as PI


VARIANT_LITERAL = dict(PI.DEFAULT_VARIANT, V_third_label="delta")
VARIANT_APPENDIX = dict(PI.DEFAULT_VARIANT, V_third_label="zeta", VI_gamma1_last="primed",
                        VI_gamma2_32y="primed", VI_beta_swap=True)
VARIANT_CORRECTED = dict(VARIANT_APPENDIX, VII_eps1_sign="flipped")
VARIANT_CORRECTED_GAMMA = dict(VARIANT_APPENDIX, VII_eps1_sign="gamma_equiv")


def coeff_from_60():
    """Expand the printed bracket of (60) into the seven structures of (66)."""
    d0, d0p, L = PI.d0, PI.d0p, PI.L
    out = {k: sp.Integer(0) for k in ["1a", "2a", "3a", "b", "1c", "2c", "3c"]}
    sym_check = []
    for c, op, X in PI.EQ60_TERMS:
        poly = sp.Poly(sp.expand(op), d0, d0p, L)
        for mon, cc in poly.terms():
            e0, e0p, eL = mon
            val = sp.together(c * cc)
            if (e0, e0p, eL) == (2, 2, 0):
                key = "1" + X.lower()
            elif (e0, e0p, eL) == (0, 0, 2):
                key = "2" + X.lower()
            elif (e0, e0p, eL) in [(2, 0, 1), (0, 2, 1)]:
                key = "3" + X.lower()
                sym_check.append(((e0, e0p), X, val))
                val = val / 2          # C3 multiplies nabla^2 (d0^2 + d0'^2): count each half
            elif (e0, e0p, eL) == (1, 1, 1):
                key = "b"
            else:
                raise ValueError(("unexpected monomial", mon, X))
            out[key] = out[key] + val
    out = {k: sp.factor(sp.simplify(v)) for k, v in out.items()}
    # symmetry of the nabla^2 d0^2 and nabla^2 d0'^2 parts
    sym = {}
    for (e, X, v) in sym_check:
        sym.setdefault(X, {}).setdefault(e, 0)
        sym[X][e] += v
    for X in sym:
        assert sp.simplify(sym[X][(2, 0)] - sym[X][(0, 2)]) == 0, "asymmetric nabla^2 d0^2 parts"
    return out


def toK(expr):
    return K.from_expr(sp.sympify(expr)) if not isinstance(expr, type(K(0))) else expr


def build_f(inputs=None):
    inputs = inputs or {}
    coeff = inputs.get("coeff") or coeff_from_60()
    variant = dict(PI.DEFAULT_VARIANT)
    variant.update(inputs.get("variant", VARIANT_CORRECTED))
    nmax = inputs.get("nmax", NMAX)
    slots = inputs.get("slots", {})
    ctx = {X: Ctx(X, nmax) for X in "ABC"}
    rows = {}
    for comp, (tab, X) in PI.COMPONENTS.items():
        rows[comp] = tab(ctx[X], variant)
    # rows with a different propagator for slot overrides
    alt_rows = {}
    f = {}
    for op in PI.OPS:
        tot = Fn()
        if op in slots:
            for comp, (ckey, Xalt) in slots[op].items():
                tab, X = PI.COMPONENTS[comp]
                if Xalt != X:
                    if (comp, Xalt) not in alt_rows:
                        alt_rows[(comp, Xalt)] = tab(ctx[Xalt], variant)
                    r = alt_rows[(comp, Xalt)]
                else:
                    r = rows[comp]
                if op in r:
                    tot = tot + r[op] * toK(coeff[ckey])
        else:
            for comp in PI.COMPONENTS:
                if op in rows[comp]:
                    tot = tot + rows[comp][op] * toK(coeff[comp])
        f[op] = tot
    return f, coeff, variant


def totals(f):
    """Extract the Totals in the paper's sense from a dict of Fn."""
    g = sp.Rational(3, 4)          # G1/g at D=4
    res = {}
    for op, fn in f.items():
        lead = {p: sp.factor(to_expr(fn.coeff(-2, j))) for p, j in [("D", 0), ("D-1", 1), ("D-2", 2)]}
        c3 = to_expr(fn.coeff(-2, 3))
        c1h = to_expr(fn.coeff(-1, 1))
        fin = sp.nsimplify(sp.simplify(c3.subs(D, 4) + g * c1h.subs(D, 4)))
        bad = {k: to_expr(v) for k, v in fn.t.items() if (k[0] == -2 and k[1] < 0) or (k[0] == -1 and k[1] < 1) or k[0] == 0}
        res[op] = {"lead": lead, "fin": fin, "bad": bad,
                   "fin_parts": (sp.simplify(c3.subs(D, 4)), sp.simplify(g * c1h.subs(D, 4)))}
    return res


def dropped_D4(fn, jfull, jhalf, order=1):
    """D->4 expansion of c_full y^{jfull-D} U + c_half y^{jhalf-D/2} U G1/g (units H^4/pi^4 at D=4,
    with U and G1/g expanded around D=4 too).  Returns (pole, const, ln-y coefficient) of the
    combination, where y^{p} = y^{p(4)} (1 + (p-p(4)) ln y + ...)."""
    eps, ly = sp.symbols("epsilon lny")
    U_ratio = (sp.pi ** (-D) * sp.gamma(D / 2 - 1) ** 2) / sp.pi ** (-4)     # U/(H^4 pi^-4) up to H^{2D-8}
    cf = to_expr(fn.coeff(-2, jfull)) * U_ratio
    ch = to_expr(fn.coeff(-1, jhalf)) * U_ratio * G1_over_g_expr()
    expr = (cf * (1 + (4 - D) * ly) + ch * (1 + (2 - D / 2) * ly))       # y^{-eps}, y^{-eps/2} to first order
    expr = expr.subs(D, 4 + eps)
    ser = sp.series(expr, eps, 0, 1).removeO()
    pole = sp.simplify(ser.coeff(eps, -1))
    fin = sp.simplify(ser.coeff(eps, 0))
    const = sp.simplify(fin.coeff(ly, 0))
    lnc = sp.simplify(fin.coeff(ly, 1))
    return sp.nsimplify(pole.coeff(ly, 0)), const, lnc


def assemble(inputs=None):
    """Main entry: returns {op: {'lead': {...}, 'fin': ..., 'bad': ...}} plus the f_X themselves."""
    f, coeff, variant = build_f(inputs)
    return {"totals": totals(f), "f": f, "coeff": coeff, "variant": variant}


# ---------------------------------------------------------------------------------------------
# Sequential pass: corrected outputs for later tasks (T11, T12, G01, G02).
# Inputs: ledger T04-2 (C1c, C3c from (60)), T05-2 (Table V row 3 = zeta), T06-1 (beta swap),
# T06-2 (primes), T07-1 (Table VII eps1 sign) == VARIANT_CORRECTED with coeff_from_60().
# The values below are reproduced by seq_check.py (section A) and check_totals.py (V5).
# Units: U = H^{2D-4} pi^{-D} Gamma(D/2-1)^2 for (1/y)^{D-k}; H^4/pi^4 for 1/y and ln y (D=4).
# All are coefficients of the bracket of (91) (no -4 kappa~^2 (aa')^{D/2-1} prefactor, T04-1).
# ---------------------------------------------------------------------------------------------
def corrected_outputs():
    Ds = sp.Symbol("D")
    tot = {
        "alpha":  {"D": 0, "D-1": 0, "D-2": -(Ds+2)*(Ds+4)/(128*(Ds-2)*(Ds+1)), "1/y": sp.Rational(-3, 32)},
        "beta1":  {"D": 0, "D-1": 0, "D-2": (Ds-1)*(Ds+2)*(Ds+4)/(128*(Ds+1)), "1/y": sp.Rational(9, 16)},
        "beta2":  {"D": 0, "D-1": 0, "D-2": -(Ds-2)*(Ds+2)*(Ds+4)/(256*(Ds+1)), "1/y": sp.Rational(-3, 16)},
        "gamma1": {"D": Ds*(Ds-20)*(Ds-2)*(Ds-1)*(Ds+2)/(32*(Ds+1)),
                   "D-1": (Ds-2)*(Ds**5-35*Ds**4+72*Ds**3-100*Ds**2-320*Ds+256)/(256*(Ds+1)),
                   "D-2": (Ds**7-51*Ds**6+240*Ds**5+532*Ds**4-5008*Ds**3+7072*Ds**2+1472*Ds-5632)/(4096*(Ds+1)),
                   "1/y": sp.Rational(-27, 16)},
        "gamma2": {"D": 3*Ds*(Ds-2)*(Ds-1)*(Ds+2)/(8*(Ds+1)),
                   "D-1": (Ds-2)*(Ds**4+18*Ds**3-17*Ds**2+8*Ds+8)/(64*(Ds+1)),
                   "D-2": -(Ds**7-55*Ds**6+536*Ds**5-2424*Ds**4+4916*Ds**3-1840*Ds**2-5552*Ds+4544)/(1024*(Ds-2)*(Ds+1)),
                   "1/y": sp.Rational(3, 16)},
        "gamma3": {"D": 0, "D-1": 0, "D-2": 0, "1/y": sp.Rational(3, 16)},
        "delta":  {"D": 0, "D-1": 0, "D-2": 0, "1/y": sp.Rational(1, 32)},
        "eps1":   {"D": 0, "D-1": 0, "D-2": (Ds**4-12*Ds**3+4*Ds**2+24*Ds-32)/(64*(Ds**2-1)), "1/y": sp.Rational(-21, 32)},
        "eps2":   {"D": 0, "D-1": 0, "D-2": -(Ds-2)*(13*Ds**2+6*Ds-16)/(128*(Ds**2-1)), "1/y": 0},
        "eps3":   {"D": 0, "D-1": 0, "D-2": (Ds-2)**2*(Ds+2)*(Ds+4)/(128*(Ds**2-1)), "1/y": sp.Rational(-1, 16)},
        "zeta":   {"D": 0, "D-1": 0, "D-2": 0, "1/y": 0},
    }
    return {
        "totals": tot,
        "dropped_nonanalytic_D4": {"eps1": "+9/32 ln y", "zeta": "-1/32 ln y"},   # units H^4/pi^4
        "table_IV_additions": {"(aa')^2 H^2 nabla^2": "+72 ln x", "(aa') nabla^4": "-8 ln x"},  # kappa~^2 H^4/(4pi)^4, bracket
        "table_XVI_shift": {"D-2": "-(2D-3)(3D+4)/(16(D+1)) U", "1/y": "-3/2 H^4/pi^4"},
        "decomposition": "printed Tables V-VIII with the ledger corrections (VARIANT_CORRECTED); "
                         "per-operator Totals depend on this choice, the sum over operators does not",
        # check_D4_endtoend.py, check_RR_D4.py (exact up to 50-60 digit rounding):
        "D4_identity": "LHS(66) = <R1 R1'>-bracket = 0 for x != x' at D = 4; "
                       "sum_X X[Total_X] = -(eps1[9/32 ln y] + zeta[-1/32 ln y]) = -Delta pointwise at D = 4",
        "nonlocal_CCCC_3pt_D4": "0: the CC-CC 3-point kernel of Paper A vanishes for x != x' at D = 4; "
                                "Table IV (correctly localized) must equal -Delta pointwise, and Table IV + "
                                "{eps1: +72 ln x, zeta: -8 ln x} must sum to 0 for x != x'",
        "bracket_away_from_D4": "nonzero, O(D-4) (check_lhs_Ddep.py: ratio/(D-4) ~ 0.008-0.009 at one point)",
    }


if __name__ == "__main__":
    print("coefficients from (60):")
    for k, v in coeff_from_60().items():
        print(" ", k, v)
    print("\nDerived Totals with the corrected inputs (units: H^{2D-4} pi^-D Gamma(D/2-1)^2 for the powers,"
          " H^4/pi^4 for 1/y at D=4):")
    r = assemble()
    for op, t in r["totals"].items():
        print(f"  {op:7s} (1/y)^D: {t['lead']['D']};  (1/y)^(D-1): {t['lead']['D-1']};  (1/y)^(D-2): {t['lead']['D-2']};  1/y: {t['fin']}")
