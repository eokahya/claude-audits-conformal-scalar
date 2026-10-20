"""check_global_sum.py -- end-to-end pointwise test of the assembled f_X with the actual propagators.

Purpose
    Test that the eleven assembled coefficient functions reproduce the bracket of (66):
        sum_X X[f_X]  ==  C1a F d0^2 d0'^2 A + C2a F nabla^4 A + C3a F nabla^2(d0^2+d0'^2) A
                        + Cb F nabla^2 d0 d0' B + C1c F d0^2 d0'^2 C + C2c F nabla^4 C + C3c F nabla^2(d0^2+d0'^2) C
    pointwise at x != x' (spacelike), for generic D, using the actual series (48)-(50) and (63)
    truncated at the same order on both sides.  The LHS here is built from an independent
    transcription of (48)-(50) as explicit sympy functions (not from engine.py), differentiated in
    conformal coordinates; the RHS applies the operators (80)-(90) to the engine's f_X.
    Since the identities hold term by term for every power, both sides agree exactly up to rounding
    (no truncation error) when the identity tables are right.
Variants: V4 (tables that reproduce the printed Totals) and V5 (Table VII eps1 sign corrected).
Method: sympy expressions in (eta, eta', r), H = 1, numeric D, 40-digit evaluation, two points.
Expected result: V5 relative residual ~1e-30 or smaller; V4 relative residual O(1e-2 .. 1).
Runtime: about 2-4 minutes.
"""
import sympy as sp
from check_identity_tables import eta, etap, r, yexpr, lap, box, apply_op, POINTS
from derived import assemble, coeff_from_60
from engine import to_expr, D as Dsym
import printed_inputs as PI

NM = 6       # series truncation used on both sides


def props(Dv, nmax=NM):
    """Independent transcription of (48)-(50), (63) with H=1 and N = (4 pi)^{-D/2} set to 1."""
    y = sp.Symbol("y", positive=True)
    h = Dv / 2
    F = sp.gamma(h - 1) * (4 / y) ** (h - 1)
    A = F + sp.gamma(h + 1) / (h - 2) * (4 / y) ** (h - 2)
    B = F
    C = F
    for n in range(1, nmax + 1):
        A += sp.gamma(n + Dv - 1) / sp.gamma(n + h) / n * (y / 4) ** n \
            - sp.gamma(n + h + 1) / ((n - h + 2) * sp.gamma(n + 2)) * (y / 4) ** (n - h + 2)
    for n in range(0, nmax + 1):
        B += -(sp.gamma(n + Dv - 2) / sp.gamma(n + h) * (y / 4) ** n - sp.gamma(n + h) / sp.gamma(n + 2) * (y / 4) ** (n - h + 2))
        C += (n + 1) * sp.gamma(n + Dv - 3) / sp.gamma(n + h) * (y / 4) ** n \
            - (n - h + 3) * sp.gamma(n + h - 1) / sp.gamma(n + 2) * (y / 4) ** (n - h + 2)
    return y, F, A, B, C


def lhs_expr(Dv, coeff):
    y, F, A, B, C = props(Dv)
    Y = yexpr()
    Fx, Ax, Bx, Cx = [e.subs(y, Y) for e in (F, A, B, C)]
    c = {k: sp.nsimplify(v.subs(Dsym, Dv)) for k, v in coeff.items()}
    d00 = lambda X: sp.diff(X, eta, 2, etap, 2)
    nab4 = lambda X: lap(lap(X, Dv), Dv)
    s3 = lambda X: lap(sp.diff(X, eta, 2) + sp.diff(X, etap, 2), Dv)
    sb = lambda X: lap(sp.diff(X, eta, etap), Dv)
    return Fx * (c["1a"] * d00(Ax) + c["2a"] * nab4(Ax) + c["3a"] * s3(Ax) + c["b"] * sb(Bx)
                 + c["1c"] * d00(Cx) + c["2c"] * nab4(Cx) + c["3c"] * s3(Cx))


def fn_to_expr(fn, Dv, nmax=NM):
    """engine Fn -> sympy function of y with the normalisation of props() (N=1, H=1)."""
    y = sp.Symbol("y", positive=True)
    g = sp.gamma(Dv / 2 - 1) * 4 ** (Dv / 2)
    G1 = sp.gamma(Dv + 1) / sp.gamma(Dv / 2 + 1)
    out = 0
    for (m, j), v in fn.t.items():
        c = to_expr(v).subs(Dsym, Dv)
        unit = g ** 2 if m == -2 else g * G1
        out += c * unit * y ** (j + m * Dv / 2)
    return y, out


if __name__ == "__main__":
    C60 = coeff_from_60()
    base = dict(PI.DEFAULT_VARIANT, V_third_label="zeta", VI_gamma1_last="primed", VI_gamma2_32y="primed", VI_beta_swap=True)
    for Dv in [sp.Rational(43, 10)]:
        L = lhs_expr(Dv, C60)
        Lv = [sp.N(L.subs(pt), 40) for pt in POINTS]
        for name, var in [("V4", base), ("V5", dict(base, VII_eps1_sign="flipped")), ("V5b", dict(base, VII_eps1_sign="gamma_equiv"))]:
            res = assemble({"coeff": C60, "variant": var, "nmax": NM})
            R = 0
            for op in PI.OPS:
                y, g = fn_to_expr(res["f"][op], Dv)
                R += apply_op(op, g.subs(y, yexpr()), Dv)
            Rv = [sp.N(R.subs(pt), 40) for pt in POINTS]
            rel = [float(abs(a - b) / abs(a)) for a, b in zip(Lv, Rv)]
            print(f"D = {Dv}  {name}: LHS = {[sp.N(v, 15) for v in Lv]}  RHS = {[sp.N(v, 15) for v in Rv]}  rel. residual = {['%.2e' % x for x in rel]}")
