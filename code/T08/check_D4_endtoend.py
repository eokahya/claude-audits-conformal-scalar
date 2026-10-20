"""check_D4_endtoend.py -- end-to-end test at D = 4 of the Totals and of the dropped logarithms (T08-1).

Purpose
    Test, directly at D = 4 and with the closed-form D = 4 propagators, the pointwise (x != x') identity
        LHS(66)  =  sum_X X[ Total_X ]  +  sum_X X[ ln-content_X ] ,
    where Total_X are the T08 Totals (corrected inputs) and ln-content = {eps1: +9/32 ln y, zeta: -1/32 ln y}
    (units H^4/pi^4).  It also shows that LHS(66) itself vanishes identically at D = 4, so that
        sum_X X[ Total_X ]  =  -Delta   (pointwise, D = 4),
    i.e. the image of the Totals is exactly minus the image of the dropped logarithms.
    The test is independent of the series engine: the LHS is the bracket of (66) built by explicit
    differentiation in conformal coordinates, and the RHS applies the external operators (80)-(90)
    to the derived Totals (derived.corrected_outputs(), evaluated at D = 4).
Equations checked
    (66) with the coefficients from (60) (T04-2) at D = 4: C1a=-12, C2a=-4, C3a=8, Cb=4, C1c=9, C2c=1, C3c=-3;
    the Totals of Tables IX-XIX as derived in T08 (corrected inputs), and as printed (Table XVI differs);
    the dropped logarithms f_eps1 > +9/32 ln y, f_zeta > -1/32 ln y.
Method
    H = 1 and N = H^{D-2}/(4 pi)^{D/2} = 1, so F = 4/y, A = 4/y - 2 ln y (+const), B = C = F, and the units
    U and H^4/pi^4 both become 256.  y = a a'(r^2 - (eta-eta')^2), a = -1/eta.  sympy differentiation,
    mpmath evaluation with 60 digits, along paths r -> |eta-eta'| (y -> 0) at fixed eta, eta'.
    'scale' = largest single term of the LHS (the seven structures of (66) separately).
    R_corr  = LHS - X[Totals] - X[ln]       (must vanish),
    R_paper = LHS - X[Totals]               (= +Delta; y^4 R_paper -> 256*3(u-2)^2(aa')^2, u = (a^2+a'^2)/(aa')),
    R_print = LHS - X[printed Totals]       (printed Table XVI).
Expected result
    LHS/scale and R_corr/scale at the 1e-50 level (exact zero up to rounding).
    y^4 R_paper -> 768 (u-2)^2 (aa')^2 (= 48 and 1.2288 on the two paths).
    y^4 R_print -> about -720 and -195: the printed Totals fail even after the logarithms are added.
Runtime: about 3 s.
"""
import sympy as sp
import mpmath as mp
from check_identity_tables import eta, etap, r, yexpr, lap, apply_op
from derived import corrected_outputs
import printed_inputs as PI

mp.mp.dps = 60
D4 = 4
Ysym = sp.Symbol("y", positive=True)
Ds = sp.Symbol("D")


def lhs_terms():
    Y = yexpr()
    F = 4 / Y
    A = 4 / Y - 2 * sp.log(Y)
    B = C = F
    d00 = lambda X: sp.diff(X, eta, 2, etap, 2)
    nab4 = lambda X: lap(lap(X, D4), D4)
    s3 = lambda X: lap(sp.diff(X, eta, 2) + sp.diff(X, etap, 2), D4)
    sb = lambda X: lap(sp.diff(X, eta, etap), D4)
    return [F * t for t in (-12 * d00(A), -4 * nab4(A), 8 * s3(A), 4 * sb(B), 9 * d00(C), 1 * nab4(C), -3 * s3(C))]


def total_fn(t):
    """Total at D = 4 as a function of y (units 256)."""
    c = lambda v: sp.nsimplify(sp.sympify(v).subs(Ds, D4))
    return 256 * (c(t["D"]) * Ysym ** -4 + c(t["D-1"]) * Ysym ** -3 + c(t["D-2"]) * Ysym ** -2 + c(t["1/y"]) * Ysym ** -1)


def rhs(totals, logs):
    Y = yexpr()
    out = 0
    for op in PI.OPS:
        g = total_fn(totals[op]) + 256 * logs.get(op, 0) * sp.log(Ysym)
        out += apply_op(op, g.subs(Ysym, Y), D4)
    return out


if __name__ == "__main__":
    co = corrected_outputs()
    tot = co["totals"]
    printed = {k: dict(v) for k, v in tot.items()}
    printed["eps1"] = {"D": 0, "D-1": 0, "D-2": (Ds**4 + 12*Ds**3 - 24*Ds**2 - 20*Ds + 16) / (64*(Ds**2 - 1)),
                       "1/y": sp.Rational(27, 32)}
    logs = {"eps1": sp.Rational(9, 32), "zeta": sp.Rational(-1, 32)}
    Lt = lhs_terms()
    L = sum(Lt)
    args = (eta, etap, r)
    f_terms = [sp.lambdify(args, t, "mpmath") for t in Lt]
    funcs = {"R_corr": L - rhs(tot, logs), "R_paper": L - rhs(tot, {}), "R_print": L - rhs(printed, {})}
    funcs = {k: sp.lambdify(args, v, "mpmath") for k, v in funcs.items()}
    for (e, ep) in [(mp.mpf(-1), mp.mpf(-2)), (mp.mpf(-1), mp.mpf("-1.25"))]:
        a, ap = -1 / e, -1 / ep
        u = (a**2 + ap**2) / (a * ap)
        target = 768 * (u - 2)**2 * (a * ap)**2
        print(f"path eta={mp.nstr(e, 4)}, eta'={mp.nstr(ep, 4)}: a a' = {mp.nstr(a*ap, 6)}, u = {mp.nstr(u, 6)};"
              f" expected y^4 R_paper -> 768(u-2)^2(aa')^2 = {mp.nstr(target, 8)}")
        for k in range(2, 8):
            y = mp.mpf(10) ** (-k)
            rr = mp.sqrt((e - ep)**2 + y / (a * ap))
            tv = [f(e, ep, rr) for f in f_terms]
            scale = max(abs(v) for v in tv)
            vals = {n: f(e, ep, rr) for n, f in funcs.items()}
            print(f"   y=1e-{k}: scale = {mp.nstr(scale, 5)}  LHS/scale = {mp.nstr(sum(tv)/scale, 3)}"
                  f"  R_corr/scale = {mp.nstr(vals['R_corr']/scale, 3)}"
                  f"  y^4 R_paper = {mp.nstr(y**4 * vals['R_paper'], 10)}  y^4 R_print = {mp.nstr(y**4 * vals['R_print'], 10)}")
