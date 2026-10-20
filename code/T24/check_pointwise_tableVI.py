"""check_pointwise_tableVI.py -- T24: pointwise D = 4 tests of Table VI of Paper B (arXiv:1704.05880v3) at x != x',
in explicit conformal coordinates, independent of the localization identities (145)-(147) and of the y-ODE form
of Box (operators applied literally by exact truncated Taylor series, jets.py).

At x != x' every delta term vanishes and the localization identities are exact at D = 4, so
    Table VI  =  s_N sum_X X[f_X(D=4)]  +  Table I  =  full kinetic kernel / kappa^2      pointwise.

First draft (printed inputs; s_N = +1; three spacelike points from random.seed(24), H in {7/10, 13/10, 3/2}):
  (a) per operator: X[f_X] (direct, jets) minus the contribution of X to the derived rows        -> exact 0
  (b) derived Table VI (printed inputs) minus [sum_X X f_X + Table I (printed)]                   -> exact 0
  (c) printed Table VI minus [sum + Table I] for the variants of the first draft                   -> nonzero
Sequential pass (corrected inputs; three spacelike points from random.seed(2424), H = 1):
  (d) per operator: X[f_X corrected] (T17 Totals + 1/y slot with logs + dropped y^0 logs) minus the
      contribution of X to the corrected rows                                                          -> exact 0
  (e) corrected Table VI minus [sum_X X f_X(corrected) + Table I (corrected)]                        -> exact 0
  (f) corrected Table VI minus the kernel of (62) computed in explicit coordinates (explicit62.py)  -> ~1e-35
  (g) canonical localized representation (no nabla^2 rows) minus the same kernel                    -> ~1e-35
  (h) printed Table VI minus the kernel; corrected table without the dropped logs minus the kernel  -> nonzero
Values: units kappa^2 H^4/(4 pi)^4; exact results are polynomials in the formal symbols LY = ln(y0/4),
LAA = ln(a a'); numbers are 15-digit (first draft) or 40-digit (sequential) evaluations.
Runtime: about 2-3 minutes.
"""
import random
import sympy as sp
import printed_inputs as P
import printed_targets as T
import corrected_inputs as CI
import derived as Dv
import explicit62 as E
from jets import Point, Y, as_ydict

R = sp.Rational


def rows_value(pt, rows, lit_row11=False):
    """Sum over rows of prefactor * H^hp * Box^nb Lap^nl [coef(x)] at the point."""
    tot = 0
    for (pref, nb, nl), coef in rows.items():
        if sp.sympify(coef) == 0:
            continue
        hp = 4 - 2*nb - 2*nl
        if lit_row11 and (pref, nb, nl) == ('aa2', 2, 1):
            hp = 2
        g = pt.op(pt.of_y(as_ydict(coef, P.x, P.lnaa)), nb, nl)
        tot += pt.prefactor(pref)*pt.H**hp*g.value()
    return sp.expand(tot)


def f_dict(X, totals, corrected):
    """f_X(D=4) in units kappa^2 H^4/(4pi)^4 as {power of ln(Y/4): coefficient(Y)}."""
    t = totals[X]
    c1 = sp.nsimplify(sp.sympify(t['c1']).subs(P.D, 4))
    c2 = sp.nsimplify(sp.sympify(t['c2']).subs(P.D, 4))
    if not corrected:
        return {0: 256*(c1/Y**3 + c2/Y**2 + t['e']/Y)}
    dl = Dv.DROPPED_LOGS.get(X, 0)
    return {0: 256*(c1/Y**3 + c2/Y**2 + t['c']/Y), 1: 256*(t['l']/Y + dl)}


def direct_value(pt, s_N=1, totals=None, only=None, corrected=False):
    """s_N * sum_X X[f_X(D=4)] (explicit coordinates)."""
    totals = totals or P.TOTALS
    tot = 0
    for X in totals:
        if only is not None and X != only:
            continue
        jf = pt.of_y(f_dict(X, totals, corrected))
        for (w, pref, nb, nl) in P.OPERATORS[X]:
            hp = 4 - 2*nb - 2*nl
            tot += s_N*w*pt.prefactor(pref)*pt.H**hp*pt.op(jf, nb, nl).value()
    return sp.expand(tot)


def show(pt, v, n=15):
    v = sp.expand(v)
    return f"{str(pt.numeric(v, n)):>44s}   ({'exact 0' if v == 0 else 'nonzero'})"


def points(seed, Hs):
    random.seed(seed)
    pts = []
    while len(pts) < 3:
        H = random.choice(Hs)
        eta0 = -R(random.randint(3, 9), 4)
        etap = -R(random.randint(10, 19), 4)
        r0 = R(random.randint(8, 30), 3)
        if r0**2 > (eta0 - etap)**2 + 1:
            pts.append(Point(eta0, etap, r0, H, N=6))
    return pts


def first_draft():
    print("######## FIRST DRAFT: printed inputs ########")
    pts = points(24, [R(7, 10), R(13, 10), R(3, 2)])
    main_inp = Dv.default_inputs(s_N=+1)
    contrib = Dv.contributions(main_inp)
    derived_rows = Dv.assemble(main_inp)
    TI = P.TABLE_I
    TI_no12 = Dv.default_inputs(tableI='no12lnx')['tableI']
    tot_b2 = {k: dict(v) for k, v in P.TOTALS.items()}
    tot_b2['beta2']['c2'] = -tot_b2['beta2']['c2']
    for i, pt in enumerate(pts):
        print(f"== point {i}: eta = {pt.eta0}, eta' = {pt.etap}, r = {pt.r0}, H = {pt.H}, y = {pt.y0} ==", flush=True)
        for X in P.TOTALS:
            dX = direct_value(pt, 1, only=X)
            cX = rows_value(pt, contrib[X])
            print(f"  (a) {X:7s}: minus derived contribution: {show(pt, cX - dX)}", flush=True)
        direct = direct_value(pt, 1)
        vTI, vTI12 = rows_value(pt, TI), rows_value(pt, TI_no12)
        vDer = rows_value(pt, derived_rows)
        print(f"  (b) derived Table VI - [sum + Table I]               : {show(pt, vDer - direct - vTI)}")
        vPr = rows_value(pt, T.TABLE_VI_PRINTED)
        print(f"  (c) printed Table VI - [sum + Table I]               : {show(pt, vPr - direct - vTI)}")
        print(f"      printed Table VI - [sum + Table I w/o 12 ln x]   : {show(pt, vPr - direct - vTI12)}")
        dB2 = direct_value(pt, 1, totals=tot_b2)
        print(f"      same, with c2(beta2) -> -c2(beta2)               : {show(pt, vPr - dB2 - vTI12)}")
        dm = direct_value(pt, -1)
        print(f"      printed Table VI - [-sum + Table I] (s_N = -1)   : {show(pt, vPr - dm - vTI)}")
        vPrLit = rows_value(pt, T.TABLE_VI_PRINTED, lit_row11=True)
        print(f"      row 11 literal (H^2) minus H^-2 reading          : {show(pt, vPrLit - vPr)}", flush=True)


def sequential():
    print("\n######## SEQUENTIAL PASS: corrected inputs; kernel of (62) in explicit coordinates ########")
    pts = points(2424, [R(1)])
    ker = E.kernel_expr()
    cinp = Dv.corrected_inputs_dict()
    contrib = Dv.contributions(cinp)
    rowsC = Dv.assemble(cinp)
    rowsC0 = Dv.assemble(Dv.corrected_inputs_dict(dropped_logs=False))
    rowsK = Dv.canonical_rep_rows()
    totC = CI.TOTALS_CORR
    for i, pt in enumerate(pts):
        print(f"== point {i}: eta = {pt.eta0}, eta' = {pt.etap}, r = {pt.r0}, H = {pt.H}, y = {pt.y0} ==", flush=True)
        for X in totC:
            dX = direct_value(pt, 1, totals=totC, only=X, corrected=True)
            cX = rows_value(pt, contrib[X])
            print(f"  (d) {X:7s}: minus corrected contribution: {show(pt, cX - dX)}", flush=True)
        dsum = direct_value(pt, 1, totals=totC, corrected=True)
        vTI = rows_value(pt, CI.TABLE_I_CORR)
        vC = rows_value(pt, rowsC)
        print(f"  (e) corrected Table VI - [sum + Table I corr.]        : {show(pt, vC - dsum - vTI)}")
        kv = E.kernel_value(ker, pt.eta0, pt.etap, pt.r0, 45)
        num = lambda v: pt.numeric(v, 45)
        print(f"  (f) kernel of (62), explicit coordinates             : {sp.N(kv, 20)}")
        print(f"      corrected Table VI - kernel                      : {sp.N(num(vC) - kv, 5)}"
              f"   (relative {sp.N((num(vC) - kv)/kv, 3)})")
        vK = rows_value(pt, rowsK)
        print(f"  (g) canonical representation - kernel                : {sp.N(num(vK) - kv, 5)}")
        vP = rows_value(pt, T.TABLE_VI_PRINTED)
        print(f"  (h) printed Table VI - kernel                        : {sp.N(num(vP) - kv, 12)}")
        vC0 = rows_value(pt, rowsC0)
        print(f"      corrected without dropped y^0 logs - kernel      : {sp.N(num(vC0) - kv, 12)}", flush=True)


if __name__ == '__main__':
    first_draft()
    sequential()
