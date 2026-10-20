"""check_lhs_Ddep.py -- size of the bracket of (66) for x != x' near D = 4 (supporting check for T08-1).

Purpose
    check_D4_endtoend.py and check_RR_D4.py show that the CC-CC 3-point bracket of (66) (= <R1 R1'>/F up to
    normalization) vanishes identically for x != x' at D = 4.  This script shows that for D != 4 it does not
    vanish, and that it is O(D-4): the ratio |LHS| / (largest of the seven structures) at a fixed point.
Equations used
    (66) with the coefficients from (60) (T04-2), the series (48)-(50), (63), transcribed independently of
    engine.py in check_global_sum.props (H = 1, N = 1), truncated at n = 6 (the point has y/4 = 0.12,
    and n = 12 changes the value only in the 5th digit; see T08.tex).
Method
    sympy differentiation in conformal coordinates, mpmath 40 digits, point 1 of check_identity_tables.POINTS.
Expected result
    ratio about 8e-5 (D = 4.01), 9e-4 (D = 4.1), 3e-3 (D = 4.3): roughly linear in D-4.
Runtime: about 40 s.
"""
import sympy as sp
import mpmath as mp
import check_global_sum as G
from derived import coeff_from_60
from engine import D as Dsym
from check_identity_tables import eta, etap, r, POINTS, yexpr, lap

mp.mp.dps = 40
C60 = coeff_from_60()


def terms(Dv, nm=6):
    y, F, A, B, C = G.props(Dv, nm)
    Y = yexpr()
    Fx, Ax, Bx, Cx = [e.subs(y, Y) for e in (F, A, B, C)]
    c = {k: sp.nsimplify(v.subs(Dsym, Dv)) for k, v in C60.items()}
    d00 = lambda X: sp.diff(X, eta, 2, etap, 2)
    nab4 = lambda X: lap(lap(X, Dv), Dv)
    s3 = lambda X: lap(sp.diff(X, eta, 2) + sp.diff(X, etap, 2), Dv)
    sb = lambda X: lap(sp.diff(X, eta, etap), Dv)
    return [Fx * t for t in (c["1a"] * d00(Ax), c["2a"] * nab4(Ax), c["3a"] * s3(Ax), c["b"] * sb(Bx),
                             c["1c"] * d00(Cx), c["2c"] * nab4(Cx), c["3c"] * s3(Cx))]


if __name__ == "__main__":
    pt = POINTS[0]
    argv = [mp.mpf(sp.Rational(pt[s]).p) / sp.Rational(pt[s]).q for s in (eta, etap, r)]
    for Dv in [sp.Rational(401, 100), sp.Rational(41, 10), sp.Rational(43, 10)]:
        tv = [sp.lambdify((eta, etap, r), t, "mpmath")(*argv) for t in terms(Dv)]
        tot, big = sum(tv), max(abs(v) for v in tv)
        print(f"D = {float(Dv)}:  LHS = {mp.nstr(tot, 10)}   largest structure = {mp.nstr(big, 8)}"
              f"   ratio = {mp.nstr(abs(tot) / big, 4)}   ratio/(D-4) = {mp.nstr(abs(tot) / big / (Dv - 4), 4)}")
