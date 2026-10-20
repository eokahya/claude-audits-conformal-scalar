"""check_RR_D4.py -- independent check that the CC-CC 3-point bracket vanishes for x != x' at D = 4.

Purpose
    check_D4_endtoend.py finds that the bracket of (66) (coefficients from (60), D = 4 propagators)
    is zero for x != x'.  This script checks the same statement from scratch, without (60) and
    without the T08 helpers: it contracts the full graviton propagator (42)-(46) of Paper A,
        i[mu nu Delta rho sigma] = sum_I T^I_{mu nu rho sigma} iDelta_I ,
    with Pi_{mu nu}(d) Pi_{rho sigma}(d'), Pi_{mu nu}(d) = d_mu d_nu - eta_{mu nu} d^2 (T04 (1)),
    i.e. it evaluates <R1(x) R1(x')>_0 directly, in Cartesian conformal coordinates.
Equations used
    A (42)-(46) (tensor factors), the D = 4 propagators A = 4/y - 2 ln y, B = C = F = 4/y (units
    H = 1, N = H^2/(16 pi^2) = 1; T02 (2)), y = a a'(|x-x'|^2 - (eta-eta')^2), a = -1/eta.
    Index placement: mu,nu at x and rho,sigma at x' raised with eta^{mu nu} = diag(-1,1,1,1).
Method
    sympy, x' = (eta', 0, 0, 0), x = (eta, x1, x2, x3).  The ln(aa') part of iDelta_A is annihilated by
    Pi Pi' and is omitted.  Evaluation with 50 digits at three points; the size of the largest single
    term of the contraction is printed for scale.  Also prints, as a control, the same contraction with
    the C-type tensor coefficient perturbed by 1% (must be nonzero).
Expected result
    |<R1 R1'>| / (largest term) at the 1e-45 level at all points; the control is O(1e-2).
Runtime: about 1 minute.
"""
import itertools
import sympy as sp

e, ep, x1, x2, x3 = sp.symbols("eta etap x1 x2 x3", real=True)
X = [e, x1, x2, x3]          # derivatives d_mu act on x
XP = [ep, None, None, None]  # d'_0 acts on eta'; d'_i = -d_i on functions of x - x'
Dd = 4
eta_m = sp.diag(-1, 1, 1, 1)
a, ap = -1 / e, -1 / ep
Y = a * ap * (x1**2 + x2**2 + x3**2 - (e - ep)**2)
F = 4 / Y
props = {"A": 4 / Y - 2 * sp.log(Y), "B": F, "C": F}


def d(f, mu):
    return sp.diff(f, X[mu])


def dp(f, mu):
    return sp.diff(f, ep) if mu == 0 else -sp.diff(f, X[mu])


def etabar(m, n):
    return 0 if (m == 0 or n == 0) else eta_m[m, n]


def dl(m, n):
    return 1 if (m == 0 and n == 0) else 0


def T(I, m, n, r, s, cpert=1):
    """All indices down; A (44)-(46)."""
    if I == "A":
        return (etabar(m, r) * etabar(s, n) + etabar(m, s) * etabar(r, n)) - sp.Rational(2, Dd - 3) * etabar(m, n) * etabar(r, s)
    if I == "B":
        # -4 delta^0_(mu etabar_nu)(rho delta^0_sigma), unit-weight symmetrisation in (mu nu) and (rho sigma)
        tot = 0
        for (p, q) in [(m, n), (n, m)]:
            for (u, v) in [(r, s), (s, r)]:
                tot += dl(p, 0) * etabar(q, u) * dl(v, 0)
        return -4 * tot / 4
    if I == "C":
        return cpert * sp.Rational(2, (Dd - 2) * (Dd - 3)) * ((Dd - 3) * dl(m, n) + etabar(m, n)) * ((Dd - 3) * dl(r, s) + etabar(r, s))


def raise_idx(m):
    return eta_m[m, m]


def contraction(cpert=1):
    """Pi_{mu nu}(d) Pi_{rho sigma}(d') T^{mu nu rho sigma} iDelta  =  sum over components."""
    terms = []
    box = lambda f: sum(eta_m[k, k] * d(d(f, k), k) for k in range(4))
    boxp = lambda f: sum(eta_m[k, k] * dp(dp(f, k), k) for k in range(4))
    for I, G in props.items():
        for m, n, r, s in itertools.product(range(4), repeat=4):
            t = T(I, m, n, r, s, cpert) * raise_idx(m) * raise_idx(n) * raise_idx(r) * raise_idx(s)
            if t == 0:
                continue
            # Pi_{mn}(d) Pi_{rs}(d') G, with Pi_{mn} = d_m d_n - eta_{mn} box
            g1 = dp(dp(G, r), s) - (eta_m[r, s] * boxp(G) if r == s else 0)
            g2 = d(d(g1, m), n) - (eta_m[m, n] * box(g1) if m == n else 0)
            terms.append(t * g2)
    return terms


if __name__ == "__main__":
    pts = [{e: sp.Rational(-7, 10), ep: sp.Rational(-13, 10), x1: sp.Rational(1, 2), x2: sp.Rational(3, 5), x3: sp.Rational(1, 3)},
           {e: sp.Rational(-1), ep: sp.Rational(-2), x1: sp.Rational(1, 1), x2: sp.Rational(1, 7), x3: sp.Rational(1, 2)},
           {e: sp.Rational(-3, 2), ep: sp.Rational(-2, 5), x1: sp.Rational(2, 1), x2: sp.Rational(-1, 3), x3: sp.Rational(5, 4)}]
    for label, cp in [("propagator (42)-(46)", 1), ("control: C tensor x 1.01", sp.Rational(101, 100))]:
        terms = contraction(cp)
        print(label)
        for pt in pts:
            vals = [sp.N(t.subs(pt), 50) for t in terms]
            tot = sum(vals)
            big = max(abs(v) for v in vals)
            print(f"   y = {sp.N(Y.subs(pt), 6)}:  <R1 R1'>/F^0 = {sp.N(tot, 8)}   largest term = {sp.N(big, 8)}   ratio = {sp.N(abs(tot) / big, 4)}")
