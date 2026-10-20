"""check_engine.py -- self-tests of the G01 machinery (g01lib.py), independent of Paper A's tables.

Purpose / checks
  (a) Point.deriv (multivariate Faa di Bruno with exact y-derivatives) against direct sympy
      differentiation of y(x,x')^s, for 8 random derivative multisets of order 1-4 (mixed x, x'),
      at D = 4 and D = 5.
  (b) OpNum: nabla^2 and nabla^4 of y^s, Box of A (62) and Box^2, against direct sympy
      differentiation in conformal coordinates (D = 4 only, to keep sympy cheap).
  (c) The tensor factors A (44)-(46): pair-exchange symmetry T^I_{mu nu rho sigma} = T^I_{rho sigma mu nu}
      (this is why the two placements of the middle term of (26) agree, ledger T04-3), and
      T^A + T^B + T^C = 2 eta_{mu(rho} eta_{sigma)nu} - 2/(D-2) eta_{mu nu} eta_{rho sigma}
      (the dS-invariant/flat limit of the tensor structure).
  (d) PowFn: I is the inverse of d/dy on powers; the canonical antiderivative has no constant.
Expected result: (a), (b) relative differences < 1e-27; (c), (d) True.
Runtime: < 1 minute.
"""
import random
import itertools
import sympy as sp
import mpmath as mp
from g01lib import PowFn, OpNum, random_points, tensors

mp.mp.dps = 30
R = sp.Rational
H = R(7, 10)


def main():
    s = R(-13, 9)
    f = PowFn({s: 1})
    rng = random.Random(5)
    for Dv in (4, 5):
        pt = random_points(Dv, 1, 77 + Dv, H)[0]
        e = pt.yexpr ** s
        worst = 0
        for _ in range(8):
            k = rng.randint(1, 4)
            vs = [rng.randrange(2 * Dv) for _ in range(k)]
            direct = mp.mpf(str(sp.N(sp.diff(e, *[pt.sym[v] for v in vs]).subs(pt.sub), 40)))
            worst = max(worst, abs(pt.deriv(f, vs) - direct) / abs(direct))
        print(f"(a) D={Dv}: Faa di Bruno vs sympy, 8 random multisets: max rel. diff = {mp.nstr(worst, 3)}")
    # (b)
    Dv = 4
    pt = random_points(Dv, 1, 99, H)[0]
    X = pt.sym[:Dv]
    a = -1 / (H * X[0])
    lap = lambda G: sum(sp.diff(G, X[i], 2) for i in range(1, Dv))
    box = lambda G: -a ** -2 * sp.diff(G, X[0], 2) - (Dv - 2) * H / a * sp.diff(G, X[0]) + a ** -2 * lap(G)
    G = pt.yexpr ** s
    on = OpNum(pt)
    ops = on.all_ops(f)
    m2 = (on.a * on.ap) ** 2
    num = lambda ex: mp.mpf(str(sp.N(ex.subs(pt.sub), 40)))
    lG = lap(G)
    bG = box(G)
    comp = {
        "nabla^2 (eps1/(aa'H^2))": (ops["eps1"] / (on.a * on.ap * on.H ** 2), num(lG)),
        "nabla^4 (zeta)": (ops["zeta"], num(lap(lG))),
        "Box (beta1/((aa')^2 H^2))": (ops["beta1"] / (m2 * on.H ** 2), num(bG)),
        "Box^2 (alpha/(aa')^2)": (ops["alpha"] / m2, num(box(bG))),
        "nabla^2 Box (delta/(a^2+a'^2))": (ops["delta"] / (on.a ** 2 + on.ap ** 2), num(lap(bG))),
    }
    for k, (u, v) in comp.items():
        print(f"(b) D=4: OpNum {k:32s} vs sympy: rel. diff = {mp.nstr(abs(u - v) / abs(v), 3)}")
    # (c)
    for Dv in (4, 5, 6):
        T, eta = tensors(Dv)
        Rg = range(Dv)
        sym = all(T[I](m, n, r, q) == T[I](r, q, m, n) for I in "ABC" for m, n, r, q in itertools.product(Rg, repeat=4))
        tot = all(sp.simplify(sum(T[I](m, n, r, q) for I in "ABC")
                              - (eta[m][r] * eta[q][n] + eta[m][q] * eta[r][n] - R(2, Dv - 2) * eta[m][n] * eta[r][q])) == 0
                  for m, n, r, q in itertools.product(Rg, repeat=4))
        print(f"(c) D={Dv}: pair-exchange symmetry of T^A, T^B, T^C: {sym};  T^A+T^B+T^C = 2 eta eta - 2/(D-2) eta eta: {tot}")
    # (d)
    g = PowFn({R(-17, 11): 3, R(2, 7): -5})
    print("(d) d/dy I[g] == g:", (g.I(1).d(1) - g).is_zero(), "; I[d/dy g] == g (no constant):", (g.d(1).I(1) - g).is_zero())


if __name__ == "__main__":
    main()
