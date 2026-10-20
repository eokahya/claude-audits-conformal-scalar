"""check_identities.py -- explicit-coordinate checks of (B.121), (B.124), (B.85), (B.86), (B.89), (B.127).

Purpose
    Independent numerical verification (explicit coordinates eta, eta', Dx in D-1 dimensions,
    sympy differentiation, 40 digits) of the identities used in the T20 derivation:
      (B.121)  F d_a d'_r d'_s A = d_a d'_r d'_s I^3[FA'''] + y_{a r' s'} (I[F'A'] + I^2[F'A''])
                                   + (y_a y_{r's'} + y_{r'} y_{s'a} + y_{s'} y_{r'a}) I[F'A'']
               for all index types a in {0, i}, r, s in {0', j'} (normalized symmetrization);
               the unnormalized reading (twice the bracket) is shown to FAIL;
      the same identity with three derivatives of arbitrary type (used for (2A) and (B));
      (B.124)  first and second derivatives of y;
      (B.85), (B.86), (B.89) two-derivative identities;
      (B.127)  aa'H^2 |Dx|^2 f = -(D-1)/2 I[f] - grad.grad' I^2[f] / (4 aa' H^2).
    F = y^p, A = y^q with generic p, q; I with zero integration constant.
Expected: all residuals ~1e-35 except the deliberately wrong variant.
Runtime: ~20 s.
"""
import itertools
import sympy as sp
import mpmath as mp
import brute

mp.mp.dps = 40
R = sp.Rational


def Ipow(c, e, n):
    """I^n[c y^e] -> (c', e')"""
    for _ in range(n):
        c, e = c / (e + 1), e + 1
    return c, e


def main():
    H = R(13, 10)
    p, q = R(-13, 10), R(7, 3)
    for Dval in [4, 5]:
        t, tp, xs, a, ap, y = brute.setup(Dval, H)
        sub, pt = brute.point(Dval, H, R(-7, 10), R(-3, 10), [R(3, 10), R(5, 11), R(2, 7), R(1, 3)][:Dval - 1])
        Fy = lambda k: sp.ff(p, k) * y**(p - k)
        Ay = lambda m: sp.ff(q, m) * y**(q - m)
        # I-functions of y as explicit powers
        def I_FkAm(n, k, m):
            c, e = Ipow(sp.ff(p, k) * sp.ff(q, m), p + q - k - m, n)
            return c * y**e
        G3 = I_FkAm(3, 0, 3)
        J1 = I_FkAm(1, 1, 1) + I_FkAm(2, 1, 2)
        h = I_FkAm(1, 1, 2)
        Ffun = y**p
        Afun = y**q
        # derivative operators: unprimed (0 -> t, i -> x_i), primed (0' -> tp, i' -> -x_i)
        def dU(f, idx):
            return sp.diff(f, t) if idx == 0 else sp.diff(f, xs[idx - 1])

        def dP(f, idx):
            return sp.diff(f, tp) if idx == 0 else -sp.diff(f, xs[idx - 1])
        idxs = [0, 1, 2]
        worst_ok, worst_bad = 0, 0
        # three-derivative identity with one unprimed, two primed  (B.121)
        for al, rh, si in itertools.product(idxs, idxs, idxs):
            lhs = Ffun * dU(dP(dP(Afun, si), rh), al)
            ya, yr, ys = dU(y, al), dP(y, rh), dP(y, si)
            yrs, yra, ysa = dP(dP(y, si), rh), dU(dP(y, rh), al), dU(dP(y, si), al)
            yars = dU(dP(dP(y, si), rh), al)
            rhs = dU(dP(dP(G3, si), rh), al) + yars * J1 + (ya * yrs + yr * ysa + ys * yra) * h
            bad = rhs + (yr * ysa + ys * yra) * h      # unnormalized symmetrization
            v1 = abs(brute.evaluate(lhs - rhs, sub)) / abs(brute.evaluate(lhs, sub))
            v2 = abs(brute.evaluate(lhs - bad, sub)) / abs(brute.evaluate(lhs, sub))
            worst_ok, worst_bad = max(worst_ok, v1), max(worst_bad, v2)
        print('D=%d (B.121), 27 index choices: max rel. residual = %s ; unnormalized-symmetrization variant: max rel. residual = %s (must be O(1))'
              % (Dval, mp.nstr(worst_ok, 5), mp.nstr(worst_bad, 5)))
        # three unprimed derivatives (used for (2A)): F d_a d_b d_c A
        worst = 0
        for al, be, ga in [(1, 0, 0), (2, 0, 0), (1, 1, 1), (0, 0, 0)]:
            lhs = Ffun * dU(dU(dU(Afun, ga), be), al)
            ys = [dU(y, al), dU(y, be), dU(y, ga)]
            y2 = dU(dU(y, be), al) * ys[2] + dU(dU(y, ga), al) * ys[1] + dU(dU(y, ga), be) * ys[0]
            rhs = dU(dU(dU(G3, ga), be), al) + dU(dU(dU(y, ga), be), al) * J1 + y2 * h
            worst = max(worst, abs(brute.evaluate(lhs - rhs, sub)) / abs(brute.evaluate(lhs, sub)))
        print('D=%d three unprimed derivatives (form used for (2A)):      max rel. residual = %s' % (Dval, mp.nstr(worst, 5)))
        # (B.124)
        r2 = sum(x**2 for x in xs)
        checks = [sp.diff(y, xs[0]) - 2 * H**2 * a * ap * xs[0],
                  -sp.diff(y, xs[1]) - (-2 * H**2 * a * ap * xs[1]),
                  sp.diff(y, xs[0], xs[0]) - 2 * H**2 * a * ap,
                  -sp.diff(y, xs[0], xs[0]) - (-2 * H**2 * a * ap),
                  sum(sp.diff(y, x, x) for x in xs) - 2 * H**2 * a * ap * (Dval - 1),
                  sp.diff(y, xs[0], xs[0], xs[1])]
        print('D=%d (B.124) residuals:' % Dval, [mp.nstr(abs(brute.evaluate(c, sub)), 3) for c in checks])
        # (B.85)/(B.89)/(B.86) two-derivative identities, F times A
        G2 = I_FkAm(2, 0, 2)
        g1 = I_FkAm(1, 1, 1)
        worst = 0
        for rho, sig in itertools.product(idxs, idxs):
            lhs = Ffun * dU(dP(Afun, sig), rho)
            rhs = dU(dP(G2, sig), rho) + dU(dP(y, sig), rho) * g1
            worst = max(worst, abs(brute.evaluate(lhs - rhs, sub)) / abs(brute.evaluate(lhs, sub)))
        lap = lambda f: sum(sp.diff(f, x, x) for x in xs)
        r86 = Ffun * lap(Afun) - (lap(G2) + 2 * (Dval - 1) * H**2 * a * ap * g1)
        print('D=%d (B.85) all 9 index pairs: %s ; (B.86): %s' %
              (Dval, mp.nstr(worst, 5), mp.nstr(abs(brute.evaluate(r86, sub)), 5)))
        # (B.127) with f = F'A''  (grad.grad' = -Lap on functions of Dx)
        fexp = sp.ff(p, 1) * sp.ff(q, 2) * y**(p + q - 3)
        I1 = I_FkAm(1, 1, 2)
        I2 = I_FkAm(2, 1, 2)
        lhs = a * ap * H**2 * r2 * fexp
        rhs = -R(Dval - 1, 2) * I1 + lap(I2) / (4 * a * ap * H**2)
        print('D=%d (B.127): rel. residual %s' % (Dval, mp.nstr(abs(brute.evaluate(lhs - rhs, sub) / brute.evaluate(lhs, sub)), 5)))


if __name__ == '__main__':
    main()
