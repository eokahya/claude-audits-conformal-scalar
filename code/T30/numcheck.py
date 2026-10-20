"""numcheck.py -- T30: exact 1/a expansions of S_K[f] versus direct quadrature at a = 50 and a = 400.

Purpose
    Independent numerical test (adapted from the prior audit's numcheck.py) of the exact expansions of
        S_K[f] = -(i H^4/16 pi^2) int d^4x' a'^K { f(y++/4) - f(y+-/4) },  K = 1..4,  all four f,
    produced by skint.S (generating-function route) and by the identity route (derived.tables_identity).
Method
    Direct mpmath quadrature (30 digits) in the original variables a' (d eta' = da'/a'^2, Deta = 1/a' - 1/a,
    X0 = a a' Deta^2/4, H = 1), from the light-cone formulas of the notes:
        ln x   : (1/6) int_1^a da' a'^(K-2) Deta^3
        ln^2 x : int_1^a da' a'^(K-2) Deta^3 int_0^1 dz z^2 [ln X0 + ln(1-z^2)]      (z-integral numerical)
        1/x    : -(1/a) int_1^a da' a'^(K-3) Deta                                    (delta-function on the cone)
        ln x/x : int_1^a da' a'^(K-2) Deta^3 X0^-1 [ (1 - ln 2)/2 - ln(X0)/4 ]       (lam-derivative at -1)
    versus the expansions through a^-8 evaluated at the same a.
Expected result
    |expansion - quadrature| < 1e-12 at a = 50 and < 1e-18 at a = 400 (truncation error ~ a^-9 ln^2 a).
Runtime: ~30 s.
"""
import mpmath as mp
import sympy as sp
import skint
from skint import a, La
import derived

mp.mp.dps = 30
FUNCS = derived.FUNCS


def direct(K, f, A):
    A = mp.mpf(A)

    def inner(ap):
        de = 1/ap - 1/A
        X0 = A*ap*de**2/4
        if f == 'lnx':
            v = de**3/6
        elif f == 'ln2x':
            v = de**3*mp.quad(lambda z: z**2*(mp.log(X0) + mp.log(1 - z**2)), [0, 1])
        elif f == '1/x':
            return -ap**(K - 3)*de/A
        else:
            v = de**3/X0*((1 - mp.log(2))/2 - mp.log(X0)/4)
        return ap**(K - 2)*v
    return mp.quad(inner, [1, mp.sqrt(A), A/2, A])


if __name__ == '__main__':
    order = 8
    gen = derived.tables_generating((1, 2, 3, 4), order, 1)
    idr = derived.tables_identity((1, 2, 3, 4), order, 1, 2)
    worst = {50: 0, 400: 0}
    for K in (1, 2, 3, 4):
        for f in FUNCS:
            for A in (50, 400):
                ex = sp.N(gen[K][f].subs({La: sp.log(A), a: A}), 30)
                q = direct(K, f, A)
                line = (f'K={K} {f:6s} a={A:4d}: expansion = {mp.nstr(mp.mpf(str(ex)), 16):>24s}  '
                        f'quadrature = {mp.nstr(q, 16):>24s}  diff = {mp.nstr(mp.mpf(str(ex)) - q, 3)}')
                worst[A] = max(worst[A], abs(mp.mpf(str(ex)) - q))
                if f in idr[K]:
                    ei = sp.N(idr[K][f].subs({La: sp.log(A), a: A}), 30)
                    line += f'   (identity route diff = {mp.nstr(mp.mpf(str(ei)) - q, 3)})'
                print(line)
    print('max |diff|:', {kk: mp.nstr(v, 3) for kk, v in worst.items()})
