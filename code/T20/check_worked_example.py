"""check_worked_example.py -- pointwise check of the worked example (B.122)-(B.129) and of the sign of (B.130).

Purpose
    The first term of (B.104), T1 = C1 d_i[d_i iDcf (Lap + Lap') iDA] (kappa~^2 stripped), is
    evaluated by brute force and compared with each printed intermediate form:
      (B.122) 8 (aa')^(D/2-1) ( d_i d_i[F Lap A] - d_i[F d_i Lap A] )
      (B.125) F d_i Lap' A = d_i Lap' I^3[FA'''] + (4(D-1) + 8) H^4 (aa')^2 Dx_i I[F'A'']
      (B.126) 8(aa')^(D/2-1) ( Lap^2 I^2[FA''] + 2(D-1)H^2aa' Lap I[F'A'] - Lap^2 I^3[FA''']
                               - 4(D-1)(D+1)H^4(aa')^2 I[F'A''] - 8(D+1)H^6(aa')^3|Dx|^2 F'A'' )
      (B.128) 8(aa')^(D/2-1) ( Lap^2 I^2[FA''] + 2(D-1)H^2aa' Lap I[F'A'] - Lap^2 I^3[FA''']
                               - 2(D+1) H^2 aa' Lap I^2[F'A''] )
      (B.129) -{ 16 eps1[(D+1) I^2[F'A''] - (D-1) I[F'A']] + 8 zeta[I^3[FA'''] - I^2[FA'']] }
    and with the table form C1 [eps1 f_eps1(1A) + zeta f_zeta(1A)] (printed rows), which gives
    the sign s in  -iM^2 = s kappa~^2 sum op f  (printed (B.130): s = -1).
Method: explicit coordinates, F = y^p, A = y^q (generic and p = 1 - D/2), D = 4, 5; 40 digits.
Expected: all forms agree with T1; s = +1 (so (B.130) as printed has the wrong overall sign).
Runtime: ~5 s.
"""
import sympy as sp
import mpmath as mp
import brute
import pslib
import printed_inputs as PI

mp.mp.dps = 40
R = sp.Rational


def main():
    H = R(13, 10)
    for Dval in [4, 5]:
        for p in [R(-13, 10), 1 - R(Dval, 2)]:
            q = R(7, 3)
            t, tp, xs, a, ap, y = brute.setup(Dval, H)
            sub, pt = brute.point(Dval, H, R(-7, 10), R(-3, 10), [R(3, 10), R(5, 11), R(2, 7), R(1, 3)][:Dval - 1])
            n = R(Dval, 2) - 1
            aa = a * ap
            F, A = y**p, y**q
            lap = lambda f: sum(sp.diff(f, x, x) for x in xs)

            def Ipw(n_, k, m):
                c, e = sp.ff(p, k) * sp.ff(q, m), p + q - k - m
                for _ in range(n_):
                    c, e = c / (e + 1), e + 1
                return c * y**e
            T, _ = brute.terms(Dval, H, p, q, R(1, 3))
            T1 = brute.evaluate(T['T1A'], sub)
            f122 = 8 * aa**n * (lap(F * lap(A)) - sum(sp.diff(F * sp.diff(lap(A), x), x) for x in xs))
            # (125), component i = 1 (Lap' = Lap)
            l125 = F * sp.diff(lap(A), xs[0])
            r125 = sp.diff(lap(Ipw(3, 0, 3)), xs[0]) + (4 * H**4 * aa**2 * xs[0] * (Dval - 1)
                                                         + 8 * H**4 * aa**2 * xs[0]) * Ipw(1, 1, 2)
            r2 = sum(x**2 for x in xs)
            f126 = 8 * aa**n * (lap(lap(Ipw(2, 0, 2))) + 2 * (Dval - 1) * H**2 * aa * lap(Ipw(1, 1, 1))
                                - lap(lap(Ipw(3, 0, 3))) - 4 * (Dval - 1) * (Dval + 1) * H**4 * aa**2 * Ipw(1, 1, 2)
                                - 8 * (Dval + 1) * H**6 * aa**3 * r2 * Ipw(0, 1, 2))
            f128 = 8 * aa**n * (lap(lap(Ipw(2, 0, 2))) + 2 * (Dval - 1) * H**2 * aa * lap(Ipw(1, 1, 1))
                                - lap(lap(Ipw(3, 0, 3))) - 2 * (Dval + 1) * H**2 * aa * lap(Ipw(2, 1, 2)))
            S129 = pslib.op_sum(PI.PRINTED_TARGETS['B129'], p, {'A': q}, pt, Dval, {'eps1': 1, 'zeta': 1})
            rows1A = {op: PI.P[(op, '1A')] for op in ('eps1', 'zeta')}
            Stab = pslib.op_sum(rows1A, p, {'A': q}, pt, Dval, PI.HEAD['1A'])
            ev = lambda e: brute.evaluate(e, sub)
            print('D=%d p=%s  T1 = %s' % (Dval, p, mp.nstr(T1, 20)))
            print('   (122)/T1 = %s' % mp.nstr(ev(f122) / T1, 20))
            print('   (125) lhs/rhs = %s' % mp.nstr(ev(l125) / ev(r125), 20))
            print('   (126)/T1 = %s' % mp.nstr(ev(f126) / T1, 20))
            print('   (128)/T1 = %s' % mp.nstr(ev(f128) / T1, 20))
            print('   (129)/T1 = %s' % mp.nstr(S129 / T1, 20))
            print('   T1 / (C1 [eps1 f(1A) + zeta f(1A)])_printed rows = s = %s' % mp.nstr(T1 / Stab, 20))


if __name__ == '__main__':
    main()
