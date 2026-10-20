"""check_appC.py -- T30: Appendix C of Paper C, (C1)-(C3), step by step; plus the ln(a') weight remark.

Purpose
    (C1): f = 1/x, K = 3.  Recompute the prefactors of Steps 4-5 (8 pi^2 i), Step 6 (8 pi^2 i/(3H^4),
          integrand a'^1 (1/a'-1/a)^3) and Step 7 (result 16 pi^2 i/H^4 [-ln a/a + 1/a + O(1/a^2)]) from
          derived.assemble (inputs (12), (15)-(16), (20) only) and compare with the printed values.
    (C2): f = ln x/x, K = 3, via (46): compare with printed 16 pi^2 i/H^4 [-ln^2 a/(2a) + 2 ln a/a - 3/a + pi^2/(3a)].
    (C3): zeta(2) = pi^2/6 and the place where it enters: int_0^1 ln(1-s)/s ds = -zeta(2) (constant C_{-1}).
    Extra (not a printed target): the weight a'^3 ln a' needed by the non-Laplacian row
          (aa')^3 H^4 x [-ln(aa') 30/x] of Table II is not among Tables IV-VII; we evaluate
          T_3[1/x] = -(iH^4/16pi^2) int d^4x' a'^3 ln(a') Delta(1/x) exactly.
Expected result
    all 'printed - derived' = 0; C_{-1} + zeta(2) = 0.
Runtime: ~2 s.
"""
import sympy as sp
import skint
from skint import a, La
import derived
import printed_inputs as P

H = derived.H

if __name__ == '__main__':
    st = derived.assemble({'order': 3})['C1_steps']
    pr = P.PRINTED_APPC
    print('(C1) Step 4-5 prefactor: derived', st['step45_pref'], '| printed', pr['C1_step45_pref'],
          '| diff', sp.simplify(st['step45_pref'] - pr['C1_step45_pref']))
    print('(C1) Step 6 prefactor  : derived', st['step6_pref'], '| printed', pr['C1_step6_pref'],
          '| diff', sp.simplify(st['step6_pref'] - pr['C1_step6_pref']))
    print("(C1) Step 6 power of a': derived", st['step6_power'], '| printed', pr['C1_step6_integrand_power'])
    print('(C1) Step 6 integral I3 = int_1^a da\' a\'(1/a\'-1/a)^3 =', st['I3'])
    c1 = skint.truncate(st['C1_full']*H**4, 1)/H**4
    print('(C1) Step 7 result     : derived', c1, '| printed', pr['C1_result'],
          '| diff', sp.simplify(c1 - pr['C1_result']))
    print('     next order (dropped):', sp.expand(st['C1_full'] - c1))
    print('     cross-check with S_3[1/x]/S_header:', sp.simplify(st['C1_full'] - st['C1_from_S3']))
    c2 = skint.truncate(st['C2_from_S3']*H**4, 1)/H**4
    print('(C2) result            : derived', sp.expand(c2), '| printed', sp.expand(pr['C2_result']),
          '| diff', sp.simplify(c2 - pr['C2_result']))
    n = sp.Symbol('n', positive=True, integer=True)
    z2 = sp.summation(1/n**2, (n, 1, sp.oo))
    s = sp.Symbol('s', positive=True)
    Cm1 = sp.integrate(sp.log(1 - s)/s, (s, 0, 1))
    print('(C3) sum 1/n^2 =', z2, ';  int_0^1 ln(1-s)/s ds =', Cm1, ';  sum =', sp.simplify(Cm1 + z2))
    print('     skint constant C_{-1} =', skint.Cconst(-1))

    # extra: weight a'^3 ln a'  (light-cone formula of 1/x: -(1/a) int da' a'^(K-3) ln(a') Deta)
    ap = sp.Symbol('ap', positive=True)
    T3 = sp.integrate(-(1/a)*ap**0*sp.log(ap)*(1/ap - 1/a), (ap, 1, a))
    T3 = sp.expand(sp.expand_log(sp.simplify(T3), force=True).subs(sp.log(a), La))
    S3 = skint.S(3, '1/x', order=4)
    print("Extra: T_3[1/x] (weight a'^3 ln a') =", T3)
    print("       ln(aa') weight: ln a * S_3[1/x] + T_3[1/x] =", sp.expand(La*S3 + T3))
    print("       times a^(4-K) = a:", skint.truncate(sp.expand(a*(La*S3 + T3)), 0), '+ O(1/a)')
