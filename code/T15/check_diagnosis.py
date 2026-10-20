"""check_diagnosis.py -- where the printed (B.70) departs from the exact third term (T15).

Purpose
    Diagnostic only.  At D = 4, with G = (aa') F(y), the exact nonlocal part of the third
    logarithm term T3 = -kappa^2 d_i d'_0[k L d_i d'_0 G] can be written as
        T3_nl = -kappa^2 k { (1 + 2L) [P3 + Q3] + L (aa') Lap d'_0^2 F |_naive }
    with P3 = H^2 (aa') a'^2 Lap F, Q3 = H (aa') a' d'_0 Lap F.  The printed (B.70) is
        +kappa^2 k (1 - 2L) [P3 + Q3] = -kappa^2 k (-1 + 2L) [P3 + Q3],
    i.e. it is what one gets by (i) dropping the non-delta part of d'_0^2 F and (ii) reversing
    the sign of the term in which d'_0 acts on ln(aa').  This script verifies the exact
    decomposition at three spacelike points and evaluates the two separate defects.

Method   sympy, explicit coordinates, 30 digits, kappa = 1, H = 7/10 (as check_pointwise.py).
Expected result   rel(decomposition) = 0; both defects nonzero.
Runtime  ~5 s.
"""
import sympy as sp
from check_pointwise import setup, ops, brute, num, rel, PTS, H, eta, etap

S = setup(4)
d0, d0p, lap, _ = ops(S)
a, ap, F, k, L = S['a'], S['ap'], S['F'], S['k'], S['L']
P3 = H**2 * a * ap * ap**2 * lap(F)
Q3 = H * a * ap * ap * d0p(lap(F))
naive = L * a * ap * lap(d0p(d0p(F)))
T3 = brute(S)['T3']
dec = -k * ((1 + 2 * L) * (P3 + Q3) + naive)
printed = k * (1 - 2 * L) * (P3 + Q3)
for ip, pt in enumerate(PTS):
    b = num(T3, pt, S)
    print(f'point {ip}: T3 brute={sp.N(b, 14)}  rel(decomposition)={rel(b, num(dec, pt, S)):.1e}  '
          f'defect(i) dropped naive term={sp.N(num(-k * naive, pt, S), 8)}  '
          f'defect(ii) sign of d\'_0 L term={sp.N(num(-2 * k * (P3 + Q3), pt, S), 8)}  '
          f'check: brute - printed - (i) - (ii) = {sp.N(b - num(printed, pt, S) - num(-k * naive, pt, S) - num(-2 * k * (P3 + Q3), pt, S), 5)}')
