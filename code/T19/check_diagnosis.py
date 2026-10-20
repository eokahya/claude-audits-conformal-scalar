"""check_diagnosis.py -- which defects of the printed (B.110)/(B.111) produce the printed (B.112) (T19).

Purpose
    Pointwise (D = 4) comparison of the brute-force 5th-term log part
        T5 = kappa~^2 C4 d_0[d_0 G d'_0^2 k L] = 12 k H^2 a'^2 d_0^2 [(aa') F]      (x != x')
    with variants of the printed last line of (B.110)  [units kappa~^2 k, 3H^2/(2pi^2) = 12k]:
        V0  printed:            12[2H^4(aa')^3 F + 2(aa')^2 H^3 a  d_0 F + (aa') H^2 a^2 F]
        V1  a -> a' (2nd term): 12[2H^4(aa')^3 F + 2(aa')^2 H^3 a' d_0 F + (aa') H^2 a^2 F]
        V2  d_0^2 restored, a'^2 in the 3rd term, 2nd term as printed
        V3  both corrected:     12[2H^4(aa')^3 F + 2(aa')^2 H^3 a' d_0 F + (aa') H^2 a'^2 d_0^2 F]   (= derived)
    and the reconstruction of the printed (B.112):
        R = (B.109) + 12[4H^4(aa')^3 F + 2H^3(aa')^2 (a d_0 + a' d'_0) F]
          = printed (110) + (111) with the third terms dropped (and a, a' placed as printed),
    which must coincide pointwise with the printed (112) (it does so identically after (74)).

Method
    explicit coordinates, 30 digits, two spacelike points, H = 7/10 (as check_pointwise.py).

Expected result
    V0, V1, V2: O(1) relative differences; V3: ~1e-30; R vs printed (112): ~1e-30;
    R vs brute-force total: O(1).

Runtime  ~3 s.
"""
import sympy as sp
import check_pointwise as CP

S = CP.setup(4)
eta, etap, H = CP.eta, CP.etap, CP.H
a, ap, y, F, G, k = S['a'], S['ap'], S['y'], S['F'], S['G'], S['k']
xs = S['xs']
d0 = lambda f: sp.diff(f, eta)
d0p = lambda f: sp.diff(f, etap)
lap = lambda f: sum(sp.diff(f, xi, 2) for xi in xs)
BR = CP.brute(S)
c = H**2 / (4 * sp.pi**2)
IF = c * sp.log(y)
yFp = y * sp.diff(F, eta) / sp.diff(y, eta)

V = {'V0 printed': 12 * k * (2 * H**4 * (a * ap)**3 * F + 2 * (a * ap)**2 * H**3 * a * d0(F) + a * ap * H**2 * a**2 * F),
     'V1 a->a\' in 2nd term': 12 * k * (2 * H**4 * (a * ap)**3 * F + 2 * (a * ap)**2 * H**3 * ap * d0(F) + a * ap * H**2 * a**2 * F),
     'V2 3rd term corrected only': 12 * k * (2 * H**4 * (a * ap)**3 * F + 2 * (a * ap)**2 * H**3 * a * d0(F)
                                             + a * ap * H**2 * ap**2 * d0(d0(F))),
     'V3 both corrected': 12 * k * (2 * H**4 * (a * ap)**3 * F + 2 * (a * ap)**2 * H**3 * ap * d0(F)
                                    + a * ap * H**2 * ap**2 * d0(d0(F)))}
P109 = -4 * k * a * ap * (a**2 + ap**2) * H**2 * lap(F)
R = P109 + 12 * k * (4 * H**4 * (a * ap)**3 * F + 2 * H**3 * (a * ap)**2 * (a * d0(F) + ap * d0p(F)))
P112 = k * (24 * H**4 * (a * ap)**3 * (5 * F + 2 * yFp) + 24 * H**4 * (a * ap)**2 * (a**2 + ap**2) * yFp
            - 12 * H**2 * (a * ap)**2 * lap(IF) - 4 * H**2 * a * ap * (a**2 + ap**2) * lap(F))
for ip, pt in enumerate(CP.PTS[:2]):
    b5 = CP.num(BR['T5'], pt, S)
    print(f' point {ip}: brute T5 = {sp.N(b5, 14)}')
    for name, ex in V.items():
        print(f'   {name:28s}: rel = {CP.rel(b5, CP.num(ex, pt, S)):.1e}')
    tot = CP.num(BR['T2'] + BR['T5'] + BR['T6'], pt, S)
    r = CP.num(R, pt, S)
    print(f'   R vs printed (112): rel = {CP.rel(r, CP.num(P112, pt, S)):.1e};   R vs brute total: rel = {CP.rel(r, tot):.1e}')
