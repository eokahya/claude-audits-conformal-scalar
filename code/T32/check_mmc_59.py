"""check_mmc_59.py -- T32: C (59) versus the prior corrected KW08 result E1 (MMC scalar).

Purpose
    C (59) states u_MMC ~ (1/sqrt(2k)) {H/k + O(G^2 H^4)}.  The prior audit of KW07/KW08
    (claude-audits-quantum-gravity, item E1 = ch09 eq. (ch09-final)) found, with the corrected
    self-mass and without the simplification (II.44),
        Phi = u + kappa^2 Phi_1 -> u(0,k) {1 + kappa^2 H^2/(16 pi^2) [C~ + O(ln a/a^2)]},
    with C~ a constant (field-strength renormalization, not fixed by the late-time analysis).

Method (sympy)
    1. Late-time limit of the MMC tree mode u = H (1 + i k eta) e^{-i k eta}/sqrt(2k^3).
    2. Insert kappa^2 = 16 pi G into E1 and expand to first order in G.
    3. Contrast with the CC case: ratio (one loop)/(tree) for u_CC of (58)-type versus u_MMC.

Expected result
    u(0,k) = (1/sqrt(2k)) H/k  (leading term of (59) confirmed);
    one-loop term of u_MMC = (1/sqrt(2k)) (H/k) (G H^2/pi) C~ : order G H^2, constant in time;
    (59)'s remainder O(G^2 H^4) omits this non-secular O(G H^2) constant.
    CC: (one loop)/(tree) = G H^2 a (c1 ln a + c0) grows without bound; MMC: constant.  Runtime < 2 s.
"""
import sympy as sp

H, k, G, Ct, kap2 = sp.symbols('H k G Ctilde kappa2', positive=True)
eta = sp.Symbol('eta', negative=True)
a = sp.Symbol('a', positive=True)

u_mmc = H/sp.sqrt(2*k**3)*(1 + sp.I*k*eta)*sp.exp(-sp.I*k*eta)
u0 = sp.limit(u_mmc, eta, 0)
print('1. u_MMC(eta -> 0) =', sp.simplify(u0), ';  equals (1/sqrt(2k)) H/k :', sp.simplify(u0 - H/k/sp.sqrt(2*k)) == 0)

E1 = u0*(1 + kap2*H**2/(16*sp.pi**2)*Ct)
E1G = sp.expand(E1.subs(kap2, 16*sp.pi*G))
one_loop = sp.simplify(E1G.coeff(G, 1)*G)
print('2. E1 with kappa^2 = 16 pi G:  u_MMC -> ', sp.simplify(E1G), ';  one-loop term =', one_loop,
      ';  order in G:', sp.degree(sp.expand(one_loop), G))

c1, c0 = sp.symbols('c1 c0', real=True)
L = sp.log(a)
ratio_cc = sp.simplify(G*H**2*(c1*L + c0)/(1/a))
ratio_mmc = sp.simplify(one_loop/u0)
print('3. (one loop)/(tree):  CC (58)-type:', ratio_cc, '  -> grows like a ln a;   MMC (E1):', ratio_mmc,
      '  -> constant')
