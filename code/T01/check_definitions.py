"""check_definitions.py -- T01 code check (5): diagram definitions, definition sign, frame map.

Purpose
    Test, in a finite-dimensional ("lattice") model with exact rational data,
    that the diagram definitions
        A (13) = B (13):  -iM^2_3pt(x;x') = < i dS/dphi(x) i dS/dphi(x') >_0,
        A (14) = B (13):  -iM^2_4pt(x;x') = < i d^2S/dphi(x) dphi(x') >_0,
    are exactly the O(g^2) + O(lambda) part of
        -iM^2(x;x') = delta^2 (i Gamma_1)/delta phi(x) delta phi(x'),
    i.e. of the kernel defined by Gamma = S - (1/2) int int phi M^2 phi
    (the definition sign of A (2), B (1), C (9) and KW07 (I.168)); and that
    under a field rescaling phi = Lambda phi~ (Lambda a c-number function) the
    kernels obey M~^2(x;x') = Lambda(x) Lambda(x') M^2(x;x') with the same
    coordinate measure in both frames (derived item (d) of T01, with
    Lambda = a^{1-D/2}).

Model
    Sites i = 1..n with cell volume eps (int d^Dx -> eps sum_i,
    delta/delta phi(x_i) -> eps^{-1} d/d phi_i), "graviton" components h_a:
        S = eps [ -(1/2) phi.K.phi - (1/2) h.Q.h + g sum_a h_a phi.V_a.phi
                  + lambda sum_{ab} h_a h_b phi.W_ab.phi ],
    K, Q symmetric, V_a and W_ab arbitrary (not symmetric) rational matrices.
    Free expectation values in exp(iS_0): <phi phi^T>_0 = (i eps K)^{-1},
    <h h^T>_0 = (i eps Q)^{-1}.

Method
    (1) One loop from the Hessian (independent of any diagram rule):
        exp(i Gamma) = int exp(iS)  ->  i Gamma_1 = -(1/2) ln det(-i Hess S),
        Hess S at background (phi, h = 0); second phi-derivative at phi = 0,
        expanded to O(g^2) and O(lambda).
    (2) The diagram formulas (13), (14) with Wick contractions.
    (3) Frame map: repeat (1) for S~[phi~, h] = S[Lambda phi~, h] and compare
        M~^2 with Lambda M^2 Lambda (entrywise).
    (4) Effective equation: Gamma = S_0 - (eps^2/2) sum phi_i M^2_ij phi_j gives
        eps^{-1} dGamma/dphi_i = eps^{-1} dS_0/dphi_i - eps sum_j M^2_ij phi_j,
        the discrete form of delta S_0/delta phi(x) - int d^Dx' M^2(x;x') phi(x').

Expected result
    (1) = (2) exactly (the 3-point part at O(g^2), the 4-point part at O(lambda));
    (3) M~^2 = Lambda M^2 Lambda exactly; a covariant-measure variant (extra
    factors) fails.

Runtime
    About 1-2 s.

Run
    python3 check_definitions.py
"""
import random
import time

import sympy as sp

R = sp.Rational
t0 = time.time()
rng = random.Random(2024)


def rr(a=7, b=5):
    return R(rng.randint(-a, a), rng.randint(1, b))


def rmat(n, m, sym=False):
    M = sp.zeros(n, m)
    for i in range(n):
        for j in range(m):
            if sym and j < i:
                M[i, j] = M[j, i]
            else:
                M[i, j] = rr()
    return M


n, m = 3, 2
eps = R(1, 3)
g, lam, t = sp.symbols('g lambda t')
phi = sp.Matrix(sp.symbols(f'phi0:{n}'))
hq = sp.Matrix(sp.symbols(f'h0:{m}'))

K = rmat(n, n, sym=True) + 6 * sp.eye(n)
Q = rmat(m, m, sym=True) + 6 * sp.eye(m)
V = [rmat(n, n) for _ in range(m)]
W = [[rmat(n, n) for _ in range(m)] for _ in range(m)]


def action(ph, Kmat, Vlist, Wlist):
    S0 = -R(1, 2) * (ph.T * Kmat * ph)[0, 0] - R(1, 2) * (hq.T * Q * hq)[0, 0]
    S3 = sum(hq[a] * (ph.T * Vlist[a] * ph)[0, 0] for a in range(m))
    S4 = sum(hq[a] * hq[b] * (ph.T * Wlist[a][b] * ph)[0, 0] for a in range(m) for b in range(m))
    return eps * S0, eps * S3, eps * S4


def kernel_from_hessian(ph, Kmat, Vlist, Wlist):
    """-iM^2_ij = eps^{-2} d^2(i Gamma_1)/dphi_i dphi_j at phi = 0, to O(g^2) + O(lambda)."""
    S0, S3, S4 = action(ph, Kmat, Vlist, Wlist)
    S = S0 + g * S3 + lam * S4
    fields = list(ph) + list(hq)
    Hs = sp.hessian(S, fields).subs({x: 0 for x in hq})       # background h = 0, phi kept
    det = sp.expand(Hs.det())                                  # i Gamma_1 = -(1/2) ln det(-i H) + const
    zero = {x: 0 for x in ph}
    d0 = det.subs(zero)
    out = sp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            dij = sp.diff(det, ph[i], ph[j]).subs(zero)
            di = sp.diff(det, ph[i]).subs(zero); dj = sp.diff(det, ph[j]).subs(zero)
            val = -R(1, 2) * (dij / d0 - di * dj / d0 ** 2)
            val = val.subs({g: t * g, lam: t ** 2 * lam})
            ser = sp.series(val, t, 0, 3).removeO()
            out[i, j] = sp.expand(ser.subs(t, 1)) / eps ** 2
    return out


def kernel_from_diagrams(ph, Kmat, Vlist, Wlist):
    S0, S3, S4 = action(ph, Kmat, Vlist, Wlist)
    Pphi = (sp.I * eps * Kmat).inv()            # <phi phi^T>_0
    Ph = (sp.I * eps * Q).inv()                 # <h h^T>_0
    out = sp.zeros(n, n)
    # 4-point: < i d^2 S_4/dphi_i dphi_j >_0  (one h-h contraction)
    for i in range(n):
        for j in range(n):
            d2 = sp.Poly(sp.expand(sp.diff(lam * S4, ph[i], ph[j])), *hq)
            val = 0
            for mon, cf in d2.terms():                 # each monomial h_a h_b (a <= b) appears once
                idx = [a for a in range(m) for _ in range(mon[a])]
                assert len(idx) == 2
                val += cf * Ph[idx[0], idx[1]]
            out[i, j] += sp.I * val / eps ** 2
    # 3-point: < i dS_3/dphi_i  i dS_3/dphi_j >_0  (one phi-phi and one h-h contraction)
    E = [[sp.expand(sp.diff(g * S3, ph[i])).coeff(hq[a]) for a in range(m)] for i in range(n)]   # linear in phi
    for i in range(n):
        for j in range(n):
            val = 0
            for a in range(m):
                for b in range(m):
                    ci = sp.Matrix([sp.diff(E[i][a], ph[k]) for k in range(n)])
                    cj = sp.Matrix([sp.diff(E[j][b], ph[k]) for k in range(n)])
                    val += (ci.T * Pphi * cj)[0, 0] * Ph[a, b]
            out[i, j] += sp.I * sp.I * val / eps ** 2
    return out.applyfunc(sp.expand)


print('== (1)-(2) one-loop kernel from the Hessian versus the diagram definitions (13), (14) ==')
Mh = kernel_from_hessian(phi, K, V, W)
Md = kernel_from_diagrams(phi, K, V, W)
diff = (Mh - Md).applyfunc(sp.simplify)
print('  -iM^2 (Hessian) - [-iM^2_3pt - iM^2_4pt] (diagrams) == 0 :', all(e == 0 for e in diff))
print('  sample entry (0,1): Hessian =', Mh[0, 1])
print('                      diagrams =', Md[0, 1])
# separate orders
print('  O(g^2) part equal:', all(sp.expand(e.coeff(g, 2) - f.coeff(g, 2)) == 0 for e, f in zip(Mh, Md)),
      '; O(lambda) part equal:', all(sp.expand(e.coeff(lam, 1) - f.coeff(lam, 1)) == 0 for e, f in zip(Mh, Md)))
# sign convention check: with the opposite convention (+ i M^2 = ...) the two would differ by a sign
print('  opposite sign convention would require Hessian = -diagrams:', all(sp.simplify(e + f) == 0 for e, f in zip(Mh, Md)))
print(f'  [{time.time() - t0:.1f} s]')

print('== (3) frame map: phi = Lambda phi~ ==')
Lam = sp.diag(*[R(rng.randint(1, 9), rng.randint(1, 4)) for _ in range(n)])
phit = sp.Matrix(sp.symbols(f'phit0:{n}'))
# rescaled action S~[phi~, h] = S[Lambda phi~, h]: K~ = Lambda K Lambda, V~ = Lambda V Lambda, W~ = Lambda W Lambda
Kt = Lam * K * Lam
Vt = [Lam * Va * Lam for Va in V]
Wt = [[Lam * W[a][b] * Lam for b in range(m)] for a in range(m)]
Mt = kernel_from_hessian(phit, Kt, Vt, Wt)          # -i M~^2 from the phi~-frame Hessian
Mphys = Mh                                          # -i M^2 from the phi-frame Hessian
ok = all(sp.simplify(Mt[i, j] - Lam[i, i] * Lam[j, j] * Mphys[i, j]) == 0 for i in range(n) for j in range(n))
print('  M~^2(x_i;x_j) == Lambda_i Lambda_j M^2(x_i;x_j)   (same cell volume eps in both frames):', ok)
# a "covariant measure" variant: kernels normalized with weights w_i (e.g. sqrt(-g) = a^D) would need extra factors
wts = [R(rng.randint(2, 9), 1) for _ in range(n)]
ok_cov = all(sp.simplify(Mt[i, j] / (wts[i] * wts[j]) - Lam[i, i] * Lam[j, j] * Mphys[i, j]) == 0
             for i in range(n) for j in range(n))
print('  same relation if the phi~-frame kernel is divided by site weights w_i w_j (wrong measure):', ok_cov)
print(f'  [{time.time() - t0:.1f} s]')

print('== (4) effective equation from Gamma = S_0 - (eps^2/2) phi.M^2.phi ==')
M2 = sp.Matrix(n, n, lambda i, j: sp.Symbol(f'M{min(i, j)}{max(i, j)}'))     # symmetric kernel M^2(x_i;x_j)
S0 = -R(1, 2) * eps * (phi.T * K * phi)[0, 0]
Gam = S0 - R(1, 2) * eps ** 2 * (phi.T * M2 * phi)[0, 0]
lhs = [sp.expand(sp.diff(Gam, phi[i]) / eps) for i in range(n)]
rhs = [sp.expand(sp.diff(S0, phi[i]) / eps - eps * sum(M2[i, j] * phi[j] for j in range(n))) for i in range(n)]
print('  eps^{-1} dGamma/dphi_i == eps^{-1} dS_0/dphi_i - eps sum_j M^2_ij phi_j :',
      all(sp.expand(a - b) == 0 for a, b in zip(lhs, rhs)))
print('  -iM^2 == delta^2(i Gamma_1)/delta phi delta phi for this Gamma:',
      all(sp.expand(-sp.I * M2[i, j] - sp.I * sp.diff(Gam - S0, phi[i], phi[j]) / eps ** 2) == 0
          for i in range(n) for j in range(n)))
print(f'total runtime {time.time() - t0:.1f} s')
