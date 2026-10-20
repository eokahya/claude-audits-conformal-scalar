"""check_G07_vertices.py -- G07 part E3: the Weyl-mode and pure-gauge couplings, derived from the invariances and
compared with the printed cubic vertices and their variations.

Purpose
    Derive, within G07, the couplings that the Ward identities of check_G07_formal.py / check_G07_pointwise.py use:
      (a) Weyl mode h_{mn} = sigma eta_{mn}: the exact Weyl identity
              L(phi~, (1+kappa sigma) eta) = L_flat(chi) + d_m V^m,   chi = (1+kappa sigma)^{(D-2)/4} phi~,
              V^m = (D-2)/4 * chi^2 d^m ln Omega,  Omega^2 = 1 + kappa sigma,
          with L = -(1/2) sqrt(-g) g^{mn} d phi~ d phi~ - (D-2)/(8(D-1)) phi~^2 sqrt(-g) R;  hence
              cubic:   c sigma phi~ d^2 phi~ (+ total derivative),  c = (D-2) kappa/4,
              quartic: the O(kappa^2) part of L_flat(chi)  (used by check_G07_fourpoint.py);
      (b) pure gauge h_{mn} = d_m xi_n + d_n xi_m: the cubic vertex is -kappa xi.d phi~ d^2 phi~ (+ total derivative),
          the linearized statement of diffeomorphism invariance with delta phi~ = kappa xi.d phi~ (R1 vanishes).
    Then compare with the printed vertices A (22) = B (19) (conformal, coupling kappa~), A (28) = B (21) (kinetic,
    coupling kappa), and with the printed variations A (24)-(25) = B (24)-(25) and B (26)-(27) (kappa~ printed).

Equations checked
    A (8) specialised to g~ = Omega^2 eta (closed-form curvature checked against a direct Christoffel computation),
    A (22) = B (19), A (28) = B (21), A (24)-(25), B (26)-(27), A (15) and B (14) at h = sigma eta.

Method
    * Symbolic D: jet symbols s = sigma, S1 = (d sigma)^2, S2 = d^2 sigma, f = phi~, F1 = (d phi~)^2, F2 = d^2 phi~,
      X = d sigma . d phi~; exact in kappa (no expansion) for the Weyl identity; reduction of cubic monomials modulo the
      single total-derivative relation  f^2 S2 ~ 2 s f F2 + 2 s F1.
    * Explicit D = 3, 4, 5, 6 with arbitrary functions sigma(x), xi_m(x), phi~(x): sympy's Euler-Lagrange operator
      (a density is a total divergence iff all its Euler-Lagrange expressions vanish identically).
    * Direct Christoffel computation of sqrt(-g) R for g = exp(2w) eta at D = 3, 4 (arbitrary w).
Expected result
    All identities hold; c = (D-2) kappa/4.  The kinetic vertex must carry kappa: with the coupling kappa~ of
    B (26)-(27) a term (D-2)(7D-6) kappa/(32(D-1)) sigma (d phi~)^2 is left over, which is neither a total derivative
    nor proportional to the field equation, so the Weyl identity fails at the vertex level for every D > 2.
Runtime
    About 10 seconds.
"""
import time
import sympy as sp
from sympy.calculus.euler import euler_equations

t0 = time.time()
D, kap = sp.symbols('D kappa', positive=True)
R = sp.Rational

# ============================================================================ (a1) closed-form curvature check
print('== (a1) sqrt(-g) R for g = exp(2w) eta: closed form vs direct Christoffel computation ==')


def ricci_scalar_density(g, X, sqrtg):
    n = len(X)
    gi = g.inv()
    Gam = [[[sum(gi[r, s] * (sp.diff(g[s, m], X[nn]) + sp.diff(g[s, nn], X[m]) - sp.diff(g[m, nn], X[s]))
                 for s in range(n)) / 2 for nn in range(n)] for m in range(n)] for r in range(n)]
    Rs = 0
    for m in range(n):
        for nn in range(n):
            Ric = sum(sp.diff(Gam[r][m][nn], X[r]) for r in range(n)) - sum(sp.diff(Gam[r][r][m], X[nn]) for r in range(n))
            Ric += sum(Gam[r][r][l] * Gam[l][m][nn] for r in range(n) for l in range(n))
            Ric -= sum(Gam[r][nn][l] * Gam[l][r][m] for r in range(n) for l in range(n))
            Rs += gi[m, nn] * Ric
    return sqrtg * Rs


for n in (3, 4):
    X = sp.symbols('x0:%d' % n)
    w = sp.Function('w')(*X)
    eta = sp.diag(*([-1] + [1] * (n - 1)))
    g = sp.exp(2 * w) * eta
    direct = ricci_scalar_density(g, X, sp.exp(n * w))        # sqrt(-det g) = exp(n w) for real w
    box = lambda F: sum(eta[m, m] * sp.diff(F, X[m], 2) for m in range(n))
    dsq = lambda F: sum(eta[m, m] * sp.diff(F, X[m])**2 for m in range(n))
    closed = -sp.exp((n - 2) * w) * (2 * (n - 1) * box(w) + (n - 1) * (n - 2) * dsq(w))
    print('  D=%d: direct - closed form = %s' % (n, sp.simplify(sp.expand(direct - closed))))

# ============================================================================ (a2) exact Weyl identity, symbolic D
print('\n== (a2) exact Weyl identity at symbolic D, all orders in kappa (jet symbols) ==')
s, S1, S2, f, F1, F2, Xs = sp.symbols('s S1 S2 f F1 F2 X')
Om2 = 1 + kap * s
xi_c = (D - 2) / (8 * (D - 1))           # coefficient of phi^2 sqrt(-g) R: -(D-2)/(8(D-1)) = -xi/2
# omega = (1/2) ln(1 + kappa s): (d omega)^2 and d^2 omega in jet symbols
dw2 = kap**2 * S1 / (4 * Om2**2)
d2w = kap * S2 / (2 * Om2) - kap**2 * S1 / (2 * Om2**2)
sqrtgR = -Om2**((D - 2) / 2) * (2 * (D - 1) * d2w + (D - 1) * (D - 2) * dw2)
L_full = -R(1, 2) * Om2**((D - 2) / 2) * F1 - xi_c * f**2 * sqrtgR
# chi = Om2^{(D-2)/4} f : (d chi)^2
p = (D - 2) / 4
dchi2 = (p * kap)**2 * Om2**(2 * p - 2) * S1 * f**2 + 2 * p * kap * Om2**(2 * p - 1) * f * Xs + Om2**(2 * p) * F1
L_flat = -R(1, 2) * dchi2
# d_m V^m, V^m = (D-2)/4 chi^2 d^m ln Omega = (D-2)/8 kappa Om2^{(D-4)/2} f^2 d^m s
q = (D - 4) / 2
divV = (D - 2) * kap / 8 * (q * kap * Om2**(q - 1) * S1 * f**2 + Om2**q * (2 * f * Xs + f**2 * S2))
# exact check: Omega^2 = 1 + kappa s enters only through its powers once the derivatives are taken, so replace it by
# an independent positive symbol O, factor out O^{(D-6)/2} and simplify
Osym = sp.Symbol('O', positive=True)


def exact_zero(E):
    E = E.subs(s, (Osym - 1) / kap)                       # then 1 + kappa s = O in every occurrence
    E = sp.powsimp(sp.expand(sp.powsimp(E, force=True) * Osym**((6 - D) / 2)), force=True)
    return sp.simplify(sp.expand(E))


print('  L(phi~, Omega^2 eta) - L_flat(chi) - d.V = %s   (exact in kappa and D; Omega^2 = 1 + kappa sigma)'
      % exact_zero(L_full - L_flat - divV))
print('  control, without the total derivative: %s' % sp.factor(exact_zero(L_full - L_flat)))

# cubic: O(kappa) of L_flat(chi) modulo total derivatives
ser = lambda E, k: sp.expand(sp.series(E, kap, 0, k + 1).removeO().coeff(kap, k))
L3_flat = ser(L_flat, 1)
L3_full = ser(L_full, 1)
print('  O(kappa) of L(phi~, Omega^2 eta) =', sp.factor(L3_full))
print('  O(kappa) of L_flat(chi)          =', sp.factor(L3_flat))


def reduce_cubic(E):
    """reduce modulo total derivatives to the basis {s f F2, s F1}: f^2 S2 ~ 2 s f F2 + 2 s F1, f X ~ -s f F2 - s F1."""
    E = sp.expand(E)
    E = E.subs(f**2 * S2, 2 * s * f * F2 + 2 * s * F1)
    E = sp.expand(E)
    cX = E.coeff(f * Xs)
    E = sp.expand(E - cX * f * Xs + cX * (-s * f * F2 - s * F1))
    return sp.collect(sp.factor_terms(E), [s * f * F2, s * F1])


cub = reduce_cubic(L3_flat)
print('  cubic Weyl coupling (coefficient of kappa) modulo total derivatives: %s' % cub)
print('  -> c/kappa = %s ; c/kappa - (D-2)/4 = %s ; leftover s F1 coefficient = %s'
      % (sp.factor(sp.expand(cub).coeff(s * f * F2)), sp.simplify(sp.expand(cub).coeff(s * f * F2) - (D - 2) / 4),
         sp.simplify(sp.expand(cub).coeff(s * F1))))

# quartic parts (used by check_G07_fourpoint.py)
L4_conf = ser(-xi_c * f**2 * sqrtgR, 2)
L4_kin = ser(-R(1, 2) * Om2**((D - 2) / 2) * F1, 2)
print('  O(kappa^2): conformal part  -xi/2 f^2 (sqrt(-g)R)^(2) =', sp.factor(L4_conf))
print('              kinetic part    -1/2 (sqrt(-g) g)^(2) F1  =', sp.factor(L4_kin))
SR2 = ser(sqrtgR, 2)
print('  (sqrt(-g)R)^(2)/kappa^2 = %s ; equals -(D-1)[(D-4)/2 s S2 + (D-6)/4 S1]: %s'
      % (sp.factor(SR2), sp.simplify(SR2 + (D - 1) * ((D - 4) / 2 * s * S2 + (D - 6) / 4 * S1)) == 0))
print('  (all O(kappa^n) coefficients above are printed without the factor kappa^n)')

# ============================================================================ (a3) printed cubic vertices at h = sigma eta, symbolic D
print('\n== (a3) printed cubic vertices at h = sigma eta (symbolic D) ==')
kt = (D - 2) * kap / (8 * (D - 1))
R1_trace = (1 - D) * S2                         # R1 = d_m d_n h^{mn} - d^2 h = d^2 s - D d^2 s
L22 = -kt * f**2 * R1_trace                      # A (22) = B (19)
L28 = -R(1, 2) * kap * (-1 + D / 2) * s * F1     # A (28) = B (21): -h^{mn} + eta^{mn} h/2 = (D/2 - 1) s eta^{mn}
L28_kt = -R(1, 2) * kt * (-1 + D / 2) * s * F1   # kinetic vertex with kappa~ (the coupling of B (26)-(27))
for lab, LL in (('A (22) + A (28)  [kinetic coupling kappa, as printed in (28)/(21)]', L22 + L28),
                ('A (22) + kinetic vertex with kappa~  [the coupling of B (26)-(27)]', L22 + L28_kt)):
    red = reduce_cubic(LL)
    cc = sp.simplify(sp.expand(red).coeff(s * f * F2))
    lo = sp.simplify(sp.expand(red).coeff(s * F1))
    print('  %s:\n     modulo total derivatives = %s * s f F2 + %s * s F1 ; Weyl form c s f F2 with c = (D-2) kappa/4: %s'
          % (lab, sp.factor(cc), sp.factor(lo), sp.simplify(cc - (D - 2) * kap / 4) == 0 and lo == 0))

# ============================================================================ (b) explicit D: Euler-Lagrange checks
print('\n== (b) explicit D = 3..6, arbitrary functions: Euler-Lagrange checks of the cubic couplings ==')


def EL_zero(L, fields, X):
    return all(sp.simplify(sp.expand(e.lhs)) == 0 for e in euler_equations(L, fields, X))


for n in (3, 4, 5, 6):
    tn = time.time()
    X = sp.symbols('x0:%d' % n)
    eta = [-1] + [1] * (n - 1)
    sg = sp.Function('sigma')(*X)
    ph = sp.Function('phi')(*X)
    xi = [sp.Function('xi%d' % m)(*X) for m in range(n)]       # xi_m (lower index)
    box = lambda F: sum(eta[m] * sp.diff(F, X[m], 2) for m in range(n))
    dot = lambda F, G2: sum(eta[m] * sp.diff(F, X[m]) * sp.diff(G2, X[m]) for m in range(n))
    ktn = R(n - 2, 8 * (n - 1)) * kap
    cn = R(n - 2, 4) * kap
    # Weyl mode
    h = [[sg * (eta[m] if m == k else 0) for k in range(n)] for m in range(n)]           # h_{mn} = sigma eta_{mn}
    def hup(m, k):                                                                       # h^{mn}
        return eta[m] * eta[k] * h[m][k]
    trh = sum(eta[m] * h[m][m] for m in range(n))
    R1 = sum(sp.diff(hup(m, k), X[m], X[k]) for m in range(n) for k in range(n)) - box(trh)
    L22n = -ktn * ph**2 * R1
    L28n = -R(1, 2) * kap * sum(sp.diff(ph, X[m]) * sp.diff(ph, X[k]) * (-hup(m, k) + R(1, 2) * (eta[m] if m == k else 0) * trh)
                                for m in range(n) for k in range(n))
    ok_w = EL_zero(L22n + L28n - cn * sg * ph * box(ph), [sg, ph], X)
    bad_w = EL_zero(L22n + L28n * ktn / kap - cn * sg * ph * box(ph), [sg, ph], X)
    # pure gauge h_{mn} = d_m xi_n + d_n xi_m
    hg = [[sp.diff(xi[k], X[m]) + sp.diff(xi[m], X[k]) for k in range(n)] for m in range(n)]
    hgu = lambda m, k: eta[m] * eta[k] * hg[m][k]
    trg = sum(eta[m] * hg[m][m] for m in range(n))
    R1g = sp.expand(sum(sp.diff(hgu(m, k), X[m], X[k]) for m in range(n) for k in range(n)) - box(trg))
    L28g = -R(1, 2) * kap * sum(sp.diff(ph, X[m]) * sp.diff(ph, X[k]) * (-hgu(m, k) + R(1, 2) * (eta[m] if m == k else 0) * trg)
                                for m in range(n) for k in range(n))
    xiup_dot_dphi = sum(eta[m] * xi[m] * sp.diff(ph, X[m]) for m in range(n))
    ok_g = EL_zero(L28g + kap * xiup_dot_dphi * box(ph), [ph] + xi, X)
    # variations (as operators) at h = sigma eta: printed (24)+(25) and (26)+(27)
    var3 = -ktn * (-2 * ph * box(trh)) - ktn * (2 * ph * sum(sp.diff(hup(m, k), X[m], X[k]) for m in range(n) for k in range(n)))
    var_kc = lambda cpl: (-cpl * sum(sp.diff(sp.diff(ph, X[k]) * hup(m, k) * eta[m] * eta[m], X[m]) for m in range(n) for k in range(n))
                          + cpl / 2 * sum(sp.diff(eta[m] * sp.diff(ph, X[m]) * trh, X[m]) for m in range(n)))
    target_var = cn * (box(sg * ph) + sg * box(ph))
    ok_v = sp.simplify(sp.expand(var3 + var_kc(kap) - target_var)) == 0
    bad_v = sp.simplify(sp.expand(var3 + var_kc(ktn) - target_var)) == 0
    # pure-gauge variation of the kinetic vertex vs kappa [d_n(xi^n d^2 phi) - d^2(xi.d phi)]
    var_kg = (-kap * sum(sp.diff(sp.diff(ph, X[k]) * hgu(m, k) * eta[m] * eta[m], X[m]) for m in range(n) for k in range(n))
              + kap / 2 * sum(sp.diff(eta[m] * sp.diff(ph, X[m]) * trg, X[m]) for m in range(n)))
    tgt_g = kap * (sum(sp.diff(eta[m] * xi[m] * box(ph), X[m]) for m in range(n)) - box(xiup_dot_dphi))
    ok_vg = sp.simplify(sp.expand(var_kg - tgt_g)) == 0
    print('  D=%d: Weyl: (22)+(28) - c s phi d^2 phi total derivative: %s (with kappa~ in (28): %s) | pure gauge: R1 = %s, '
          '(28) + kappa xi.dphi d^2phi total derivative: %s | variations: (24)+(25)+(26)+(27)[kappa] = c[d^2(s phi)+s d^2 phi]: %s '
          '(printed kappa~: %s); gauge variation = kappa[d(xi d^2 phi) - d^2(xi.d phi)]: %s   [%.1f s]'
          % (n, ok_w, bad_w, R1g, ok_g, ok_v, bad_v, ok_vg, time.time() - tn))
    # note: (26)-(27) as printed write the variation at x'; here the same operator at x.

# ============================================================================ (c) printed quartic brackets at h = sigma eta
print('\n== (c) printed quartic vertices A (15) = B (15) and B (14) at h = sigma eta (symbolic D) ==')
# ten structures of (15) at h = sigma eta, in units of s S2 (Y) and S1 (Q):  see T01 / the G07 notes
Y, Q = sp.symbols('Y Q')
S_at = [Y, D * Y, D * Y, D * Q, D * Q, Q, Q, D**2 * Q, D**2 * Y, D * Y]
c15 = [-2, 1, 1, R(3, 4), 1, -1, -R(1, 2), -R(1, 4), -R(1, 2), R(1, 2)]
br = sp.expand(sum(c * st for c, st in zip(c15, S_at)))
print('  bracket of (15) at h = sigma eta = %s' % sp.collect(sp.factor_terms(br), [Y, Q]))
print('  equals -(D-1)[(D-4)/2 Y + (D-6)/4 Q] (= (sqrt(-g)R)^(2)/kappa^2 of (a2)): %s'
      % (sp.simplify(br + (D - 1) * ((D - 4) / 2 * Y + (D - 6) / 4 * Q)) == 0))
# B (14) O(kappa^2): (1/8 eta h^2 - 1/4 eta h.h - 1/2 h h^{mn} + h^{mr} h_r^n) at h = sigma eta -> s^2 eta * k4
k4 = R(1, 8) * D**2 - R(1, 4) * D - R(1, 2) * D + 1
print('  B (14) O(kappa^2) bracket at h = sigma eta: s^2 eta^{mn} * %s ; (D-2)(D-4)/8 (= coefficient of (sqrt(-g) g)^(2)): %s'
      % (sp.factor(k4), sp.simplify(k4 - (D - 2) * (D - 4) / 8) == 0))
print('\ntotal runtime %.1f s' % (time.time() - t0))
