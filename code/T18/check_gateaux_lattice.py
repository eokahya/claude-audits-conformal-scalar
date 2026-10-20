"""check_gateaux_lattice.py -- T18 Gateaux toy-model check of the normalization of the cross part (B (13), (23), (28)).

Purpose
    Check, in an exactly solvable discrete toy model with the SAME index structure, that the cross part of
    -iM^2 = delta^2(i Gamma)/delta Phi(x) delta Phi(x') (B (13)) equals the derived propagator-level expression (28'):
        3K(x,x') = 2 kappa kappa~ d'_mu{ d'_nu Delta(x,x') [ d^2 G^a_a^{mn} - d_r d_s G^{rs mn}
                        - eta^{mn}/2 (d^2 G^a_a^b_b - d_r d_s G^{rs b}_b) ](x,x') }      (+ mirror K3),
    i.e. the normalization 2 kappa kappa~ per ordering (printed (28): 2 kappa~^2), the presence of BOTH orderings
    (A (29) lists only 3K), the outer-derivative rule (on everything at its vertex), and the index-slot question.
Method
    Periodic lattice in D = 2 (N = 5) and D = 3 (N = 3); central differences D_mu (antisymmetric, so summation by
    parts is exact).  Discretized vertices of B (19), (21) with independent couplings kappa~ (conformal) and kappa
    (kinetic).  Gaussian fields with ARBITRARY symmetric integer covariances <phi phi> = Delta, <h h> = G (no
    translation invariance, no pair symmetry).
    Route G (Gateaux): the cross action S_x = sum_x Phi_x phi^T (kappa~ M^C_x + kappa M^K_x) h is read off from the
    action (entries cross-checked against the trilinear action evaluated on unit vectors, exact Fractions); exact
    Wick contraction gives i Gamma = -1/2 Tr(M^T Delta M G); its second Gateaux derivative
    -Tr(M_x^T Delta M_x' G) is the kernel; the kappa kappa~ part splits into the two orderings.
    Route F (formula): the expression above, built from lattice derivatives of Delta and G (separate code path).
    Exact integer arithmetic: derivative matrices are used as 2 D_mu; every cross term has exactly four derivatives,
    so both routes carry the same factor 2^4.
Expected result
    Route G == Route F exactly for both orderings with prefactor 2 kappa kappa~ (i.e. -X_G = 2 Y_F); with the printed
    prefactor 2 kappa~^2 the ratio F/G is kappa~/kappa; dropping the mirror ordering fails; the printed index slots
    of (28) fail for a non-pair-symmetric G and agree for a pair-symmetric G.
Runtime
    About 2 s.
"""
import random
from fractions import Fraction as Fr
from itertools import product, combinations_with_replacement

random.seed(20261019)


class Lattice:
    def __init__(self, Dv, N):
        self.Dv, self.N = Dv, N
        self.sites = list(product(range(N), repeat=Dv))
        self.idx = {s: i for i, s in enumerate(self.sites)}
        self.V = len(self.sites)
        self.eta = [(-1 if m == 0 else 1) for m in range(Dv)]          # diagonal metric
        self.comps = list(combinations_with_replacement(range(Dv), 2))  # independent h_{mn}, m <= n
        self.cidx = {}
        for k, (m, q) in enumerate(self.comps):
            self.cidx[(m, q)] = k
            self.cidx[(q, m)] = k
        self.nc = len(self.comps)
        # 2 x central difference as sparse rows: Dm[mu][z] = [(z+e_mu, +1), (z-e_mu, -1)]
        self.Dm = []
        for mu in range(Dv):
            rows = []
            for s in self.sites:
                sp_ = list(s); sm = list(s)
                sp_[mu] = (s[mu] + 1) % N; sm[mu] = (s[mu] - 1) % N
                rows.append([(self.idx[tuple(sp_)], 1), (self.idx[tuple(sm)], -1)])
            self.Dm.append(rows)

    def hB(self, z, m, q):
        return z * self.nc + self.cidx[(m, q)]


def rand_sym(n, lo=-4, hi=4):
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            v = random.randint(lo, hi)
            A[i][j] = v
            A[j][i] = v
    return A


# ------------------------------------------------------------------------------------- the action (exact Fractions)
def action_cross(L, Phi, phi, h, kap, kapt):
    """Discretized cross action (central differences = Dm/2):
       sum_z [ -2 kapt Phi phi (-box h + D_m D_n h^{mn}) + kap D_m Phi D_n phi (h^{mn} - eta^{mn} h/2) ]."""
    V, Dv, eta = L.V, L.Dv, L.eta
    der = lambda f, mu: [sum(Fr(c, 2) * f[w] for (w, c) in L.Dm[mu][z]) for z in range(V)]
    hup = lambda m, q: [eta[m] * eta[q] * h[L.hB(z, m, q)] for z in range(V)]
    htr = [sum(eta[m] * h[L.hB(z, m, m)] for m in range(Dv)) for z in range(V)]
    boxh = [Fr(0)] * V
    for m in range(Dv):
        dd = der(der(htr, m), m)
        boxh = [boxh[z] + eta[m] * dd[z] for z in range(V)]
    ddh = [Fr(0)] * V
    for m in range(Dv):
        for q in range(Dv):
            dd = der(der(hup(m, q), q), m)
            ddh = [ddh[z] + dd[z] for z in range(V)]
    S = Fr(0)
    for z in range(V):
        S += -2 * kapt * Phi[z] * phi[z] * (-boxh[z] + ddh[z])
    dPhi = [der(Phi, m) for m in range(Dv)]
    dphi = [der(phi, m) for m in range(Dv)]
    for m in range(Dv):
        for q in range(Dv):
            hu = hup(m, q)
            for z in range(V):
                S += kap * dPhi[m][z] * dphi[q][z] * (hu[z] - (Fr(1, 2) * eta[m] * htr[z] if m == q else 0))
    return S


# ------------------------------------------------------------------------------------- route G
def M_matrices(L):
    """Integer sparse M^C_x, M^K_x built with 2D_mu:  S_x = sum_x Phi_x phi^T (kappa~ M^C_x + kappa M^K_x) h / 4.
    (M^K carries a factor 1/2 from eta^{mn} h/2: stored as 2*M^K, so the true M^K = MK2/8; see run().)"""
    V, Dv, eta = L.V, L.Dv, L.eta

    def second(x, m, q):           # (2D_m 2D_q f)(x) as dict w -> coeff
        out = {}
        for (w1, c1) in L.Dm[m][x]:
            for (w2, c2) in L.Dm[q][w1]:
                out[w2] = out.get(w2, 0) + c1 * c2
        return out
    MC, MK2 = [], []
    for x in range(V):
        r = {}
        for m in range(Dv):
            for w, c in second(x, m, m).items():                     # -box h
                for rr in range(Dv):
                    B = L.hB(w, rr, rr)
                    r[B] = r.get(B, 0) - eta[m] * c * eta[rr]
        for m in range(Dv):
            for q in range(Dv):
                for w, c in second(x, m, q).items():                 # D_m D_q h^{mq}
                    B = L.hB(w, m, q)
                    r[B] = r.get(B, 0) + c * eta[m] * eta[q]
        MC.append({(x, B): -2 * v for B, v in r.items() if v != 0})
        mk = {}
        for m in range(Dv):
            for (z, cz) in [(z, c) for z in range(V) for (w, c) in L.Dm[m][z] if w == x]:   # 2D_m[z][x]
                for q in range(Dv):
                    for (a, ca) in L.Dm[q][z]:
                        B = L.hB(z, m, q)                                     # h^{mq}(z), doubled
                        mk[(a, B)] = mk.get((a, B), 0) + 2 * cz * ca * eta[m] * eta[q]
                        if m == q:                                            # - eta^{mq} h(z)/2, doubled
                            for rr in range(Dv):
                                B2 = L.hB(z, rr, rr)
                                mk[(a, B2)] = mk.get((a, B2), 0) - cz * ca * eta[m] * eta[rr]
        MK2.append({k: v for k, v in mk.items() if v != 0})
    return MC, MK2


def DMG(L, M, Dl, G):
    """Dense (Delta M G)[a][B] for a sparse M."""
    n = L.V * L.nc
    out = [[0] * n for _ in range(L.V)]
    for (c, E), w in M.items():
        GE = G[E]
        for a in range(L.V):
            f = Dl[a][c] * w
            if f:
                row = out[a]
                for B in range(n):
                    row[B] += f * GE[B]
    return out


def trace_with(M, Y):
    return sum(v * Y[a][B] for (a, B), v in M.items())


# ------------------------------------------------------------------------------------- route F (formula (28'))
def formula_kernels(L, Dl, G, slots='derived'):
    """3K and K3 brackets of (28') WITHOUT the prefactor, with 2D_mu (factor 2^4).  slots='printed': x'-pair FIRST in
    the 3K graviton two-point function, as printed in (28).  Integer arithmetic; the -eta/2 terms are doubled and
    the whole bracket is returned doubled (factor 2 removed by the caller)."""
    V, Dv, eta = L.V, L.Dv, L.eta
    rng = range(Dv)
    nc = L.nc

    def Gup(ab, cd, first_is_x=True):
        a_, b_ = ab; c_, d_ = cd
        sg = eta[a_] * eta[b_] * eta[c_] * eta[d_]
        A, B = L.cidx[(a_, b_)], L.cidx[(c_, d_)]
        if first_is_x:
            return [[sg * G[x * nc + A][z * nc + B] for z in range(V)] for x in range(V)]
        return [[sg * G[x * nc + B][z * nc + A] for z in range(V)] for x in range(V)]

    def d1(F, mu):
        return [[sum(c * F[w][z] for (w, c) in L.Dm[mu][x]) for z in range(V)] for x in range(V)]

    def d2(F, mu):
        return [[sum(c * F[x][w] for (w, c) in L.Dm[mu][z]) for z in range(V)] for x in range(V)]

    def add(F, Hh, c=1):
        return [[F[i][j] + c * Hh[i][j] for j in range(V)] for i in range(V)]

    zero = lambda: [[0] * V for _ in range(V)]
    hada = lambda F, Hh: [[F[i][j] * Hh[i][j] for j in range(V)] for i in range(V)]

    def bracket(order):
        dd = d1 if order == '3K' else d2            # derivatives on the conformal-vertex argument of G
        do = d2 if order == '3K' else d1            # derivatives at the kinetic vertex (outer + on Delta)
        fx = (slots != 'printed') if order == '3K' else True

        def Gk(kin, conf):                           # G with kinetic pair 'kin' and conformal pair 'conf'
            if order == '3K':                        # conformal at x (first argument)
                return Gup(conf, kin, fx)
            return Gup(kin, conf)                    # kinetic at x (first argument)
        Ktot = zero()
        for m in rng:
            for q in rng:
                Gam2 = zero()                        # 2 x Gamma^{mq}
                tr = zero()
                for al in rng:
                    tr = add(tr, Gk((m, q), (al, al)), eta[al])
                for rr in rng:
                    Gam2 = add(Gam2, dd(dd(tr, rr), rr), 2 * eta[rr])
                for rr in rng:
                    for ss in rng:
                        Gam2 = add(Gam2, dd(dd(Gk((m, q), (rr, ss)), ss), rr), -2)
                if m == q:
                    tt = zero()
                    for al in rng:
                        for be in rng:
                            tt = add(tt, Gk((be, be), (al, al)), eta[al] * eta[be])
                    inner = zero()
                    for rr in rng:
                        inner = add(inner, dd(dd(tt, rr), rr), eta[rr])
                    for rr in rng:
                        for ss in rng:
                            t2 = zero()
                            for be in rng:
                                t2 = add(t2, Gk((be, be), (rr, ss)), eta[be])
                            inner = add(inner, dd(dd(t2, ss), rr), -1)
                    Gam2 = add(Gam2, inner, -eta[m])
                Ktot = add(Ktot, do(hada(do(Dl, q), Gam2), m))
        return Ktot                                  # = 2 x bracket (with 2D_mu)
    return bracket('3K'), bracket('K3')


def run(Dv, N, kap, kapt):
    L = Lattice(Dv, N)
    Dl = rand_sym(L.V)
    G = rand_sym(L.V * L.nc)
    MC, MK2 = M_matrices(L)
    # spot-check the M construction against the trilinear action on unit vectors (exact Fractions):
    # true M^C = MC/4, true M^K = MK2/8 (2D_mu twice -> 1/4; MK2 doubled -> 1/2)
    ok_M = True
    for _ in range(15):
        x = random.randrange(L.V); a = random.randrange(L.V); B = random.randrange(L.V * L.nc)
        Phi = [Fr(0)] * L.V; Phi[x] = Fr(1)
        phi = [Fr(0)] * L.V; phi[a] = Fr(1)
        h = [Fr(0)] * (L.V * L.nc); h[B] = Fr(1)
        S = action_cross(L, Phi, phi, h, kap, kapt)
        M = kapt * Fr(MC[x].get((a, B), 0), 4) + kap * Fr(MK2[x].get((a, B), 0), 8)
        ok_M &= (S == M)
    # route G: X3K[x][x'] = Tr(MC_x^T Delta MK2_x' G), XK3 = Tr(MK2_x^T Delta MC_x' G)   (scaled by 4*8)
    Y_MK = [DMG(L, MK2[xp], Dl, G) for xp in range(L.V)]
    Y_MC = [DMG(L, MC[xp], Dl, G) for xp in range(L.V)]
    X3K = [[trace_with(MC[x], Y_MK[xp]) for xp in range(L.V)] for x in range(L.V)]
    XK3 = [[trace_with(MK2[x], Y_MC[xp]) for xp in range(L.V)] for x in range(L.V)]
    # true kernels: KG = -kappa kappa~ X/32 (for each ordering)
    B3K2, BK32 = formula_kernels(L, Dl, G, 'derived')   # = 2 x bracket x 2^4
    # route F true kernel with prefactor p: p x bracket = p x B2/32.  Equality KG == 2 kappa kappa~ bracket  <=>  -X == 2 B2
    eq = lambda F, Hh, c=1: all(F[i][j] == c * Hh[i][j] for i in range(L.V) for j in range(L.V))
    neg = lambda F: [[-v for v in row] for row in F]
    res = {'M entries == trilinear action on unit vectors (15 random)': ok_M,
           '3K: route G == route F with prefactor 2 kappa kappa~': eq(neg(X3K), B3K2, 2),
           'K3: route G == route F with prefactor 2 kappa kappa~': eq(neg(XK3), BK32, 2)}
    # printed prefactor 2 kappa~^2: F/G ratio
    for i in range(L.V):
        for j in range(L.V):
            if X3K[i][j] != 0:
                KG = -kap * kapt * Fr(X3K[i][j], 32)
                KF_printed = 2 * kapt**2 * Fr(B3K2[i][j], 32)
                res['ratio route F (prefactor 2 kappa~^2) / route G'] = KF_printed / KG
                break
        else:
            continue
        break
    # A (29): 3K only
    tot = [[X3K[i][j] + XK3[i][j] for j in range(L.V)] for i in range(L.V)]
    res['total == route F 3K only (A (29))'] = eq(neg(tot), B3K2, 2)
    res['total == route F 3K + K3'] = eq(neg(tot), [[B3K2[i][j] + BK32[i][j] for j in range(L.V)] for i in range(L.V)], 2)
    # index slots
    P3K2, _ = formula_kernels(L, Dl, G, 'printed')
    res['printed index slots (x\'-pair first), generic G'] = eq(neg(X3K), P3K2, 2)
    n = L.V * L.nc
    Gps = [[0] * n for _ in range(n)]
    for x in range(L.V):
        for z in range(L.V):
            for A in range(L.nc):
                for B in range(L.nc):
                    Gps[x * L.nc + A][z * L.nc + B] = G[x * L.nc + A][z * L.nc + B] + G[x * L.nc + B][z * L.nc + A]
    Yps = [DMG(L, MK2[xp], Dl, Gps) for xp in range(L.V)]
    X3Kps = [[trace_with(MC[x], Yps[xp]) for xp in range(L.V)] for x in range(L.V)]
    P3Kps, _ = formula_kernels(L, Dl, Gps, 'printed')
    res['printed index slots, pair-symmetric G'] = eq(neg(X3Kps), P3Kps, 2)
    return res


if __name__ == '__main__':
    print('== T18: Gateaux toy model (exact), cross part of -iM^2 = d^2(i Gamma)/dPhi dPhi ==')
    kap, kapt = Fr(1), Fr(1, 7)          # independent couplings (kinetic kappa, conformal kappa~)
    print('couplings: kappa =', kap, ', kappa~ =', kapt, ' (kappa~/kappa =', kapt / kap, ')')
    for Dv, N in ((2, 5), (3, 3)):
        res = run(Dv, N, kap, kapt)
        print('D = %d lattice, N = %d per side (V = %d sites):' % (Dv, N, N**Dv))
        for k, v in res.items():
            print('   %-62s %s' % (k, v))
