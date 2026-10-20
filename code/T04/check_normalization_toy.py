"""check_normalization_toy.py -- toy-model check of the overall factor (and sign) of A (26).

Paper A = arXiv:1409.7753v2, Eqs. (13), (22)-(26).  Independent of derived.py.

Purpose
    The conformal vertex A (22) is L_3pt = c3 phi^2 Rhat with c3 = -kappa_t and Rhat = -d^2 h + d_mu d_nu h^{mu nu}
    (no derivative on the scalar).  The derivation gives
        -iM^2_3pt(x;x') = < i dS/dphi(x) i dS/dphi(x') >_0 = i^2 (2 c3)^2 iDelta_cf <Rhat Rhat'>_0 = -4 kappa_t^2 (...),
    while the printed (26) carries -kappa_t^2.  This script tests the normalization in a finite-dimensional model
    with the SAME combinatorics, computed by brute force (all Wick pairings), along two routes that do not use the
    rule "-iM^2 = <i dS/dphi i dS/dphi>":
      route 1 (full propagator):   <phi_a phi_b> = G + G Sigma G + ...,   Sigma := G^-1 dG G^-1,
      route 2 (1PI effective action, Gateaux second derivative):  Sigma = d^2 (i Gamma_2[Phi]) / dPhi_a dPhi_b at Phi=0,
              i Gamma_2 = (1/2)[<(i S_3[Phi+phi])^2>_0 - <i S_3[Phi+phi]>_0^2].
    Here G_ij = <phi_i phi_j>_0 plays i Delta_cf(x;x') and W_ij = <R_i R_j>_0 plays <Rhat(x) Rhat(x')>_0 (index = point).

Model
    Variant 1 (translation invariant): N=5 sites on a ring, G circulant (complex rational entries), R = V h with V the
    lattice Laplacian (zero column sums) and <h h>_0 circulant: the 1PR tadpole  sum_j W_ij G_jj  vanishes identically,
    as the continuum tadpole does (dim. reg., and V annihilates constants).  Then Sigma must be the 3-point loop alone.
    Variant 2 (no symmetry): random complex symmetric G, H, random V; the brute-force pairings are sorted mechanically
    into the 3-point class (phi_a, phi_b at different vertices) and the tadpole class; the 3-point class is compared.

Expected result
    Sigma_3pt == -4 kappa_t^2 (G o W)  exactly (o = elementwise product):  True in both routes and both variants;
    the printed normalization -kappa_t^2 (G o W) is 1/4 of it.  Sign: the same as the definition (negative factor).
Runtime  ~5 s.     Run: python3 check_normalization_toy.py
"""
import itertools
import random
import sympy as sp

kt = sp.Symbol('kappa_t', positive=True)
c3 = -kt                                    # A (22): L_3pt = -kappa_t phi^2 Rhat
I = sp.I


def matchings(items):
    """All perfect matchings of a list (Isserlis/Wick pairings)."""
    if not items:
        yield []
        return
    a = items[0]
    for k in range(1, len(items)):
        b = items[k]
        rest = items[1:k] + items[k + 1:]
        for m in matchings(rest):
            yield [(a, b)] + m


def wick(labels, G):
    """<phi_{l1} ... phi_{ln}>_0 for a free field with two-point matrix G (labels may repeat)."""
    if len(labels) % 2:
        return 0
    idx = list(range(len(labels)))
    tot = 0
    for m in matchings(idx):
        p = 1
        for (u, v) in m:
            p *= G[labels[u], labels[v]]
        tot += p
    return sp.expand(tot)


def route1(G, W, N, classify=False):
    """dG_ab at order c3^2 by brute force; returns (dG_total, dG_3pt, dG_tad)."""
    dG = sp.zeros(N, N); d3 = sp.zeros(N, N); dT = sp.zeros(N, N)
    for a in range(N):
        for b in range(N):
            for i in range(N):
                for j in range(N):
                    # positions: 0 = a, 1 = b, 2,3 = phi_i phi_i (vertex i), 4,5 = phi_j phi_j (vertex j)
                    labels = [a, b, i, i, j, j]
                    vert = {2: 'i', 3: 'i', 4: 'j', 5: 'j'}
                    for m in matchings(list(range(6))):
                        partner = {}
                        for (u, v) in m:
                            partner[u] = v; partner[v] = u
                        if partner[0] == 1:
                            continue                        # disconnected (cancelled by the normalization)
                        val = sp.Rational(1, 2) * (I * c3)**2 * W[i, j]
                        for (u, v) in m:
                            val *= G[labels[u], labels[v]]
                        dG[a, b] += val
                        if classify:
                            if vert[partner[0]] != vert[partner[1]]:
                                d3[a, b] += val             # a and b at different vertices: 3-point loop
                            else:
                                dT[a, b] += val             # a and b at the same vertex: 1PR tadpole
    return dG.applyfunc(sp.expand), d3.applyfunc(sp.expand), dT.applyfunc(sp.expand)


def route2(G, W, N):
    """Hessian of i Gamma_2[Phi] at Phi = 0 by brute force (symbolic Phi, Wick on phi)."""
    Phi = sp.symbols(f'Phi0:{N}')
    ph = sp.symbols(f'ph0:{N}', commutative=True)
    # (i S_3)^2 = (i c3)^2 sum_ij (Phi_i+ph_i)^2 (Phi_j+ph_j)^2 R_i R_j ;  <R_i R_j> = W_ij ;  <i S_3> = 0 (<R> = 0)
    total = 0
    for i in range(N):
        for j in range(N):
            poly = sp.Poly(sp.expand((Phi[i] + ph[i])**2 * (Phi[j] + ph[j])**2), *ph)
            ev = 0
            for mon, cf in zip(poly.monoms(), poly.coeffs()):
                labels = [k for k, e in enumerate(mon) for _ in range(e)]
                ev += cf * (wick(labels, G) if labels else 1)
            total += sp.Rational(1, 2) * (I * c3)**2 * W[i, j] * ev
    total = sp.expand(total)
    Hs = sp.zeros(N, N)
    for a in range(N):
        for b in range(N):
            Hs[a, b] = sp.diff(total, Phi[a], Phi[b]).subs({p: 0 for p in Phi})
    return Hs.applyfunc(sp.expand)


def rnd_c(rng):
    return sp.Rational(rng.randint(-9, 9), rng.randint(1, 5)) + I * sp.Rational(rng.randint(-9, 9), rng.randint(1, 5))


def circulant(row):
    n = len(row)
    return sp.Matrix(n, n, lambda i, j: row[(j - i) % n])


if __name__ == '__main__':
    rng = random.Random(20261018)
    # sanity of the Wick routine
    Gs = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'g{min(i, j)}{max(i, j)}'))
    w4 = wick([0, 1, 2, 2], Gs)
    print('Wick routine: <p0 p1 p2 p2> =', w4, '  correct:',
          sp.expand(w4 - (Gs[0, 1] * Gs[2, 2] + 2 * Gs[0, 2] * Gs[1, 2])) == 0)

    # ---------------- variant 1: translation invariant, tadpole-free ----------------
    N = 5
    g0 = [rnd_c(rng) for _ in range(N)]
    grow = [g0[0]] + [g0[min(k, N - k)] for k in range(1, N)]          # symmetric circulant
    G = circulant(grow)
    h0 = [rnd_c(rng) for _ in range(N)]
    Hh = circulant([h0[0]] + [h0[min(k, N - k)] for k in range(1, N)])
    V = circulant([-2, 1] + [0] * (N - 3) + [1])                        # lattice Laplacian: columns sum to zero
    W = (V * Hh * V.T).applyfunc(sp.expand)
    tad = [sp.expand(sum(W[i, j] * G[j, j] for j in range(N))) for i in range(N)]
    print('\nVariant 1 (ring, N=5): tadpole sum_j W_ij G_jj = 0 for all i :', all(t_ == 0 for t_ in tad))
    Gi = G.inv()
    dG, _, _ = route1(G, W, N)
    Sig1 = (Gi * dG * Gi).applyfunc(sp.simplify)
    Sig2 = route2(G, W, N)
    derived = sp.Matrix(N, N, lambda a, b: -4 * kt**2 * G[a, b] * W[a, b])
    printed = sp.Matrix(N, N, lambda a, b: -kt**2 * G[a, b] * W[a, b])
    z = lambda M: all(sp.simplify(e) == 0 for e in M)
    print('  route 1 (propagator)       : Sigma == -4 kappa_t^2 (G o W)  :', z(Sig1 - derived))
    print('  route 2 (Gateaux, 1PI)     : Sigma == -4 kappa_t^2 (G o W)  :', z(Sig2 - derived))
    print('  printed normalization      : Sigma == -kappa_t^2 (G o W)    :', z(Sig1 - printed))
    ratio = sp.simplify(Sig1[0, 1] / printed[0, 1])
    print('  Sigma_01 / printed_01 =', ratio)

    # ---------------- variant 2: no symmetry, classify pairings ----------------
    N2 = 3
    G2 = sp.Matrix(N2, N2, lambda i, j: 0); H2 = sp.Matrix(N2, N2, lambda i, j: 0)
    for i in range(N2):
        for j in range(i, N2):
            G2[i, j] = G2[j, i] = rnd_c(rng)
            H2[i, j] = H2[j, i] = rnd_c(rng)
    V2 = sp.Matrix(N2, N2, lambda i, j: sp.Rational(rng.randint(-5, 5), rng.randint(1, 3)))
    W2 = (V2 * H2 * V2.T).applyfunc(sp.expand)
    G2i = G2.inv()
    dG2, d3, dT = route1(G2, W2, N2, classify=True)
    S3 = (G2i * d3 * G2i).applyfunc(sp.simplify)
    ST = (G2i * dT * G2i).applyfunc(sp.simplify)
    der2 = sp.Matrix(N2, N2, lambda a, b: -4 * kt**2 * G2[a, b] * W2[a, b])
    tad2 = sp.Matrix(N2, N2, lambda a, b: (-2 * kt**2 * sum(W2[a, j] * G2[j, j] for j in range(N2))) if a == b else 0)
    print('\nVariant 2 (generic, N=3):')
    print('  3-point class: Sigma_3pt == -4 kappa_t^2 (G o W)              :', z(S3 - der2))
    print('  tadpole class: Sigma_tad == -2 kappa_t^2 delta_ab sum_j W_aj G_jj:', z(ST - tad2))
    print('  total = 3-point + tadpole                                    :',
          z((G2i * dG2 * G2i).applyfunc(sp.simplify) - der2 - tad2))
    S2r = route2(G2, W2, N2)
    print('  route 2 Hessian == 3-point + tadpole                          :', z(S2r - der2 - tad2))
    print('\nConclusion: overall factor of the 3-point loop = i^2 (2 c3)^2 = -4 kappa_t^2; printed (26) has 1/4 of it.')
