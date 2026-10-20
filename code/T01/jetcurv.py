"""jetcurv.py -- helper module (T01): exact curvature of g = eta + kappa*h at a point.

Purpose
    Provide an implementation of the Ricci scalar R and of sqrt(-g) R that is
    independent of the printed expansions (A.10)-(A.12), (A.15) of Paper A
    (S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2) and of Paper B
    (arXiv:1704.05880v3).  Only textbook definitions are used:

        Gamma^r_{mn} = g^{rs} Gamma_{smn},
        Gamma_{smn}  = (1/2)(d_m g_{sn} + d_n g_{sm} - d_s g_{mn}),
        R_{mn} = d_r Gamma^r_{mn} - d_n Gamma^r_{rm}
                 + Gamma^r_{rl} Gamma^l_{mn} - Gamma^r_{nl} Gamma^l_{rm},
        R = g^{mn} R_{mn}                        (MTW sign conventions),

    with the exact inverse metric (adjugate / determinant) and the exact
    sqrt(-det g).  The derivative of the inverse metric at the point is
    d_l g^{rs} = -g^{ra} (d_l g_{ab}) g^{bs}, an exact identity.

    R depends only on g, dg and ddg at the point, so it can be evaluated from
    the 2-jet (h0, h1, h2) of h_{mn}(x) at that point:
        h0[m][n]       = h_{mn}(x0),
        h1[m][n][l]    = d_l h_{mn}(x0),
        h2[m][n][l][r] = d_l d_r h_{mn}(x0).

    Two arithmetic modes are offered:
      * exact_series(): exact rational function of kappa, then sympy.series;
      * tps_series():   truncated power series in kappa with exact series
                        inversion of the determinant and exact series square
                        root (used for fully symbolic jets).
    Both give the Taylor coefficients of R and of sqrt(-g) R up to kappa^2.

    The ten O(kappa^2) basis structures S1..S10 and the linear structure R1 are
    also evaluated from the jets, with all indices of h moved with eta.

Runtime
    Imported by the check scripts; no output of its own.
"""
import itertools

import sympy as sp

R = sp.Rational


def eta(D):
    return sp.diag(*([-1] + [1] * (D - 1)))


# ----------------------------------------------------------------------------
# random / symbolic jets
# ----------------------------------------------------------------------------
def random_jets(D, rng, num=9, den=7):
    """Random rational 2-jet of a symmetric h_{mn}(x) (symmetric in mn and in lr)."""
    def rr():
        return R(rng.randint(-num, num), rng.randint(1, den))
    h0 = [[0] * D for _ in range(D)]
    h1 = [[[0] * D for _ in range(D)] for _ in range(D)]
    h2 = [[[[0] * D for _ in range(D)] for _ in range(D)] for _ in range(D)]
    for m in range(D):
        for n in range(m, D):
            v = rr(); h0[m][n] = v; h0[n][m] = v
            for l in range(D):
                v = rr(); h1[m][n][l] = v; h1[n][m][l] = v
                for r in range(l, D):
                    v = rr()
                    for (a, b) in ((m, n), (n, m)):
                        h2[a][b][l][r] = v; h2[a][b][r][l] = v
    return h0, h1, h2


def symbolic_jets(D, prefix='h'):
    """Fully symbolic 2-jet (independent symbols, with the index symmetries)."""
    h0 = [[0] * D for _ in range(D)]
    h1 = [[[0] * D for _ in range(D)] for _ in range(D)]
    h2 = [[[[0] * D for _ in range(D)] for _ in range(D)] for _ in range(D)]
    syms = []
    for m in range(D):
        for n in range(m, D):
            s = sp.Symbol(f'{prefix}0_{m}{n}'); syms.append(s)
            h0[m][n] = s; h0[n][m] = s
            for l in range(D):
                s = sp.Symbol(f'{prefix}1_{m}{n}_{l}'); syms.append(s)
                h1[m][n][l] = s; h1[n][m][l] = s
                for r in range(l, D):
                    s = sp.Symbol(f'{prefix}2_{m}{n}_{l}{r}'); syms.append(s)
                    for (a, b) in ((m, n), (n, m)):
                        h2[a][b][l][r] = s; h2[a][b][r][l] = s
    return (h0, h1, h2), syms


def plane_wave_jets(D, eps_list, k_list, s_list):
    """2-jet at x=0 of h = sum_j s_j eps_j exp(i k_j.x) (k_j with lower index)."""
    h0 = [[0] * D for _ in range(D)]
    h1 = [[[0] * D for _ in range(D)] for _ in range(D)]
    h2 = [[[[0] * D for _ in range(D)] for _ in range(D)] for _ in range(D)]
    for eps, k, s in zip(eps_list, k_list, s_list):
        for m in range(D):
            for n in range(D):
                h0[m][n] += s * eps[m, n]
                for l in range(D):
                    h1[m][n][l] += s * sp.I * k[l] * eps[m, n]
                    for r in range(D):
                        h2[m][n][l][r] += -s * k[l] * k[r] * eps[m, n]
    return h0, h1, h2


# ----------------------------------------------------------------------------
# curvature from jets
# ----------------------------------------------------------------------------
def _curvature(gl, gl1, gl2, ginv, D):
    """R = g^{mn} R_{mn} at the point, given g (Matrix), dg, ddg and the inverse."""
    rng = range(D)
    # Gamma_{s m n} and its derivative
    G = [[[R(1, 2) * (gl1[s][n][m] + gl1[s][m][n] - gl1[m][n][s]) for n in rng] for m in rng] for s in rng]
    dG = [[[[R(1, 2) * (gl2[s][n][m][l] + gl2[s][m][n][l] - gl2[m][n][s][l]) for l in rng]
            for n in rng] for m in rng] for s in rng]
    # d_l g^{rs} = - g^{ra} d_l g_{ab} g^{bs}
    dginv = [[[-sum(ginv[r, a] * gl1[a][b][l] * ginv[b, s] for a in rng for b in rng)
               for l in rng] for s in rng] for r in rng]
    Gu = [[[sum(ginv[r, s] * G[s][m][n] for s in rng) for n in rng] for m in rng] for r in rng]
    dGu = [[[[sum(dginv[r][s][l] * G[s][m][n] + ginv[r, s] * dG[s][m][n][l] for s in rng)
              for l in rng] for n in rng] for m in rng] for r in rng]
    trG = [sum(Gu[r][r][m] for r in rng) for m in rng]           # Gamma^r_{r m}
    Ric = sp.zeros(D, D)
    for m in rng:
        for n in rng:
            t = sum(dGu[r][m][n][r] for r in rng)                 # d_r Gamma^r_{mn}
            t -= sum(dGu[r][r][m][n] for r in rng)                # d_n Gamma^r_{rm}
            t += sum(trG[l] * Gu[l][m][n] for l in rng)           # Gamma^r_{rl} Gamma^l_{mn}
            t -= sum(Gu[r][n][l] * Gu[l][r][m] for r in rng for l in rng)
            Ric[m, n] = t
    return sum(ginv[m, n] * Ric[m, n] for m in rng for n in rng)


def metric_jets(h0, h1, h2, D, kappa):
    E = eta(D)
    gl = sp.Matrix(D, D, lambda m, n: E[m, n] + kappa * h0[m][n])
    gl1 = [[[kappa * h1[m][n][l] for l in range(D)] for n in range(D)] for m in range(D)]
    gl2 = [[[[kappa * h2[m][n][l][r] for r in range(D)] for l in range(D)] for n in range(D)] for m in range(D)]
    return gl, gl1, gl2


def exact_series(h0, h1, h2, D, kappa, order=2):
    """Taylor coefficients [c0..c_order] of R, sqrt(-g) R and sqrt(-g), from exact expressions.

    The exact R is a rational function of kappa, R = N(kappa)/det(g)^3 with a
    polynomial N built from the adjugate A of g (g^{-1} = A/det g):
        Gamma^r_{mn}   = (A Gamma_low)/det,
        d_l g^{rs}     = -(A dg A)/det^2,
        d_l Gamma^r_mn = [ -(A dg A) Gamma_low + det A dGamma_low ]/det^2,
        R_{mn}         = (polynomial)/det^2,   R = g^{mn} R_{mn} = N/det^3.
    N, det^3 and -det are exact polynomials in kappa; the Taylor coefficients
    of N/det^3 and of sqrt(-det) N/det^3 are then obtained by exact series
    division and the exact series square root (no truncation before the end).
    """
    rng = range(D)
    gl, gl1, gl2 = metric_jets(h0, h1, h2, D, kappa)
    d = sp.expand(gl.det())
    A = gl.adjugate().applyfunc(sp.expand)
    G = [[[R(1, 2) * (gl1[s][n][m] + gl1[s][m][n] - gl1[m][n][s]) for n in rng] for m in rng] for s in rng]
    dG = [[[[R(1, 2) * (gl2[s][n][m][l] + gl2[s][m][n][l] - gl2[m][n][s][l]) for l in rng]
            for n in rng] for m in rng] for s in rng]
    # numerators (denominators: Gu ~ det, dAinv ~ det^2, dGu ~ det^2)
    Gu = [[[sp.expand(sum(A[r, s] * G[s][m][n] for s in rng)) for n in rng] for m in rng] for r in rng]
    dAinv = [[[sp.expand(-sum(A[r, a] * gl1[a][b][l] * A[b, s] for a in rng for b in rng))
               for l in rng] for s in rng] for r in rng]
    dGu = [[[[sp.expand(sum(dAinv[r][s][l] * G[s][m][n] + d * A[r, s] * dG[s][m][n][l] for s in rng))
              for l in rng] for n in rng] for m in rng] for r in rng]
    trG = [sp.expand(sum(Gu[r][r][m] for r in rng)) for m in rng]
    Nric = sp.zeros(D, D)
    for m in rng:
        for n in rng:
            t = sum(dGu[r][m][n][r] for r in rng) - sum(dGu[r][r][m][n] for r in rng)
            t += sum(trG[l] * Gu[l][m][n] for l in rng)
            t -= sum(Gu[r][n][l] * Gu[l][r][m] for r in rng for l in rng)
            Nric[m, n] = sp.expand(t)
    Nnum = sp.expand(sum(A[m, n] * Nric[m, n] for m in rng for n in rng))
    N = order
    num_t = poly_to_tps(Nnum, kappa, N)
    den_t = poly_to_tps(sp.expand(d ** 3), kappa, N)
    R_t = tps_mul(num_t, tps_inv(den_t, N), N)
    sq_t = tps_sqrt(poly_to_tps(sp.expand(-d), kappa, N), N)
    return {'R': R_t, 'sqrtgR': tps_mul(sq_t, R_t, N), 'sqrtg': sq_t}


# ---- truncated power series in kappa: list of coefficients -----------------
def tps_mul(a, b, N):
    return [sp.expand(sum(a[k] * b[n - k] for k in range(n + 1))) for n in range(N + 1)]


def tps_inv(a, N):
    b = [sp.Integer(1) / a[0]]
    for n in range(1, N + 1):
        b.append(sp.expand(-b[0] * sum(a[k] * b[n - k] for k in range(1, n + 1))))
    return b


def tps_sqrt(a, N):
    b0 = sp.sqrt(a[0])
    b = [b0]
    for n in range(1, N + 1):
        b.append(sp.expand((a[n] - sum(b[k] * b[n - k] for k in range(1, n))) / (2 * b0)))
    return b


def poly_to_tps(expr, kappa, N):
    p = sp.Poly(sp.expand(expr), kappa)
    return [p.coeff_monomial(kappa ** j) for j in range(N + 1)]


def tps_series(h0, h1, h2, D, kappa, order=2):
    """Same as exact_series, but with truncated power-series arithmetic (fast for symbols)."""
    N = order
    gl, gl1, gl2 = metric_jets(h0, h1, h2, D, kappa)
    detg = sp.expand(gl.det())
    adj = gl.adjugate()
    det_t = poly_to_tps(detg, kappa, N)
    inv_det = tps_inv(det_t, N)
    # inverse metric as matrix of truncated series, then re-assembled as polynomials in kappa
    ginv = sp.zeros(D, D)
    for m in range(D):
        for n in range(D):
            a_t = poly_to_tps(adj[m, n], kappa, N)
            c = tps_mul(a_t, inv_det, N)
            ginv[m, n] = sum(c[j] * kappa ** j for j in range(N + 1))
    Rs = sp.expand(_curvature(gl, gl1, gl2, ginv, D))
    R_t = [sp.expand(Rs.coeff(kappa, j)) for j in range(N + 1)]
    sq_t = tps_sqrt([sp.expand(-c) for c in det_t], N)
    return {'R': R_t, 'sqrtgR': tps_mul(sq_t, R_t, N), 'sqrtg': sq_t}


# ----------------------------------------------------------------------------
# basis structures (indices of h moved with eta)
# ----------------------------------------------------------------------------
def structures(h0, h1, h2, D):
    """Return dict with R1 (linear) and the ten O(kappa^2) structures S1..S10.

    S1 = h^{mn} d_m d^l h_{ln}        S6  = d_m h^{mn} d^l h_{ln}
    S2 = h^{mn} d^l d_l h_{mn}        S7  = d_l h_{mn} d^m h^{ln}
    S3 = h^{mn} d_m d_n h             S8  = d_m h d^m h
    S4 = d_l h_{mn} d^l h^{mn}        S9  = h d^2 h
    S5 = d_m h^{mn} d_n h             S10 = h d_m d_n h^{mn}
    R1 = d_m d_n h^{mn} - d^2 h
    """
    E = eta(D)
    Ei = E.inv()
    e = [Ei[i, i] for i in range(D)]          # diagonal inverse metric
    rng = range(D)
    # raise all indices with eta (diagonal): h^{mn} = e_m e_n h_{mn}, etc.
    tr0 = sum(e[m] * h0[m][m] for m in rng)                         # h
    tr1 = [sum(e[m] * h1[m][m][l] for m in rng) for l in rng]       # d_l h
    tr2 = [[sum(e[m] * h2[m][m][l][r] for m in rng) for r in rng] for l in rng]  # d_l d_r h
    div1 = [sum(e[m] * h1[m][n][m] for m in rng) for n in rng]      # d^m h_{mn}
    S = {}
    S['S1'] = sum(e[m] * e[n] * h0[m][n] * sum(e[l] * h2[l][n][m][l] for l in rng) for m in rng for n in rng)
    S['S2'] = sum(e[m] * e[n] * h0[m][n] * sum(e[l] * h2[m][n][l][l] for l in rng) for m in rng for n in rng)
    S['S3'] = sum(e[m] * e[n] * h0[m][n] * tr2[m][n] for m in rng for n in rng)
    S['S4'] = sum(e[l] * e[m] * e[n] * h1[m][n][l] ** 2 for l in rng for m in rng for n in rng)
    S['S5'] = sum(e[n] * div1[n] * tr1[n] for n in rng)
    S['S6'] = sum(e[n] * div1[n] ** 2 for n in rng)
    S['S7'] = sum(e[l] * e[m] * e[n] * h1[m][n][l] * h1[l][n][m] for l in rng for m in rng for n in rng)
    S['S8'] = sum(e[l] * tr1[l] ** 2 for l in rng)
    S['S9'] = tr0 * sum(e[l] * tr2[l][l] for l in rng)
    dd = sum(e[m] * e[n] * h2[m][n][m][n] for m in rng for n in rng)  # d_m d_n h^{mn}
    S['S10'] = tr0 * dd
    S['R1'] = dd - sum(e[l] * tr2[l][l] for l in rng)
    return {k: sp.expand(v) for k, v in S.items()}


def bilinear_structures(jA, jB, D):
    """Symmetric bilinear forms of S1..S10: S(A,B) = [S(A+B) - S(A) - S(B)]/2 (polarization)."""
    s = sp.Symbol('_s'); t = sp.Symbol('_t')
    h0 =[[s * jA[0][m][n] + t * jB[0][m][n] for n in range(D)] for m in range(D)]
    h1 = [[[s * jA[1][m][n][l] + t * jB[1][m][n][l] for l in range(D)] for n in range(D)] for m in range(D)]
    h2 = [[[[s * jA[2][m][n][l][r] + t * jB[2][m][n][l][r] for r in range(D)] for l in range(D)]
           for n in range(D)] for m in range(D)]
    St = structures(h0, h1, h2, D)
    return {k: sp.expand(v).coeff(s, 1).coeff(t, 1) / 2 for k, v in St.items() if k != 'R1'}
