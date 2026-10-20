"""check_seq_T01.py -- T01, sequential pass: compact, implementation-independent re-check.

Purpose
    Re-check, in the sequential pass of the audit, every T01 result that later
    tasks consume, with code that shares nothing with the earlier T01 scripts
    (jetcurv.py, check_*.py, verify_independent.py).  The curvature part uses
    plain Python fractions.Fraction arithmetic with truncated power series in
    kappa (no sympy), so a bug in a sympy-based route cannot be repeated here.

Equations checked (Papers A = arXiv:1409.7753v2, B = arXiv:1704.05880v3,
C = arXiv:1708.01831v3)
    (P1) A (12) = B (12) and A (15) = B (15): R~ and sqrt(-g~) R~ of
         g~ = eta + kappa h to O(kappa^2), pointwise, at D = 3, 4, 5, from exact
         random rational 2-jets of h; unique 10-coefficient fit (rank 10) from
         exact data alone; validation on a conformally flat metric against the
         Weyl formula for R.
    (P2) A (10), A (11): Neumann-series inverse and series sqrt(-det) agree with
         the printed coefficients (computed generically, not typed in).
    (P3) A (8) = B (8) = C (6): the two Weyl obstruction coefficients vanish only
         at xi = (D-2)/(4(D-1)); coefficient (D-2)/4 of the total derivative.
    (P4) A (22) = B (19), A (28) = B (21), B (14): Weyl-mode (h = sigma eta)
         tests of the cubic and quartic vertices at symbolic D.
    (P5) A (13), A (14) = B (13): in a finite-dimensional model, the one-loop
         Hessian formula i Gamma_1 = -(1/2) ln det S'' with the definition sign
         Gamma = S - (1/2) Phi M^2 Phi reproduces the two diagram formulas; the
         opposite sign convention fails; a field-independent rescaling
         Phi = L Phi~ gives M~ = L M L (frame map).
    (P6) A (2), B (1), C (9), C (57): tree identity
         [d(a^{D-2} d) - D(D-2)H^2 a^D/4](a^{1-D/2} f) = a^{D/2-1} d^2 f at
         symbolic D; residual of the printed curvature term (no sqrt(-g)) at D=4;
         kernel map M^2 = (aa')^{D/2-1} M~^2; cosmic-time mode operators at D=4.
    (P7) A (1): late-time limits of the standard tree-order power spectra.

Method
    Exact rational arithmetic throughout (fractions.Fraction for P1-P2; sympy
    rationals and symbolic D elsewhere).  No printed target is used as an input:
    printed coefficients are typed in only for the final comparisons, and the
    derived coefficients are recovered by the fit from exact data alone.

Expected result
    Every line ends in True / 0, except the lines that are meant to fail:
    'printed (12) bracket == R~^(2)' is False for every jet, the negative
    control of (P4) (kinetic coupling kappa~) leaves a nonzero term, the
    opposite sign convention in (P5) gives False, and the printed curvature term in (P6)
    leaves the residual 2*H**2*(a - 1)*(a + 1)*(a**2 + 1)*f(a)/a = 2 H^2 (a^3 - 1/a) f
    (printed minus correct).

Runtime
    About 1-2 s on a laptop (single core).
"""
import itertools
import random
import time
from fractions import Fraction as Fr

import sympy as sp

T0 = time.time()
N_ORD = 2  # truncation order of the kappa series


# ============================================================================
# (P1)-(P2)  truncated power series in kappa with Fraction coefficients
# ============================================================================
def s_add(a, b):
    return [a[i] + b[i] for i in range(N_ORD + 1)]


def s_sub(a, b):
    return [a[i] - b[i] for i in range(N_ORD + 1)]


def s_mul(a, b):
    out = [Fr(0)] * (N_ORD + 1)
    for i in range(N_ORD + 1):
        if a[i] == 0:
            continue
        for j in range(N_ORD + 1 - i):
            if b[j] != 0:
                out[i + j] += a[i] * b[j]
    return out


def s_scal(c, a):
    return [c * x for x in a]


ZERO = [Fr(0)] * (N_ORD + 1)


def s_sum(terms):
    out = list(ZERO)
    for t in terms:
        out = s_add(out, t)
    return out


def eta_diag(D):
    return [Fr(-1)] + [Fr(1)] * (D - 1)


def random_jet(D, rng, M=6, den=5):
    """Random rational 2-jet of a symmetric h_{mn}: h0[m][n], h1[m][n][l] = d_l h_mn,
    h2[m][n][l][r] = d_l d_r h_mn (symmetric in mn and in lr)."""
    def r():
        return Fr(rng.randint(-M, M), rng.randint(1, den))
    h0 = [[Fr(0)] * D for _ in range(D)]
    h1 = [[[Fr(0)] * D for _ in range(D)] for _ in range(D)]
    h2 = [[[[Fr(0)] * D for _ in range(D)] for _ in range(D)] for _ in range(D)]
    for m in range(D):
        for n in range(m, D):
            v = r()
            h0[m][n] = h0[n][m] = v
            for l in range(D):
                w = r()
                h1[m][n][l] = h1[n][m][l] = w
                for q in range(l, D):
                    z = r()
                    for (a_, b_) in ((m, n), (n, m)):
                        h2[a_][b_][l][q] = h2[a_][b_][q][l] = z
    return h0, h1, h2


def curvature_series(h0, h1, h2, D):
    """R and sqrt(-g) R of g = eta + kappa h at the point, as kappa series to O(kappa^2).
    Textbook definitions (MTW signs); inverse metric by the Neumann series solved
    order by order from g.ginv = 1; sqrt(-det g) from the permutation expansion of det."""
    et = eta_diag(D)
    rng_ = range(D)
    # metric and its derivatives as series
    g = [[[et[m] if m == n else Fr(0), h0[m][n], Fr(0)] for n in rng_] for m in rng_]
    dg = [[[[Fr(0), h1[m][n][l], Fr(0)] for l in rng_] for n in rng_] for m in rng_]
    ddg = [[[[[Fr(0), h2[m][n][l][q], Fr(0)] for q in rng_] for l in rng_] for n in rng_] for m in rng_]
    # inverse metric: ginv = G0 + k G1 + k^2 G2 from (eta + k h)(G0 + k G1 + k^2 G2) = 1
    G0 = [[Fr(1) / et[m] if m == n else Fr(0) for n in rng_] for m in rng_]
    def matmul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in rng_) for j in rng_] for i in rng_]
    etaM = [[et[m] if m == n else Fr(0) for n in rng_] for m in rng_]
    etainv = G0
    hM = [[h0[m][n] for n in rng_] for m in rng_]
    G1 = [[-x for x in row] for row in matmul(etainv, matmul(hM, G0))]
    G2 = [[-x for x in row] for row in matmul(etainv, matmul(hM, G1))]
    ginv = [[[G0[m][n], G1[m][n], G2[m][n]] for n in rng_] for m in rng_]
    # check g.ginv = 1 to O(k^2)
    for i in rng_:
        for j in rng_:
            sres = s_sum(s_mul(g[i][k], ginv[k][j]) for k in rng_)
            assert sres == [Fr(1) if i == j else Fr(0), Fr(0), Fr(0)], 'inverse failed'
    # determinant by permutation expansion (series)
    det = list(ZERO)
    for perm in itertools.permutations(rng_):
        sign = 1
        p = list(perm)
        for i in range(D):          # parity via counting inversions
            for j in range(i + 1, D):
                if p[i] > p[j]:
                    sign = -sign
        term = [Fr(1), Fr(0), Fr(0)]
        for i in rng_:
            term = s_mul(term, g[i][perm[i]])
        det = s_add(det, s_scal(Fr(sign), term))
    mdet = s_scal(Fr(-1), det)       # -det g = 1 + d1 k + d2 k^2
    assert mdet[0] == 1
    d1, d2 = mdet[1], mdet[2]
    sqrtg = [Fr(1), d1 / 2, d2 / 2 - d1 * d1 / 8]
    # Christoffels of the first kind and their derivatives
    G1st = [[[s_scal(Fr(1, 2), s_sub(s_add(dg[s][n][m], dg[s][m][n]), dg[m][n][s]))
              for n in rng_] for m in rng_] for s in rng_]           # G1st[s][m][n] = Gamma_{smn}
    dG1st = [[[[s_scal(Fr(1, 2), s_sub(s_add(ddg[s][n][m][a], ddg[s][m][n][a]), ddg[m][n][s][a]))
                for a in rng_] for n in rng_] for m in rng_] for s in rng_]   # d_a Gamma_{smn}
    # second kind
    Gam = [[[s_sum(s_mul(ginv[r][s], G1st[s][m][n]) for s in rng_) for n in rng_] for m in rng_] for r in rng_]
    # d_a ginv^{rs} = - ginv^{rb} d_a g_{bc} ginv^{cs}
    dginv = [[[s_scal(Fr(-1), s_sum(s_mul(ginv[r][b], s_mul(dg[b][c][a], ginv[c][s]))
                                    for b in rng_ for c in rng_))
               for a in rng_] for s in rng_] for r in rng_]
    dGam = [[[[s_sum(s_add(s_mul(dginv[r][s][a], G1st[s][m][n]), s_mul(ginv[r][s], dG1st[s][m][n][a]))
                     for s in rng_)
               for a in rng_] for n in rng_] for m in rng_] for r in rng_]   # d_a Gamma^r_{mn}
    Ric = [[None] * D for _ in rng_]
    for m in rng_:
        for n in rng_:
            t1 = s_sum(dGam[r][m][n][r] for r in rng_)
            t2 = s_sum(dGam[r][r][m][n] for r in rng_)
            t3 = s_sum(s_mul(Gam[r][r][l], Gam[l][m][n]) for r in rng_ for l in rng_)
            t4 = s_sum(s_mul(Gam[r][n][l], Gam[l][r][m]) for r in rng_ for l in rng_)
            Ric[m][n] = s_sub(s_add(s_sub(t1, t2), t3), t4)
    Rs = s_sum(s_mul(ginv[m][n], Ric[m][n]) for m in rng_ for n in rng_)
    return Rs, s_mul(sqrtg, Rs), ginv, sqrtg


def structures(h0, h1, h2, D):
    """R1 and the ten O(kappa^2) structures S1..S10 (indices moved with eta)."""
    et = eta_diag(D)
    rg = range(D)
    hu = [[et[m] * et[n] * h0[m][n] for n in rg] for m in rg]           # h^{mn}
    tr0 = sum(et[a] * h0[a][a] for a in rg)                              # h
    tr1 = [sum(et[a] * h1[a][a][l] for a in rg) for l in rg]             # d_l h
    tr2 = [[sum(et[a] * h2[a][a][l][q] for a in rg) for q in rg] for l in rg]  # d_l d_q h
    div1 = [sum(et[m] * h1[m][n][m] for m in rg) for n in rg]            # d^m h_{mn}
    R1 = sum(et[m] * et[n] * h2[m][n][m][n] for m in rg for n in rg) - sum(et[l] * tr2[l][l] for l in rg)
    S = {}
    S['S1'] = sum(hu[m][n] * et[l] * h2[l][n][m][l] for m in rg for n in rg for l in rg)
    S['S2'] = sum(hu[m][n] * et[l] * h2[m][n][l][l] for m in rg for n in rg for l in rg)
    S['S3'] = sum(hu[m][n] * tr2[m][n] for m in rg for n in rg)
    S['S4'] = sum(et[l] * et[m] * et[n] * h1[m][n][l] ** 2 for m in rg for n in rg for l in rg)
    S['S5'] = sum(et[n] * div1[n] * tr1[n] for n in rg)
    S['S6'] = sum(et[n] * div1[n] ** 2 for n in rg)
    S['S7'] = sum(h1[m][n][l] * et[m] * et[l] * et[n] * h1[l][n][m] for m in rg for n in rg for l in rg)
    S['S8'] = sum(et[m] * tr1[m] ** 2 for m in rg)
    S['S9'] = tr0 * sum(et[l] * tr2[l][l] for l in rg)
    S['S10'] = tr0 * sum(et[m] * et[n] * h2[m][n][m][n] for m in rg for n in rg)
    return R1, S


KEYS = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8', 'S9', 'S10']
# derived (chapter T01, hand derivation (c)); used here only for comparison
DER_R2 = dict(zip(KEYS, [Fr(-2), Fr(1), Fr(1), Fr(3, 4), Fr(1), Fr(-1), Fr(-1, 2), Fr(-1, 4), Fr(0), Fr(0)]))
DER_SR2 = dict(zip(KEYS, [Fr(-2), Fr(1), Fr(1), Fr(3, 4), Fr(1), Fr(-1), Fr(-1, 2), Fr(-1, 4), Fr(-1, 2), Fr(1, 2)]))
# printed A (12) = B (12) = bracket of A (15) = B (15) (page renders, A p.3, B p.3)
PRINTED = dict(zip(KEYS, [Fr(-2), Fr(1), Fr(1), Fr(3, 4), Fr(1), Fr(-1), Fr(-1, 2), Fr(-1, 4), Fr(-1, 2), Fr(1, 2)]))


def combo(coeffs, S):
    return sum(coeffs[k] * S[k] for k in KEYS)


def solve_fraction(rows, rhs, ncol):
    """Least-squares-free exact solve: Gaussian elimination on an overdetermined
    consistent system; returns (rank, solution or None)."""
    A = [list(r) + [b] for r, b in zip(rows, rhs)]
    nr = len(A)
    piv_cols = []
    r = 0
    for c in range(ncol):
        p = next((i for i in range(r, nr) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(nr):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv_cols.append(c)
        r += 1
    consistent = all(A[i][ncol] == 0 for i in range(r, nr))
    if r < ncol or not consistent:
        return r, None, consistent
    sol = [Fr(0)] * ncol
    for i, c in enumerate(piv_cols):
        sol[c] = A[i][ncol]
    return r, sol, consistent


print('== (P1) R~ and sqrt(-g~) R~ to O(kappa^2), pointwise, exact Fraction series ==')
rng = random.Random(20261019)
fit_rows, fit_R2, fit_SR2 = [], [], []
for D in (3, 4, 5):
    for trial in range(2):
        h0, h1, h2 = random_jet(D, rng)
        Rs, SRs, ginv, sqrtg = curvature_series(h0, h1, h2, D)
        R1, S = structures(h0, h1, h2, D)
        t0 = Rs[0] == 0 and SRs[0] == 0
        t1 = Rs[1] == R1 and SRs[1] == R1
        t2 = Rs[2] == combo(DER_R2, S)
        t3 = SRs[2] == combo(DER_SR2, S)
        p_as_R = Rs[2] == combo(PRINTED, S)
        p_as_SR = SRs[2] == combo(PRINTED, S)
        diff_ok = combo(PRINTED, S) - Rs[2] == Fr(1, 2) * (S['S10'] - S['S9'])
        hR1 = Fr(1, 2) * (S['S10'] - S['S9'])
        print(f'  D={D} jet {trial}: O(1)=0 {t0}; O(k)=R1 {t1}; R~^(2)=derived(8 terms) {t2}; '
              f'(sqrt(-g)R)^(2)=derived(10 terms) {t3}')
        print(f'           printed (12) bracket == R~^(2): {p_as_R};  == (sqrt(-g~)R~)^(2): {p_as_SR};  '
              f'printed - R~^(2) == (1/2)(S10-S9) = (1/2) h R1: {diff_ok} (value {hR1})')
        if D in (4, 5):
            fit_rows.append([S[k] for k in KEYS])
            fit_R2.append(Rs[2])
            fit_SR2.append(SRs[2])
# extra exact data for the fit (D = 4, 5)
for D in (4, 5):
    for trial in range(5):
        h0, h1, h2 = random_jet(D, rng)
        Rs, SRs, _, _ = curvature_series(h0, h1, h2, D)
        _, S = structures(h0, h1, h2, D)
        fit_rows.append([S[k] for k in KEYS])
        fit_R2.append(Rs[2])
        fit_SR2.append(SRs[2])
for name, rhs, ref in (('R~^(2)', fit_R2, DER_R2), ('(sqrt(-g~)R~)^(2)', fit_SR2, DER_SR2)):
    rank, sol, cons = solve_fraction(fit_rows, rhs, 10)
    sol_s = None if sol is None else tuple(str(x) for x in sol)
    print(f'  fit of {name} from {len(rhs)} exact jets (D=4,5): rank {rank}, consistent {cons}, '
          f'solution {sol_s}; equals hand derivation: {sol is not None and all(sol[i] == ref[k] for i, k in enumerate(KEYS))}')
# validation of the routine: conformally flat h = sigma eta, sigma quadratic -> Weyl formula
print('  validation, h_mn = sigma eta_mn (conformally flat): R = -(D-1)k d^2 sigma + k^2 (D-1)[2 sigma d^2 sigma + (6-D)/4 (d sigma)^2]')
for D in (3, 4, 5):
    et = eta_diag(D)
    sig0 = Fr(rng.randint(-5, 5), 3)
    sig1 = [Fr(rng.randint(-5, 5), 2) for _ in range(D)]
    sig2 = [[None] * D for _ in range(D)]
    for l in range(D):
        for q in range(l, D):
            sig2[l][q] = sig2[q][l] = Fr(rng.randint(-5, 5), 4)
    h0 = [[et[m] * sig0 if m == n else Fr(0) for n in range(D)] for m in range(D)]
    h1 = [[[et[m] * sig1[l] if m == n else Fr(0) for l in range(D)] for n in range(D)] for m in range(D)]
    h2 = [[[[et[m] * sig2[l][q] if m == n else Fr(0) for q in range(D)] for l in range(D)] for n in range(D)] for m in range(D)]
    Rs, _, _, _ = curvature_series(h0, h1, h2, D)
    box = sum(et[l] * sig2[l][l] for l in range(D))
    gs2 = sum(et[l] * sig1[l] ** 2 for l in range(D))
    w1 = -(D - 1) * box
    w2 = (D - 1) * (2 * sig0 * box + Fr(6 - D, 4) * gs2)
    print(f'    D={D}: O(k) {Rs[1] == w1}, O(k^2) {Rs[2] == w2}')

print('\n== (P2) inverse metric and volume element (generic series, compared with A (10), A (11)) ==')
D = 4
h0, h1, h2 = random_jet(D, rng)
_, _, ginv, sqrtg = curvature_series(h0, h1, h2, D)
et = eta_diag(D)
hu = [[et[m] * et[n] * h0[m][n] for n in range(D)] for m in range(D)]
# A (10): g~^{mn} = eta^{mn} - k h^{mn} + k^2 h^m_r h^{rn}, with h^m_r = eta^{mm} h_{mr}
h_mixed = [[et[m] * h0[m][r] for r in range(D)] for m in range(D)]            # h^m_r
hh = [[sum(h_mixed[m][r] * hu[r][n] for r in range(D)) for n in range(D)] for m in range(D)]
ok10 = all(ginv[m][n][0] == (Fr(1) / et[m] if m == n else 0) and ginv[m][n][1] == -hu[m][n]
           and ginv[m][n][2] == hh[m][n] for m in range(D) for n in range(D))
trh = sum(et[a] * h0[a][a] for a in range(D))
hsq = sum(hu[m][n] * h0[m][n] for m in range(D) for n in range(D))
ok11 = sqrtg == [Fr(1), trh / 2, trh * trh / 8 - hsq / 4]
print(f'  A (10) coefficients (1, -1, +1): {ok10};  A (11) coefficients (1, 1/2, 1/8, -1/4): {ok11}')

# ============================================================================
# (P3)-(P4) symbolic D: Weyl identity obstructions, Weyl-mode vertex tests
# ============================================================================
print('\n== (P3) Weyl identity A (8): obstructions at symbolic D ==')
Ds, cxi, kap = sp.symbols('D c_xi kappa')
cK = sp.Rational(-1, 2)
s_exp = (2 - Ds) / 2
obs_cross = 2 * cK * s_exp + 4 * cxi * (Ds - 1)
obs_sq = cK * s_exp ** 2 - cxi * (Ds - 2) * (Ds - 1)
sol1 = sp.solve(sp.Eq(obs_cross, 0), cxi)
sol2 = sp.solve(sp.Eq(obs_sq, 0), cxi)
print(f'  c_xi from the phi~ d phi~ . d ln Omega obstruction: {sol1}; from the phi~^2 (d ln Omega)^2 one: {sol2}')
print(f'  both equal -(D-2)/(8(D-1)) [A (3)]: {sp.simplify(sol1[0] + (Ds - 2) / (8 * (Ds - 1))) == 0 and sp.simplify(sol2[0] + (Ds - 2) / (8 * (Ds - 1))) == 0}')
print(f'  coefficient of the total derivative d_mu[phi~^2 sqrt(-g~) g~^(mu nu) d_nu ln Omega]: '
      f'{sp.factor(-2 * (-(Ds - 2) / (8 * (Ds - 1))) * (Ds - 1))}  (expected (D-2)/4)')

print('\n== (P4) Weyl-mode tests (h_mn = sigma eta_mn) at symbolic D ==')
# S_i evaluated at h = sigma eta: coefficients of sigma d^2 sigma and (d sigma)^2
Ssym = {'S1': (1, 0), 'S2': (Ds, 0), 'S3': (Ds, 0), 'S4': (0, Ds), 'S5': (0, Ds), 'S6': (0, 1),
        'S7': (0, 1), 'S8': (0, Ds ** 2), 'S9': (Ds ** 2, 0), 'S10': (Ds, 0)}
coef_SR2 = dict(zip(KEYS, [-2, 1, 1, sp.Rational(3, 4), 1, -1, sp.Rational(-1, 2), sp.Rational(-1, 4),
                           sp.Rational(-1, 2), sp.Rational(1, 2)]))
A_ssig = sp.factor(sum(coef_SR2[k] * Ssym[k][0] for k in KEYS))   # coefficient of sigma d^2 sigma
A_gsig = sp.factor(sum(coef_SR2[k] * Ssym[k][1] for k in KEYS))   # coefficient of (d sigma)^2
print(f'  (sqrt(-g~)R~)^(2) at h = sigma eta: {A_ssig} sigma d^2 sigma + {A_gsig} (d sigma)^2')
# direct Weyl formula for g = (1+k sigma) eta: sqrt(-g) R to O(k^2)
#   sqrt(-g) = (1+k s)^{D/2},  R = (1+k s)^{-1}[-2(D-1) box w - (D-2)(D-1)(dw)^2],  w = ln(1+k s)/2
k_ = sp.symbols('k')
sig, bsig, gsig = sp.symbols('sigma boxsigma gradsigma2')  # sigma, d^2 sigma, (d sigma)^2 at a point
# with w = ln(1+k sigma)/2: box w = k box s/(2(1+k s)) - k^2 (ds)^2/(2(1+k s)^2), (dw)^2 = k^2 (ds)^2/(4(1+k s)^2)
boxw = k_ * bsig / (2 * (1 + k_ * sig)) - k_ ** 2 * gsig / (2 * (1 + k_ * sig) ** 2)
dw2 = k_ ** 2 * gsig / (4 * (1 + k_ * sig) ** 2)
sqrtgR = (1 + k_ * sig) ** (Ds / 2 - 1) * (-2 * (Ds - 1) * boxw - (Ds - 2) * (Ds - 1) * dw2)
ser = sp.series(sqrtgR, k_, 0, 3).removeO()
c2 = sp.expand(ser.coeff(k_, 2))
print(f'  direct Weyl formula, O(k^2): sigma d^2 sigma coeff {sp.factor(c2.coeff(bsig).subs(sig, 1))}, '
      f'(d sigma)^2 coeff {sp.factor(c2.coeff(gsig))}; '
      f'agree: {sp.simplify(c2.coeff(bsig).subs(sig, 1) - A_ssig) == 0 and sp.simplify(c2.coeff(gsig) - A_gsig) == 0}')
# cubic: L3 + LK3 at h = sigma eta, reduced mod total derivatives to c sigma phi d^2 phi + e sigma (d phi)^2
kt = (Ds - 2) * kap / (8 * (Ds - 1))
# L3 = -kt phi^2 (d d h - d^2 h) = -kt phi^2 (1 - D) d^2 sigma ;  phi^2 d^2 sigma ~ 2 sigma phi d^2 phi + 2 sigma (d phi)^2
c_L3 = -kt * (1 - Ds) * 2
e_L3 = -kt * (1 - Ds) * 2
# LK3 = -(1/2) kappa d phi d phi (-sigma eta + (1/2) eta D sigma) = -(1/2) kappa (D/2 - 1) sigma (d phi)^2
e_LK3 = -sp.Rational(1, 2) * kap * (Ds / 2 - 1)
c_tot, e_tot = sp.simplify(c_L3), sp.simplify(e_L3 + e_LK3)
print(f'  cubic: c = {sp.factor(c_tot)} (expected (D-2) kappa/4: {sp.simplify(c_tot - (Ds - 2) * kap / 4) == 0}); '
      f'leftover sigma (d phi)^2 = {e_tot} (expected 0)')
print(f'  negative control, kinetic coupling kappa~ instead of kappa: leftover = '
      f'{sp.factor(e_L3 + e_LK3.subs(kap, kt))}')
# quartic: basis P = sigma^2 (d phi)^2, Q = phi^2 (d sigma)^2, X = sigma phi d sigma . d phi
p_ = (Ds - 2) / 4
rhs = {'P': -sp.Rational(1, 2) * p_ * (2 * p_ - 1), 'X': -p_ * (2 * p_ - 1), 'Q': -sp.Rational(1, 2) * p_ ** 2}
# kinetic quartic: -(1/2) (d phi)^2 x (1/8 D^2 - 1/4 D - 1/2 D + 1) sigma^2
kin4 = -sp.Rational(1, 2) * (Ds ** 2 / 8 - Ds / 4 - Ds / 2 + 1)
# CC quartic: -(D-2)/(8(D-1)) phi^2 [A_ssig sigma d^2 sigma + A_gsig (d sigma)^2],  phi^2 sigma d^2 sigma ~ -Q - 2X
pref = -(Ds - 2) / (8 * (Ds - 1))
lhs = {'P': kin4, 'X': pref * A_ssig * (-2), 'Q': pref * (A_ssig * (-1) + A_gsig)}
print('  quartic (P, X, Q):', {k: sp.factor(lhs[k]) for k in lhs}, ' vs exp of (1+k sigma)^{(D-2)/4}:',
      {k: sp.factor(rhs[k]) for k in rhs}, ' agree:', all(sp.simplify(lhs[k] - rhs[k]) == 0 for k in lhs))

# ============================================================================
# (P5) finite-dimensional model: diagram definitions, definition sign, frame map
# ============================================================================
print('\n== (P5) finite-dimensional model for A (13), A (14) = B (13) ==')
rq = random.Random(7)


def rmat(n, m, sym=False):
    M_ = sp.Matrix(n, m, lambda i, j: sp.Rational(rq.randint(-6, 6), rq.randint(1, 4)))
    if sym:
        M_ = (M_ + M_.T) / 2
    return M_


n, m = 2, 2
K = rmat(n, n, True) + 5 * sp.eye(n)      # scalar kinetic matrix (S0 = 1/2 phi.K.phi)
Gm = rmat(m, m, True) + 5 * sp.eye(m)     # graviton kinetic matrix
V = [rmat(n, n, True) for _ in range(m)]  # cubic: g sum_b h_b Phi.V_b.Phi
W = [[None] * m for _ in range(m)]
for b in range(m):
    for c in range(b, m):
        W[b][c] = W[c][b] = rmat(n, n, True)  # quartic: lam sum_bc h_b h_c Phi.W_bc.Phi
g_, lam = sp.symbols('g lambda')
Phi = sp.Matrix(sp.symbols('Phi0:%d' % n))
# Hessian of S w.r.t. the quantum fields (phi, h) at phi = 0, h = 0, background Phi
Hess = sp.zeros(n + m, n + m)
Hess[:n, :n] = K
for b in range(m):
    col = 2 * g_ * V[b] * Phi
    for i in range(n):
        Hess[i, n + b] = Hess[n + b, i] = col[i]
    for c in range(m):
        Hess[n + b, n + c] = Gm[b, c] + 2 * lam * (Phi.T * W[b][c] * Phi)[0, 0]
# i Gamma_1 = -(1/2) ln det(-i S'') = -(1/2) ln det S'' + const; expand to O(Phi^2), O(g^2), O(lam)
eps = sp.symbols('eps')
Hs = Hess.subs({g_: eps * g_, lam: eps ** 2 * lam})
logdet = sp.log(Hs.det())
iG1 = -sp.Rational(1, 2) * sp.series(logdet, eps, 0, 3).removeO()
iG1 = sp.expand(iG1.subs(eps, 1))
hessM = sp.Matrix(n, n, lambda i, j: sp.diff(iG1, Phi[i], Phi[j]).subs({p: 0 for p in Phi}))
# diagram formulas with <phi phi> = i K^{-1}, <h h> = i G^{-1}
Pphi, Ph = sp.I * K.inv(), sp.I * Gm.inv()
diag3 = sp.zeros(n, n)
diag4 = sp.zeros(n, n)
for i in range(n):
    for j in range(n):
        # <i E_i i E_j>, E_i = dS3/dPhi_i on quantum fields = 2 g sum_b h_b (V_b phi)_i
        diag3[i, j] = sp.I * sp.I * 4 * g_ ** 2 * sum(Ph[b, c] * (V[b] * Pphi * V[c].T)[i, j]
                                                     for b in range(m) for c in range(m))
        # <i d^2 S4/dPhi_i dPhi_j> = i lam sum_bc <h_b h_c> 2 (W_bc)_ij
        diag4[i, j] = sp.I * lam * sum(Ph[b, c] * 2 * W[b][c][i, j] for b in range(m) for c in range(m))
ok_sign = sp.simplify(hessM - (diag3 + diag4)) == sp.zeros(n, n)
ok_opp = sp.simplify(hessM + (diag3 + diag4)) == sp.zeros(n, n)
print(f'  -iM^2 := d^2(i Gamma_1)/dPhi dPhi  ==  <i dS3 i dS3>_0 + <i d^2 S4>_0 : {ok_sign}')
print(f'  opposite convention (Gamma = S + 1/2 Phi M^2 Phi, i.e. +iM^2 = d^2 i Gamma_1) would need hess = -(diagrams): {ok_opp}')
# frame map: Phi = L Phi~ (L diagonal, field independent), quantum fields rescaled alike
L = sp.diag(*[sp.Rational(rq.randint(1, 5), rq.randint(1, 3)) for _ in range(n)])
Phit = sp.Matrix(sp.symbols('Pt0:%d' % n))
iG1_t = iG1.subs({Phi[i]: (L * Phit)[i] for i in range(n)}, simultaneous=True)
hess_t = sp.Matrix(n, n, lambda i, j: sp.diff(iG1_t, Phit[i], Phit[j]).subs({p: 0 for p in Phit}))
print(f'  Gamma~[Phi~] = Gamma[L Phi~]  ->  M~^2 = L M^2 L : {sp.simplify(hess_t - L * hessM * L) == sp.zeros(n, n)}')

# ============================================================================
# (P6) effective equations in the two frames, C (57), cosmic-time operators
# ============================================================================
print('\n== (P6) tree identity, printed curvature term, kernel map, mode operators ==')
a, H = sp.symbols('a H', positive=True)
f = sp.Function('f')(a)          # time dependence through a (d_eta = H a^2 d_a)
d_eta = lambda F: H * a ** 2 * sp.diff(F, a)
F = a ** (1 - Ds / 2) * f
lhs_tree = -d_eta(a ** (Ds - 2) * d_eta(F)) - Ds * (Ds - 2) * H ** 2 * a ** Ds / 4 * F
rhs_tree = a ** (Ds / 2 - 1) * (-d_eta(d_eta(f)))
print(f'  time part of [d(a^(D-2) d) - D(D-2)H^2 a^D/4](a^(1-D/2) f) - a^(D/2-1) d^2 f = '
      f'{sp.simplify(sp.powsimp(sp.expand(lhs_tree - rhs_tree), force=True))}  (symbolic D)')
lhs_pr = (-d_eta(a ** 2 * d_eta(a ** -1 * f)) - sp.Rational(1, 6) * 12 * H ** 2 * a ** -1 * f).subs(Ds, 4)
rhs_4 = a * (-d_eta(d_eta(f)))
print(f'  printed A (2)/B (1) curvature term -(1/6) R phi (no sqrt(-g)), D=4: residual = '
      f'{sp.factor(sp.simplify(lhs_pr - rhs_4))}')
ap = sp.symbols("a'", positive=True)
Mt, ft = sp.symbols('Mtilde phitilde')
kern = (a * ap) ** (Ds / 2 - 1) * Mt * ap ** (1 - Ds / 2) * ft      # M^2(x;x') phi(x') with phi' = a'^(1-D/2) phi~'
print(f'  kernel term with M^2 = (aa\')^(D/2-1) M~^2: M^2 phi\' / (a^(D/2-1) M~^2 phi~\') = '
      f'{sp.simplify(sp.powsimp(kern / (a ** (Ds / 2 - 1) * Mt * ft), force=True))}')
print(f'  C (57): exponent of a in phi = a^(1-D/2) phi~ at D = 4: {(1 - Ds / 2).subs(Ds, 4)}')
t = sp.symbols('t', real=True)
kk = sp.symbols('k', positive=True)
A_t = sp.exp(H * t)
ut = sp.Function('ut')(t)
dEta = lambda F_: A_t * sp.diff(F_, t)            # d_eta = a d_t
op_resc = -dEta(dEta(ut)) - kk ** 2 * ut           # d^2 acting on ut e^{ikx}
op_resc_t = sp.simplify(op_resc / (-A_t ** 2))
u = ut / A_t
op_phys = -dEta(A_t ** 2 * dEta(u)) - A_t ** 2 * kk ** 2 * u - 2 * H ** 2 * A_t ** 4 * u
print(f'  rescaled: d^2 -> -a^2 [{sp.simplify(sp.expand(op_resc_t))}]')
print(f'  physical operator on u = ut/a equals a x rescaled operator on ut: {sp.simplify(op_phys - A_t * op_resc) == 0}')
uu = sp.Function('u')(t)
op_phys_u = sp.expand(sp.simplify((-dEta(A_t ** 2 * dEta(uu)) - A_t ** 2 * kk ** 2 * uu - 2 * H ** 2 * A_t ** 4 * uu) / (-A_t ** 4)))
print(f'  physical: [d(a^2 d) - 2H^2 a^4] -> -a^4 [{op_phys_u}]')

# ============================================================================
# (P7) A (1), literature statement
# ============================================================================
print('\n== (P7) A (1) ==')
G, epsr = sp.symbols('G epsilon', positive=True)
et_ = sp.symbols('eta_c', real=True)
um = H / sp.sqrt(2 * kk ** 3) * (1 + sp.I * kk * et_) * sp.exp(-sp.I * kk * et_)
u2 = sp.limit(sp.simplify(um * sp.conjugate(um)), et_, 0)
print(f'  |u|^2 -> {u2};  Delta_h^2 = (k^3/2pi^2) 64 pi G |u|^2 -> {sp.simplify(kk ** 3 / (2 * sp.pi ** 2) * 64 * sp.pi * G * u2)}')
print(f'  with |v|^2 -> H^2/(2k^3 eps): Delta_R^2 -> {sp.simplify(kk ** 3 / (2 * sp.pi ** 2) * 4 * sp.pi * G * H ** 2 / (2 * kk ** 3 * epsr))}')
print(f'\ntotal runtime {time.time() - T0:.1f} s')
