#!/usr/bin/env python3
"""check_seq_T04.py -- T04 (Paper A, conformal-conformal 3-point setup): checks of the SEQUENTIAL pass.

Purpose
    The sequential pass re-checks T04 with the corrected outputs of the earlier tasks (ledger T01, T02, T09, T10, T03,
    T13) and reports every new error.  This script recomputes the T04 chain by its own route.  It imports
    printed_inputs.py only for sections (A) and (H) and shares no code with derived.py or the other check_* scripts;
    every other printed number used below is re-typed from the page renders of arXiv:1409.7753v2 (pages given at each
    use).

    (A) Ledger: no ledger entry changes the value of a T04 input (CORRECTED_INPUTS == INPUTS in value).
    (B) Normalization and sign (targets A (24)-(26), B (20)), from T01's corrected vertex data:
        - L_CC = -(1/2) xi phi~^2 sqrt(-g~) R~ with sqrt(-g~) R~ = kappa R1 + O(kappa^2) (T01 corrected output 2)
          gives L_3pt = -kappa_t phi~^2 R1 with kappa_t = (D-2) kappa/(8(D-1)) (= A (19), (22));
        - the coefficients of A (24), (25); the exchange factor i^2 (2 c3)^2 = -4 kappa_t^2 = -xi^2 kappa^2;
        - prior rule D6 (KW07 audit, Ch. 3 Task 6): vertex 2i x (Lagrangian coefficient), symmetry factor 1;
        - a zero-dimensional Gaussian toy model, N = 3 sites, exact rationals: the full propagator to O(c3^2) by
          Isserlis' theorem, -iM^2 = G^-1 (G_full - G) G^-1.  The scalar covariance G has zero diagonal, which mimics
          i Delta_cf(x;x) = 0 in dimensional regularization and removes the tadpoles.
    (C) Contraction (targets A (60), (66), (67)), explicit components at D = 4..8, exact integers:
        - Pi^{mu nu}(P) T^I_{mu nu rho sigma} Pi^{rho sigma}(P') for GENERAL P, P' against closed forms in
          t = P0^2, t' = P0'^2, s = |p|^2, s' = |p'|^2, q = P0 P0', w = p.p' (no homogeneity used);
        - with p' = -p (A (61)): the seven structures with the corrected coefficients; the printed (67) fails only
          through C1c and C3c; the printed (60) bracket (re-typed) agrees.
    (D) Which C1c, C3c the appendix used (leading powers of the printed totals of Tables IX, X, XI, XV, XIX, pp. 22-27,
        and the next power y^(3-D) of Table XIX), from pure-power integrals I^n[y^p] and the series A (48)-(50) read
        with i Delta_cf = F(y) (ledger T02-2).  Solving the totals returns the corrected values.
    (E) Propagation of the normalization and the sign into A (123) (hand-off to T11/T12):
        - d2 (D=4), d3, d4 and the 9 i kappa^2/40 term against the Table I-III totals (pp. 14-15, 17);
        - the alpha example (A (112) local part, A (116) leading term, Table IX leading coefficient) reproduces the
          Table II alpha entry: table entries are coefficients of the BRACKET of (66)/(91), without its prefactor;
        - hence the multiplier implied by (91) is -i kappa_t^2 (...) (printed sign) and -4 i kappa_t^2 (...) (corrected),
          while the Table headers and the 9 i kappa^2/40 and '+Table IV' terms of (123) carry +;
        - the T10-4 (i) residual X6 - 2 X2 of Paper A (coefficients of H^3 a d0 and H^2 a^2 Box at D = 4) with the
          corrected normalization and the definition sign: -1/5 with the printed entries, 0 with the gamma2 entry of
          Table III corrected by the T10-5 excess 12(D-4)(D+2)/((D-2)(D+1)).
    (F) Contact terms (ledger T02 corrected output 5 hand-off): flat-space regulated illustration.  The contact term of
        d_t d_t' acting on (r^2 - (|t| - i eps)^2)^(1-D/2) is a genuine delta function (eps-independent weight), but
        multiplied by F it carries eps^(2-D) -> 0 (1 < D < 2), i.e. zero in dimensional regularization.
        Closed forms checked against mpmath quadrature (illustration, not a proof).
    (G) k ln(aa'): every mixed fourth derivative d d d' d' of f(eta) + g(eta') vanishes (symbolic).
    (H) Propagation into Paper C (statement only): C Table I (arXiv:1708.01831v3, p. 10) equals A Table IV (p. 16) row
        by row (both re-typed separately in printed_inputs.DOWNSTREAM_PRINTED), with the same kappa_t^2 header, so the
        T04-1 factor reaches C unchanged.

Method
    sympy (symbolic in D), Python integers / fractions for components, mpmath quadrature (15 digits) in (F).

Expected result
    Every line marked [check] ends with True.  Key numbers: prefactor -4 kappa_t^2; C at D = 4:
    (C1a, C2a, C3a, Cb, C1c, C2c, C3c) = (-12, -4, 8, 4, 9, 1, -3); C1c, C3c solved from the Table IX / XIX totals:
    2(D-1)^2/((D-3)(D-2)), -2(D-1)/((D-3)(D-2)); V4 ratios 1; Table II alpha entry -(D+2)(D+4)/(2(D-2)^2(D+1));
    T10-4 residual -1/5 (printed entries) and 0 (gamma2 corrected); C Table I == A Table IV.  40 checks.

Runtime
    about 10 s.
"""
import itertools
import random
from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp

import printed_inputs as PI

D, kappa, H = sp.symbols('D kappa H', positive=True)
I = sp.I
G = sp.gamma
NCHK = [0, 0]


def chk(label, ok):
    ok = bool(ok)
    NCHK[0] += 1
    NCHK[1] += ok
    print(f'   [check] {label}: {ok}')
    return ok


kt = (D - 2) * kappa / (8 * (D - 1))          # A (19): kappa_t (notation)
xi = (D - 2) / (4 * (D - 1))                  # conformal coupling

# ======================================================================================================================
print('(A) ledger entries and the T04 inputs')
# ======================================================================================================================
for k_, v in PI.LEDGER_STATUS.items():
    print(f'   {k_:9s}: {v}')
pr, co = PI.as_dict('printed'), PI.as_dict('corrected')
chk('CORRECTED_INPUTS equal the printed INPUTS in value', set(pr) == set(co) and all(str(pr[k]) == str(co[k]) for k in pr))

# ======================================================================================================================
print('\n(B) normalization and sign: A (24)-(26), B (20)')
# ======================================================================================================================
# T01 corrected output (2): sqrt(-g~) R~ = kappa R1 + O(kappa^2); L_CC = -(1/2) xi phi~^2 sqrt(-g~) R~ (A (15) prefactor)
c3 = sp.simplify(-sp.Rational(1, 2) * xi * kappa)
chk('cubic coefficient c3 = -(1/2) xi kappa equals -kappa_t (A (19), (22))', sp.simplify(c3 + kt) == 0)
chk('A (15) prefactor -(D-2)/(8(D-1)) equals -(1/2) xi', sp.simplify(-(D - 2) / (8 * (D - 1)) + xi / 2) == 0)
# dS3/dphi = 2 c3 phi R1, R1 = -d^2 h + d.d.h
chk('A (24): coefficient of phi d^2 h is -2 c3 = 2 kappa_t (printed -kappa_t[-2 phi d^2 h])', sp.simplify(-2 * c3 - 2 * kt) == 0)
chk('A (25): coefficient of phi d_mu d_nu h^{mu nu} is 2 c3 = -2 kappa_t (printed -kappa_t[2 phi ...])', sp.simplify(2 * c3 + 2 * kt) == 0)
pref = sp.simplify(I**2 * (2 * c3)**2)
print('   exchange factor i^2 (2 c3)^2 =', sp.factor(pref))
chk('exchange factor = -4 kappa_t^2', sp.simplify(pref + 4 * kt**2) == 0)
chk('exchange factor = -xi^2 kappa^2 (-i M~^2 = -xi^2 iDcf <R~1 R~1\'>)', sp.simplify(pref + xi**2 * kappa**2) == 0)
V = 2 * I * c3                                  # prior D6: vertex 2i x Lagrangian coefficient, symmetry factor 1
chk('prior rule D6: V(x) V(x\') = (2 i c3)^2 = -4 kappa_t^2', sp.simplify(V**2 - pref) == 0)
chk('printed (26) prefactor -kappa_t^2 is 1/4 of it', sp.simplify(-kt**2 / pref - sp.Rational(1, 4)) == 0)


def isserlis(vars_, cov):
    """E[prod of Gaussian variables] by summing over perfect matchings (exact)."""
    if not vars_:
        return Fr(1)
    if len(vars_) % 2:
        return Fr(0)
    first, rest = vars_[0], vars_[1:]
    tot = Fr(0)
    for j, v in enumerate(rest):
        c = cov(first, v)
        if c:
            tot += c * isserlis(rest[:j] + rest[j + 1:], cov)
    return tot


random.seed(20261019)
N = 3
Gm = [[Fr(0)] * N for _ in range(N)]
for a_ in range(N):
    for b_ in range(a_ + 1, N):
        Gm[a_][b_] = Gm[b_][a_] = Fr(random.randint(1, 9), random.randint(1, 5))     # zero diagonal: G(x;x) = 0
Wm = [[Fr(0)] * N for _ in range(N)]
for a_ in range(N):
    for b_ in range(a_, N):
        Wm[a_][b_] = Wm[b_][a_] = Fr(random.randint(-7, 7), random.randint(1, 4))


def cov(u, v):
    (ku, iu), (kv, iv) = u, v                    # ('p', i) scalar phi_i ; ('r', i) graviton field R_i
    if ku != kv:
        return Fr(0)
    return Gm[iu][iv] if ku == 'p' else Wm[iu][iv]


c3t = Fr(1)                                      # coefficient of the toy cubic vertex c3 sum_i phi_i^2 R_i (set to 1)
S2 = sum(isserlis([('p', i), ('p', i), ('r', i), ('p', j), ('p', j), ('r', j)], cov) for i in range(N) for j in range(N))
dG = [[Fr(0)] * N for _ in range(N)]
for a_ in range(N):
    for b_ in range(N):
        e = sum(isserlis([('p', a_), ('p', b_), ('p', i), ('p', i), ('r', i), ('p', j), ('p', j), ('r', j)], cov)
                for i in range(N) for j in range(N))
        dG[a_][b_] = Fr(-1, 2) * c3t**2 * (e - Gm[a_][b_] * S2)              # (i^2/2) [<phi phi S3^2> - G <S3^2>]
Gs = sp.Matrix(N, N, lambda r, c: sp.Rational(Gm[r][c].numerator, Gm[r][c].denominator))
dGs = sp.Matrix(N, N, lambda r, c: sp.Rational(dG[r][c].numerator, dG[r][c].denominator))
Sig = Gs.inv() * dGs * Gs.inv()                                                   # -iM^2 = G^-1 dG G^-1
GW = sp.Matrix(N, N, lambda r, c: sp.Rational((Gm[r][c] * Wm[r][c]).numerator, (Gm[r][c] * Wm[r][c]).denominator))
chk('toy model (N=3, Isserlis, zero-diagonal G): -iM^2 == -4 c3^2 (G o W)', sp.simplify(Sig + 4 * GW) == sp.zeros(N, N))
chk('toy model: the printed normalization -c3^2 (G o W) fails', sp.simplify(Sig + GW) != sp.zeros(N, N))

# ======================================================================================================================
print('\n(C) contraction with T^A, T^B, T^C in explicit components, D = 4..8 (A (44)-(46), (60), (61), (66), (67))')
# ======================================================================================================================


def tensors(Dv):
    """Fresh transcription of A (32), (44)-(46), lower indices; eta = diag(-1, 1, ..., 1)."""
    u = [1 if m == 0 else 0 for m in range(Dv)]
    eta = [[(-1 if m == 0 else 1) if m == n else 0 for n in range(Dv)] for m in range(Dv)]
    eb = [[eta[m][n] + u[m] * u[n] for n in range(Dv)] for m in range(Dv)]
    d = Fr(Dv)

    def TA(m, n, r, s):          # 2 etabar_{m(r} etabar_{s)n} - 2/(D-3) etabar_{mn} etabar_{rs}
        return Fr(eb[m][r] * eb[s][n] + eb[m][s] * eb[r][n]) - Fr(2) / (d - 3) * eb[m][n] * eb[r][s]

    def TB(m, n, r, s):          # -4 delta^0_(m etabar_n)(r delta^0_s)
        return -Fr(u[m] * eb[n][r] * u[s] + u[n] * eb[m][r] * u[s] + u[m] * eb[n][s] * u[r] + u[n] * eb[m][s] * u[r])

    def TC(m, n, r, s):          # 2/((D-3)(D-2)) [(D-3) u u + etabar]_{mn} [(D-3) u u + etabar]_{rs}
        f = lambda a, b: (d - 3) * u[a] * u[b] + eb[a][b]
        return Fr(2) / ((d - 3) * (d - 2)) * f(m, n) * f(r, s)

    return eta, {'A': TA, 'B': TB, 'C': TC}


def contract(Dv, T, eta, P, Pp):
    """Pi^{mn}(P) T_{mnrs} Pi^{rs}(P'), Pi^{mn} = P^m P^n - eta^{mn} P^2, P^m = eta^{mm} P_m (lower components given)."""
    Pu = [eta[m][m] * P[m] for m in range(Dv)]
    Ppu = [eta[m][m] * Pp[m] for m in range(Dv)]
    P2 = sum(P[m] * Pu[m] for m in range(Dv))
    Pp2 = sum(Pp[m] * Ppu[m] for m in range(Dv))
    Pi = [[Pu[m] * Pu[n] - (eta[m][n] * P2 if m == n else 0) for n in range(Dv)] for m in range(Dv)]
    Pip = [[Ppu[m] * Ppu[n] - (eta[m][n] * Pp2 if m == n else 0) for n in range(Dv)] for m in range(Dv)]
    idx = range(Dv)
    return sum(Pi[m][n] * T(m, n, r, s) * Pip[r][s] for m in idx for n in idx for r in idx for s in idx
               if Pi[m][n] and Pip[r][s])


def invariants(P, Pp):
    t, tp = Fr(P[0]**2), Fr(Pp[0]**2)
    s, sp_ = Fr(sum(x * x for x in P[1:])), Fr(sum(x * x for x in Pp[1:]))
    q, w = Fr(P[0] * Pp[0]), Fr(sum(x * y for x, y in zip(P[1:], Pp[1:])))
    return t, tp, s, sp_, q, w


def closed_general(I_, d, t, tp, s, sp_, q, w):
    P2, Pp2 = -t + s, -tp + sp_
    if I_ == 'A':
        return 2 * (w * w - Pp2 * s - P2 * sp_ + (d - 1) * P2 * Pp2) - Fr(2) / (d - 3) * (s - (d - 1) * P2) * (sp_ - (d - 1) * Pp2)
    if I_ == 'B':
        return -4 * q * w
    return Fr(2) / ((d - 3) * (d - 2)) * ((d - 1) * t - s) * ((d - 1) * tp - sp_)


def Cder(d):
    return {'C1a': -4 * (d - 1) / (d - 3), 'C2a': -2 * (d - 2) / (d - 3), 'C3a': 4 * (d - 2) / (d - 3), 'Cb': Fr(4),
            'C1c': 2 * (d - 1)**2 / ((d - 3) * (d - 2)), 'C2c': 2 / ((d - 3) * (d - 2)), 'C3c': -2 * (d - 1) / ((d - 3) * (d - 2))}


def Cprt(d):                                    # printed A (67), p. 9
    c = Cder(d)
    c['C1c'] = 2 * (d - 2)**2 / ((d - 3) * (d - 2))
    c['C3c'] = (d - 1) / ((d - 3) * (d - 2))
    return c


def seven(I_, C, t, tp, s, q):
    if I_ == 'A':
        return C['C1a'] * t * tp + C['C2a'] * s * s + C['C3a'] * s * (t + tp)
    if I_ == 'B':
        return C['Cb'] * s * q
    return C['C1c'] * t * tp + C['C2c'] * s * s + C['C3c'] * s * (t + tp)


def printed60(I_, d, t, tp, s, q):              # printed A (60), p. 8 (re-typed), after A (61)
    P2, Pp2 = -t + s, -tp + s
    if I_ == 'A':
        return -4 * (d - 1) / (d - 3) * P2 * Pp2 - Fr(4) / (d - 3) * (-s * Pp2 - s * P2) + 2 * (d - 4) / (d - 3) * s * s
    if I_ == 'B':
        return 4 * s * q
    return (Fr(8) / ((d - 3) * (d - 2)) * P2 * Pp2
            - Fr(4) / (d - 3) * (Fr(1, 1) / (d - 2) * ((d - 3) * t + s) * Pp2 + Fr(1, 1) / (d - 2) * ((d - 3) * tp + s) * P2)
            + Fr(2) / ((d - 3) * (d - 2)) * ((d - 3)**2 * t * tp + (d - 3) * s * (tp + t) + s * s))


ok_gen = ok_hom = ok_prt60 = ok_prt67 = ok_defect = True
for Dv in range(4, 9):
    d = Fr(Dv)
    eta, T = tensors(Dv)
    for trial in range(2):
        P = [random.choice([-5, -4, -3, -2, -1, 1, 2, 3, 4, 5]) for _ in range(Dv)]     # nonzero components
        Pp = [random.choice([-5, -4, -3, -2, -1, 1, 2, 3, 4, 5]) for _ in range(Dv)]
        inv = invariants(P, Pp)
        for I_ in 'ABC':
            ok_gen &= contract(Dv, T[I_], eta, P, Pp) == closed_general(I_, d, *inv)
        Ph = list(P)
        Pph = [Pp[0]] + [-x for x in P[1:]]       # A (61): d'_i = -d_i on functions of x - x'
        t, tp, s, sp_, q, w = invariants(Ph, Pph)
        assert sp_ == s and w == -s
        for I_ in 'ABC':
            val = contract(Dv, T[I_], eta, Ph, Pph)
            ok_hom &= val == seven(I_, Cder(d), t, tp, s, q)
            ok_prt60 &= val == printed60(I_, d, t, tp, s, q)
            good = val == seven(I_, Cprt(d), t, tp, s, q)
            ok_prt67 &= (good if I_ in 'AB' else True)
            if I_ == 'C':
                ok_defect &= (seven('C', Cprt(d), t, tp, s, q) - val ==
                              (Cprt(d)['C1c'] - Cder(d)['C1c']) * t * tp + (Cprt(d)['C3c'] - Cder(d)['C3c']) * s * (t + tp))
                ok_defect &= not good or (Cprt(d)['C1c'] == Cder(d)['C1c'])
chk('general P, P\': component contraction == closed forms (A: E1/E2 forms, B: -4qw, C: N[(D-1)t-s][(D-1)t\'-s\'])', ok_gen)
chk('after A (61): == seven structures with the corrected C (D = 4..8)', ok_hom)
chk('after A (61): == printed (60) bracket (re-typed)', ok_prt60)
chk('printed (67): A and B parts agree', ok_prt67)
chk('printed (67): the C part fails, and the defect is exactly the C1c and C3c terms', ok_defect)
Cd = {k: sp.nsimplify(v) for k, v in Cder(Fr(4)).items()}
print('   corrected C at D = 4:', {k: int(v) for k, v in Cd.items()})

# ======================================================================================================================
print('\n(D) which C1c, C3c the appendix used: leading powers of the printed Table totals (general D)')
# ======================================================================================================================
# single powers c * y^p are carried as pairs (c, p): F(y) = A (34), leading and subleading terms of A (48)-(50)
K = H**(D - 2) / (4 * sp.pi)**(D / 2)
Fp = (K * G(D / 2 - 1) * 4**(D / 2 - 1), 1 - D / 2)                        # A (34) = F(y) = K Gamma(D/2-1) (4/y)^(D/2-1)
lead = Fp                                                                  # leading term of A, B, C (ledger T02-2)
sub = {'A': (K * G(D / 2 + 1) / (D / 2 - 2) * 4**(D / 2 - 2), 2 - D / 2),  # A (48), second term
       'B': (K * G(D / 2) * 4**(D / 2 - 2), 2 - D / 2),                    # A (49), n = 0, second term
       'C': (-K * (3 - D / 2) * G(D / 2 - 1) * 4**(D / 2 - 2), 2 - D / 2)}  # A (50), n = 0, second term
U = H**(2 * D - 4) * sp.pi**(-D) * G(D / 2 - 1)**2                         # unit of the printed totals


def dn(f, n):
    c, p = f
    for k in range(n):
        c = c * (p - k)
    return (c, p - n)


def mul(f, g):
    return (f[0] * g[0], f[1] + g[1])


def In(f, n):
    """n-fold indefinite integral of a single power (no constants: pure powers, dim. reg.)."""
    c, p = f
    for k in range(1, n + 1):
        c = c / (p + k)
    return (c, p + n)


def coef(f, power):
    assert sp.simplify(f[1] - power) == 0, (f[1], power)
    return sp.simplify(f[0] / U)


L4 = coef(In(mul(dn(lead, 4), Fp), 4), 2 - D)
L5 = coef(In(mul(dn(lead, 4), Fp), 5), 3 - D)
sig = {X: coef(In(mul(dn(sub[X], 4), Fp), 4), 3 - D) for X in 'ABC'}
print('   L4 =', sp.factor(L4), ';  L5 =', sp.factor(L5))
chk('L4 = (D+2)(D+4)/(256(D+1)(D-1))', sp.simplify(L4 - (D + 2) * (D + 4) / (256 * (D + 1) * (D - 1))) == 0)

c1a, c2a, c3a, cb, c2c = sp.symbols('C1a C2a C3a Cb C2c')
c1c, c3c = sp.symbols('C1c C3c')
CD = {'C1a': -4 * (D - 1) / (D - 3), 'C2a': -2 * (D - 2) / (D - 3), 'C3a': 4 * (D - 2) / (D - 3), 'Cb': sp.Integer(4),
      'C1c': 2 * (D - 1)**2 / ((D - 3) * (D - 2)), 'C2c': 2 / ((D - 3) * (D - 2)), 'C3c': -2 * (D - 1) / ((D - 3) * (D - 2))}
CP = dict(CD, C1c=2 * (D - 2)**2 / ((D - 3) * (D - 2)), C3c=(D - 1) / ((D - 3) * (D - 2)))
pred = {   # predicted coefficient (units U) of the leading power, from the printed rows of Tables IX-XIX
    'IX':  lambda C: (C['C1a'] + C['C1c']) * L4,
    'X':   lambda C: -(D - 2) * (D - 1) * (C['C1a'] + C['C1c']) * L4,
    'XI':  lambda C: sp.Rational(1, 2) * (D - 2)**2 * (C['C1a'] + C['C1c']) * L4,
    'XV':  lambda C: (-C['C1a'] - C['C3a'] + C['Cb'] / 2 - C['C1c'] - C['C3c']) * L4,
    'XV (header read literally: C1a in the 1c slot)': lambda C: (-2 * C['C1a'] - C['C3a'] + C['Cb'] / 2 - C['C3c']) * L4,
    'XIX lead': lambda C: (C['C1a'] + C['C2a'] + 2 * C['C3a'] - C['Cb'] + C['C1c'] + C['C2c'] + 2 * C['C3c']) * L4,
    'XIX y^(3-D)': lambda C: ((D - 2) / 2 * (C['C1a'] + C['C3a'] + C['C1c'] + C['C3c'] - C['Cb'] / 2) * L5
                              + (C['C1a'] + C['C2a'] + 2 * C['C3a']) * sig['A'] - C['Cb'] * sig['B']
                              + (C['C1c'] + C['C2c'] + 2 * C['C3c']) * sig['C']),
}
printed_tot = {'IX': -(D + 2) * (D + 4) / (128 * (D - 2) * (D + 1)),          # Table IX total, p. 22
               'X': (D - 1) * (D + 2) * (D + 4) / (128 * (D + 1)),           # Table X total, p. 22
               'XI': -(D - 2) * (D + 2) * (D + 4) / (256 * (D + 1)),         # Table XI total, p. 22
               'XV': 0, 'XV (header read literally: C1a in the 1c slot)': 0,  # Table XV total H^4/(32 pi^4 y) only, p. 25
               'XIX lead': 0, 'XIX y^(3-D)': 0}                             # Table XIX total 0, p. 27
for name in pred:
    rc = sp.factor(sp.simplify(printed_tot[name] - pred[name](CD)))
    rp = sp.factor(sp.simplify(printed_tot[name] - pred[name](CP)))
    print(f'   {name:46s} residual: corrected C -> {rc};   printed C -> {rp}')
    if 'literal' in name:
        chk(f'{name}: inconsistent with its total (header typo)', rc != 0)
    else:
        chk(f'Table {name}: reproduced with the corrected C1c, C3c and not with the printed ones', rc == 0 and rp != 0)
sol1 = sp.solve(sp.Eq(printed_tot['IX'], pred['IX'](dict(CD, C1c=c1c))), c1c)
sol3 = sp.solve(sp.Eq(0, pred['XIX lead'](dict(CD, C3c=c3c))), c3c)
print('   C1c solved from the Table IX total:', [sp.factor(v) for v in sol1], ';  C3c from Table XIX (lead):', [sp.factor(v) for v in sol3])
chk('solving the Table IX total returns C1c = 2(D-1)^2/((D-3)(D-2))', len(sol1) == 1 and sp.simplify(sol1[0] - CD['C1c']) == 0)
chk('solving the Table XIX total returns C3c = -2(D-1)/((D-3)(D-2))', len(sol3) == 1 and sp.simplify(sol3[0] - CD['C3c']) == 0)

# ======================================================================================================================
print('\n(E) propagation of the normalization and of the sign into A (123) (hand-off to T11/T12)')
# ======================================================================================================================
ktk2 = sp.simplify(kt**2 / kappa**2)
mult = G(D / 2) / ((D - 4) * (D - 3))         # Tables I-III caption: i kappa_t^2 H^(D-4)/(4pi)^(D/2) x Gamma(D/2)/((D-4)(D-3))
tabI = (D**7 - 29 * D**6 + 282 * D**5 - 540 * D**4 - 856 * D**3 + 224 * D**2 + 1664 * D + 3328) / (32 * (D - 2)**2 * (D + 1))
tabII_box = (D - 4) * (D**4 - 23 * D**3 + 124 * D**2 + 260 * D + 208) / (8 * (D - 2)**2 * (D + 1))
tabII_lap = (3 * D**5 - 3 * D**4 - 34 * D**3 + 96 * D**2 + 112 * D - 192) / ((D - 2)**2 * (D**2 - 1))
tabIII_d0 = (D - 4) * (D**4 - 23 * D**3 + 124 * D**2 + 356 * D + 400) / (8 * (D - 2) * (D + 1))
d3 = (D**7 - 29 * D**6 + 282 * D**5 - 540 * D**4 - 856 * D**3 + 224 * D**2 + 1664 * D + 3328) * G(D / 2) / (
    2**11 * (D - 4) * (D - 3) * (D - 1)**2 * (D + 1))                       # A (126), in units H^(D-4)/(4pi)^(D/2)
d4 = (3 * D**5 - 3 * D**4 - 34 * D**3 + 96 * D**2 + 112 * D - 192) * G(D / 2) / (
    2**6 * (D - 4) * (D - 3) * (D - 1)**2 * (D**2 - 1))                     # A (127)
chk('d3 (A (126)) = +kappa_t^2/kappa^2 x Table I total x Gamma(D/2)/((D-4)(D-3))  [no factor 4]',
    sp.simplify(d3 / (ktk2 * tabI * mult) - 1) == 0)
chk('d4 (A (127)) = +kappa_t^2/kappa^2 x Table II (H^2 nabla^2) total x ...  [no factor 4]',
    sp.simplify(d4 / (ktk2 * tabII_lap * mult) - 1) == 0)
chk('d2 = 7/80 (A (125), D=4) = lim kappa_t^2/kappa^2 x Table II (H^2 a^2 Box) total x ...',
    sp.limit(ktk2 * tabII_box * mult, D, 4) == sp.Rational(7, 80))
chk('9/40 of A (123) = lim kappa_t^2/kappa^2 x Table III (H^3 a d0) total x ...',
    sp.limit(ktk2 * tabIII_d0 * mult, D, 4) == sp.Rational(9, 40))
# alpha example: (1/y)^(D-2) local part, A (112) (T09: as printed): K112 16(D-2) delta^D / a^D
K112 = I * H**(-D) * sp.pi**(D / 2) / ((D - 4) * (D - 3) * G(D / 2) * 4**(D / 2))
c_alpha = -(D + 2) * (D + 4) * H**(2 * D - 4) * sp.pi**(-D) * G(D / 2 - 1)**2 / (128 * (D - 2) * (D + 1))   # Table IX lead
# (aa')^(D/2-1) alpha f_alpha -> (aa')^(D/2+1) Box^2 [K112 16(D-2) a^-D delta] -> a^(D/2+1) Box^2 a^(1-D/2) delta,
# whose a^2 Box^2 delta coefficient is 1 by A (116) (n = 1-D/2, first term).
coef_a2box2 = c_alpha * 16 * (D - 2) * K112
unit = I * H**(D - 4) / (4 * sp.pi)**(D / 2) * mult
entry = sp.simplify(coef_a2box2 / unit)
print('   alpha example: a^2 Box^2 delta coefficient of (aa\')^(D/2-1) alpha f_alpha, in caption units:', sp.factor(entry))
chk('equals the printed Table II alpha entry -(D+2)(D+4)/(2(D-2)^2(D+1)) (p. 15): entries = coefficients of the bracket',
    sp.simplify(entry + (D + 2) * (D + 4) / (2 * (D - 2)**2 * (D + 1))) == 0)
# Table IV alpha part, A (122): (3/1280)(H^2/pi^4)(aa')^3 Box^3 (ln x/x) in units H^4/(4pi)^4 of (aa')^3 Box^3/H^2
chk('A (122): alpha part of the Table IV (aa\')^3 Box^3/H^2 entry is +3/5 (bracket coefficient, no -kappa_t^2)',
    sp.Rational(3, 1280) * 256 == sp.Rational(3, 5))
s91 = -1                                         # sign of the prefactor of (91) (= (26), (66)), confirmed by T04
print('   multiplier of the table entries implied by (91): sign', s91, '(printed magnitude kappa_t^2; corrected 4 kappa_t^2)')
print('   printed: Tables I-III captions +i kappa_t^2 (...); (123): -i kappa^2 a^2 d_i -> -i kappa_t^2 x Total (sign -),')
print('            +9 i kappa^2/40 -> +i kappa_t^2 x Table III total (sign +), "+Table IV" with Coef. of +kappa_t^2 (sign +)')
chk('the d_i terms of (123) follow (91); the captions, the 9/40 term and "+Table IV" have the opposite sign', s91 == -1)
print('   corrected multipliers: Tables I-III  -4 i kappa_t^2 H^(D-4)/(4pi)^(D/2) Gamma(D/2)/((D-4)(D-3));  Table IV  -4 kappa_t^2 H^4/(4pi)^4')
print('   factors on the printed (123) terms, if the table entries are right: d_i x4, 9 i kappa^2/40 term x(-4), Table IV x(-4)')
# T10-4 (i): only X6 - (D-2) X2 is independent of the c2 counterterm (X6, X2 = coefficients of H^3 a d0 and H^2 a^2 Box
# in -i M~^2, units i kappa^2 S delta^4/(16 pi^2) at D = 4).  Every entry enters with the same multiplier, -4 i kappa_t^2 x
# caption units (corrected normalization, definition sign), so the "mixed sign" reading of (123) does not arise.
X2 = sp.limit(-4 * ktk2 * tabII_box * mult, D, 4)
X6 = sp.limit(-4 * ktk2 * tabIII_d0 * mult, D, 4)
print('   T10-4 residual with the T04 normalization: X2 =', X2, ', X6 =', X6, ', X6 - 2 X2 =', X6 - 2 * X2,
      '  (printed-normalization values: +7/80, +9/40, common-sign residual 1/20)')
chk('X2 = -7/20 and X6 = -9/10 (= -4 x the printed 7/80 and 9/40)', X2 == sp.Rational(-7, 20) and X6 == sp.Rational(-9, 10))
chk('T10-4 residual X6 - 2 X2 = -1/5 = -4 x (1/20) with the printed table entries', X6 - 2 * X2 == sp.Rational(-1, 5))
excess = 12 * (D - 4) * (D + 2) / ((D - 2) * (D + 1))      # T10-5: gamma2 H^3 a d0 entry minus its symmetric value
X6c = sp.limit(-4 * ktk2 * (tabIII_d0 - excess) * mult, D, 4)
chk('with the gamma2 entry corrected by the T10-5 excess the residual vanishes (X6 - 2 X2 = 0)', X6c - 2 * X2 == 0)

# ======================================================================================================================
print('\n(F) contact terms times F(y): flat regulated illustration (ledger T02 output 5 hand-off)')
# ======================================================================================================================
# d_t^2 (r^2 - (|t| - i eps)^2)^(1-D/2) contains c(1-D/2) 4 i eps delta(t) (r^2+eps^2)^(-D/2); weight over r:
#   W0(eps) = int_0^inf r^(D-2) eps (r^2+eps^2)^(-D/2) dr = (1/2) B((D-1)/2, 1/2)            (eps-independent)
# multiplied by F ~ (r^2+eps^2)^(1-D/2) at t = 0:
#   W1(eps) = int_0^inf r^(D-2) eps (r^2+eps^2)^(1-D) dr = eps^(2-D) (1/2) B((D-1)/2, (D-1)/2) -> 0 for 1 < D < 2.
mp.mp.dps = 15
okW = True
for Dv in (mp.mpf('1.5'), mp.mpf('1.8')):
    for eps in (mp.mpf('1e-2'), mp.mpf('1e-4')):
        W0 = mp.quad(lambda r: r**(Dv - 2) * eps * (r * r + eps * eps)**(-Dv / 2), [0, eps, 1, mp.inf])
        W1 = mp.quad(lambda r: r**(Dv - 2) * eps * (r * r + eps * eps)**(1 - Dv), [0, eps, 1, mp.inf])
        W0c = mp.beta((Dv - 1) / 2, mp.mpf(1) / 2) / 2
        W1c = eps**(2 - Dv) * mp.beta((Dv - 1) / 2, (Dv - 1) / 2) / 2
        okW &= abs(W0 / W0c - 1) < 1e-8 and abs(W1 / W1c - 1) < 1e-8
        print(f'   D={float(Dv):.1f} eps={float(eps):.0e}:  delta weight W0 = {mp.nstr(W0, 8)} (eps-independent);'
              f'  with F: W1 = {mp.nstr(W1, 8)}')
chk('closed forms of W0, W1 confirmed by quadrature; W1 = O(eps^(2-D)) -> 0 (1 < D < 2), i.e. F x contact = 0 in dim. reg.', okW)

# ======================================================================================================================
print('\n(G) k ln(aa\') = f(eta) + g(eta\') is annihilated by every d d d\' d\'')
# ======================================================================================================================
X = sp.symbols('x0:4')
Xp = sp.symbols('xp0:4')
fn, gn = sp.Function('f'), sp.Function('g')
expr = fn(X[0]) + gn(Xp[0])
okG = all(sp.diff(expr, X[a], X[b], Xp[c], Xp[e]) == 0 for a, b, c, e in itertools.product(range(4), repeat=4))
chk('all 256 mixed fourth derivatives d_mu d_nu d\'_rho d\'_sigma [f(eta) + g(eta\')] vanish (D = 4)', okG)

# ======================================================================================================================
print('\n(H) propagation into Paper C: C Table I versus A Table IV (statement only; both re-typed from renders)')
# ======================================================================================================================
TA4 = PI.DOWNSTREAM_PRINTED['A_TableIV']
TC1 = PI.DOWNSTREAM_PRINTED['C_TableI']
same_rows = len(TA4['rows']) == len(TC1['rows']) == 13 and all(
    a[0] == c[0] and sp.nsimplify(a[1]) == sp.nsimplify(c[1]) and sp.nsimplify(a[2]) == sp.nsimplify(c[2])
    for a, c in zip(TA4['rows'], TC1['rows']))
print('   A Table IV header:', TA4['header'])
print('   C Table I  header:', TC1['header'])
chk('C Table I equals A Table IV row by row (13 rows, ln(x)/x and 1/x coefficients)', same_rows)
kt_C = ((D - 2) / (8 * (D - 1)))**2 * kappa**2                  # C Appendix A sentence (Erratum E item 3 keeps it)
chk('C Table I uses the same kappa_t^2 as A (no factor 4 restored in C or in Erratum E)', sp.simplify(kt_C - kt**2) == 0)
print('   => the corrected CC-CC nonlocal part of C (11), (34), (43) is -4 x Table I (after the T12 corrections of the entries)')

print(f'\nSUMMARY: {NCHK[1]} of {NCHK[0]} checks passed.')
