"""check_verifier_independent.py -- verifier's independent re-check of T04 (Paper A arXiv:1409.7753v2).

Written by the T04 verifier, independently of derived.py and of the deriver's check scripts (no import of them;
the printed values are re-typed here from the page renders).  sympy only; exact rational arithmetic throughout.

Purpose and equations checked
    V1  A (26) -> A (60) -> A (66)/(67) for an ARBITRARY function of y, at D = 4, 5, 6, 7.
        Method (different from the deriver's): multivariate Faa di Bruno.  For f = f(y(x;x')) every mixed fourth
        derivative is  sum_k f^(k)(y) * P_k(x,x'),  where P_k is a sum over set partitions of the four derivative slots
        of products of partial derivatives of y = (|dx|^2 - (eta-eta')^2)/(eta eta')  (A (33) with a = -1/(H eta)).
        The coefficients P_k are evaluated EXACTLY (rationals) at random spacelike points.  Both sides of
            sum_I  Pi_{mu nu}(d) T_I^{mu nu rho sigma} Pi_{rho sigma}(d') f_I    (bracket of (26), true derivatives)
            C1a S1[f_A] + C2a S2[f_A] + C3a S3[f_A] + Cb Sb[f_B] + C1c S1[f_C] + C2c S2[f_C] + C3c S3[f_C]   ((66))
        (S1 = d0^2 d0'^2, S2 = nabla^4, S3 = nabla^2 (d0^2 + d0'^2), Sb = nabla^2 d0 d0', nabla unprimed, as printed)
        become vectors (P_1..P_4) per propagator type; equality of the vectors means the identity holds for EVERY
        function f_I(y).  T^I are built from the printed A (32), (44)-(46).  The printed (67) is tested the same way.
        Also: the four terms of (26) with the printed index placement give the same vectors (pair symmetry), and
        ln a(eta) + ln a(eta') is annihilated exactly by every term (k ln(aa') of A (47)).
    V2  Overall factor of A (26) by a further route: the one-loop fluctuation DETERMINANT.  Finite model with N sites,
        S_2 = 1/2 phi K phi + 1/2 h M h,  S_3 = c3 sum_x (Phi_x + phi_x)^2 (V h)_x,  c3 = -kappa_t.
        i Gamma_1loop[Phi] = -1/2 ln det(-i A(Phi)),  A(Phi) = [[K, B(Phi)], [B(Phi)^T, M]],  B = 2 c3 diag(Phi) V.
        det A(Phi) is computed exactly as a polynomial in Phi; -iM^2_ab = d^2 (i Gamma)/dPhi_a dPhi_b at Phi = 0 is
        compared with -4 kappa_t^2 G_ab W_ab, G = i K^-1 = <phi phi>, W = V (i M^-1) V^T = <R R>.
    V3  Which C1c, C3c did Paper A actually use downstream?  Leading-power test of the printed totals of
        Tables IX, X, XI, XV, XIX (pp. 22-27).  The leading singular terms of A, B, C (A (48)-(50)) coincide with
        F(y) = K y^(1-D/2), so the most singular power of every total depends only on sums of the C's (general D).
        Next-to-leading power of Table XIX (total printed as 0) with the subleading terms of A (48)-(50).
    V4  Normalization chain into A (123): the d_i of (124)-(127) and the term 9 i kappa^2/40 H^3 a d0 delta^4 are the
        Table I-III totals times kappa_t^2/kappa^2 = (D-2)^2/(64 (D-1)^2) with NO extra factor 4, i.e. the printed
        prefactor -kappa_t^2 of (26)/(66) is carried into (123)/(129) and Table IV.  Sign bookkeeping of (123) versus
        the Table-caption multiplier is printed as an observation (not a T04 target).

Expected result
    V1: derived (67) -> all vectors equal (True) at D = 4..7; printed (67) -> False, the defect being exactly the C1c and
        C3c terms; printed index placement -> True; ln a + ln a' -> 0.
    V2: -iM^2 == -4 kappa_t^2 (G o W): True;  printed -kappa_t^2: False (ratio 4).
    V3: every leading-power residual is 0 with the corrected C1c = 2(D-1)^2/((D-3)(D-2)), C3c = -2(D-1)/((D-3)(D-2))
        and nonzero with the printed ones; solving the totals for C1c, C3c returns the corrected values; the literal
        Table XV header (C1a in the (1c) slot) is inconsistent with its own total (header typo).
    V4: ratios 1 (no factor 4).
Runtime  ~5 s.      Run:  python3 check_verifier_independent.py
"""
import itertools
import random
import sympy as sp

D = sp.Symbol('D')

C_DER = {'C1a': -4 * (D - 1) / (D - 3), 'C2a': -2 * (D - 2) / (D - 3), 'C3a': 4 * (D - 2) / (D - 3), 'Cb': sp.Integer(4),
         'C1c': 2 * (D - 1)**2 / ((D - 3) * (D - 2)), 'C2c': 2 / ((D - 3) * (D - 2)),
         'C3c': -2 * (D - 1) / ((D - 3) * (D - 2))}
C_PRT = {'C1a': -4 * (D - 1) / (D - 3), 'C2a': -2 * (D - 2) / (D - 3), 'C3a': 4 * (D - 2) / (D - 3), 'Cb': sp.Integer(4),
         'C1c': 2 * (D - 2)**2 / ((D - 3) * (D - 2)), 'C2c': 2 / ((D - 3) * (D - 2)),
         'C3c': (D - 1) / ((D - 3) * (D - 2))}            # printed A (67), p. 9 (re-typed from the 200/400 dpi render)


# ----------------------------------------------------------------------------------------------------- V1
def set_partitions(lst):
    if not lst:
        yield []
        return
    first, rest = lst[0], lst[1:]
    for p in set_partitions(rest):
        yield [[first]] + p
        for i in range(len(p)):
            yield p[:i] + [[first] + p[i]] + p[i + 1:]


PARTS4 = list(set_partitions([0, 1, 2, 3]))
assert len(PARTS4) == 15


def T_lower(Dv):
    """printed A (32), (44)-(46), lower indices."""
    d = sp.Integer(Dv)
    u = [1 if m == 0 else 0 for m in range(Dv)]
    eb = [[(1 if (m == n and m > 0) else 0) for n in range(Dv)] for m in range(Dv)]      # etabar = eta + u u
    TA = lambda m, n, r, s: eb[m][r] * eb[s][n] + eb[m][s] * eb[r][n] - sp.Rational(2) / (d - 3) * eb[m][n] * eb[r][s]
    TB = lambda m, n, r, s: -(u[m] * eb[n][r] * u[s] + u[m] * eb[n][s] * u[r] + u[n] * eb[m][r] * u[s]
                              + u[n] * eb[m][s] * u[r])
    f = lambda a_, b_: (d - 3) * u[a_] * u[b_] + eb[a_][b_]
    TC = lambda m, n, r, s: sp.Rational(2) / ((d - 3) * (d - 2)) * f(m, n) * f(r, s)
    return {'A': TA, 'B': TB, 'C': TC}


def v1(Dv, npts, rng):
    X = sp.symbols(f'X0:{Dv}')
    Y = sp.symbols(f'Y0:{Dv}')
    yexpr = (sum((X[i] - Y[i])**2 for i in range(1, Dv)) - (X[0] - Y[0])**2) / (X[0] * Y[0])
    etad = [-1] + [1] * (Dv - 1)
    R = range(Dv)
    Tl = T_lower(Dv)
    Tu = {I: {ix: etad[ix[0]] * etad[ix[1]] * etad[ix[2]] * etad[ix[3]] * Tl[I](*ix)
              for ix in itertools.product(R, repeat=4)} for I in 'ABC'}
    results = []
    for _ in range(npts):
        while True:
            pt = {X[0]: sp.Rational(-rng.randint(3, 40), 7), Y[0]: sp.Rational(-rng.randint(3, 40), 7)}
            for i in range(1, Dv):
                pt[X[i]] = sp.Rational(rng.randint(-30, 30), 11)
                pt[Y[i]] = sp.Rational(rng.randint(-30, 30), 11)
            if yexpr.subs(pt) > 0:
                break
        ycache = {}

        def ydiff(vs):
            key = tuple(sorted(vs, key=str))
            if key not in ycache:
                ycache[key] = sp.diff(yexpr, *key).subs(pt) if key else yexpr.subs(pt)
            return ycache[key]

        d4cache = {}

        def d4(vs):
            """vector (P1..P4) of the fourth derivative d_{vs} f(y): coefficient of f^(k)."""
            key = tuple(sorted(vs, key=str))
            if key not in d4cache:
                vec = [sp.Integer(0)] * 5
                for p in PARTS4:
                    term = sp.Integer(1)
                    for blk in p:
                        term *= ydiff([key[j] for j in blk])
                    vec[len(p)] += term
                d4cache[key] = vec[1:]
            return d4cache[key]

        add = lambda u_, v_, c=1: [a_ + c * b_ for a_, b_ in zip(u_, v_)]
        zero = [sp.Integer(0)] * 4
        # Pi_{mn}(d) Pi_{rs}(d') f  (lower indices), as vectors
        def PiPi(m, n, r, s):
            v = d4([X[m], X[n], Y[r], Y[s]])
            if m == n:
                for g in R:
                    v = add(v, d4([X[g], X[g], Y[r], Y[s]]), -etad[m] * etad[g])
            if r == s:
                for g in R:
                    v = add(v, d4([X[m], X[n], Y[g], Y[g]]), -etad[r] * etad[g])
            if m == n and r == s:
                for g in R:
                    for h in R:
                        v = add(v, d4([X[g], X[g], Y[h], Y[h]]), etad[m] * etad[r] * etad[g] * etad[h])
            return v
        PP = {(m, n, r, s): PiPi(m, n, r, s) for m in R for n in R for r in R for s in R}
        br = {I: zero for I in 'ABC'}
        for I in 'ABC':
            acc = zero
            for ix in itertools.product(R, repeat=4):
                c = Tu[I][ix]
                if c != 0:
                    acc = add(acc, PP[ix], c)
            br[I] = acc
        # printed placement of (26): -[d_mu d_nu d'^2 + d'_mu d'_nu d^2] i[^a_a Delta^{mu nu}] (trace on x pair)
        brp = {}
        for I in 'ABC':
            tot = zero
            for ix in itertools.product(R, repeat=4):
                c = Tu[I][ix]
                if c == 0:
                    continue
                m, n, r, s = ix
                # term 1: d^2 d'^2 X^a_a^b_b
                if m == n and r == s:
                    for g in R:
                        for h in R:
                            tot = add(tot, d4([X[g], X[g], Y[h], Y[h]]), c * etad[m] * etad[r] * etad[g] * etad[h])
                # term 2 printed: - d_r d_s d'^2 X^a_a^{rs}  (X^{m m r s}, trace on x pair, x-derivatives on x' indices)
                if m == n:
                    for g in R:
                        tot = add(tot, d4([X[r], X[s], Y[g], Y[g]]), -c * etad[m] * etad[g])
                # term 3: - d'_r d'_s d^2 X^a_a^{rs}
                if m == n:
                    for g in R:
                        tot = add(tot, d4([X[g], X[g], Y[r], Y[s]]), -c * etad[m] * etad[g])
                # term 4
                tot = add(tot, d4([X[m], X[n], Y[r], Y[s]]), c)
            brp[I] = tot
        # seven structures as printed in (66): nabla unprimed
        sp_ = range(1, Dv)
        S1 = d4([X[0], X[0], Y[0], Y[0]])
        S2 = zero
        for i in sp_:
            for j in sp_:
                S2 = add(S2, d4([X[i], X[i], X[j], X[j]]))
        S3 = zero
        for i in sp_:
            S3 = add(S3, d4([X[i], X[i], X[0], X[0]]))
            S3 = add(S3, d4([X[i], X[i], Y[0], Y[0]]))
        Sb = zero
        for i in sp_:
            Sb = add(Sb, d4([X[i], X[i], X[0], Y[0]]))

        def seven(C):
            Cv = {k: sp.sympify(v).subs(D, Dv) for k, v in C.items()}
            A_ = add(add([Cv['C1a'] * z for z in S1], [Cv['C2a'] * z for z in S2]), [Cv['C3a'] * z for z in S3])
            B_ = [Cv['Cb'] * z for z in Sb]
            C_ = add(add([Cv['C1c'] * z for z in S1], [Cv['C2c'] * z for z in S2]), [Cv['C3c'] * z for z in S3])
            return {'A': A_, 'B': B_, 'C': C_}
        sd, sp7 = seven(C_DER), seven(C_PRT)
        eq_der = all(sp.simplify(br[I][k] - sd[I][k]) == 0 for I in 'ABC' for k in range(4))
        eq_prt = {I: all(sp.simplify(br[I][k] - sp7[I][k]) == 0 for k in range(4)) for I in 'ABC'}
        eq_plc = all(sp.simplify(br[I][k] - brp[I][k]) == 0 for I in 'ABC' for k in range(4))
        # defect of the printed (67) = (C1c_p - C1c_d) S1 + (C3c_p - C3c_d) S3 on f_C
        dc1 = (C_PRT['C1c'] - C_DER['C1c']).subs(D, Dv)
        dc3 = (C_PRT['C3c'] - C_DER['C3c']).subs(D, Dv)
        defect_ok = all(sp.simplify(sp7['C'][k] - br['C'][k] - dc1 * S1[k] - dc3 * S3[k]) == 0 for k in range(4))
        nonzero_f4 = any(z != 0 for z in br['C'])
        results.append((eq_der, eq_prt, eq_plc, defect_ok, nonzero_f4))
    # k ln(aa'): g = ln(-1/(H eta)) + ln(-1/(H eta')) ; every d_m d_n d'_r d'_s g = 0
    Hs = sp.Symbol('H', positive=True)
    g = sp.log(-1 / (Hs * X[0])) + sp.log(-1 / (Hs * Y[0]))
    klog = all(sp.diff(g, X[m], X[n], Y[r], Y[s]) == 0 for m in R for n in R for r in R for s in R)
    return results, klog


# ----------------------------------------------------------------------------------------------------- V2
def v2():
    rng = random.Random(4711)
    kt = sp.Symbol('kappa_t', positive=True)
    c3 = -kt
    N = 3
    rr = lambda: sp.Rational(rng.randint(-9, 9), rng.randint(1, 4))
    K = sp.zeros(N, N); M = sp.zeros(N, N)
    for i in range(N):
        for j in range(i, N):
            K[i, j] = K[j, i] = rr() + (5 if i == j else 0)
            M[i, j] = M[j, i] = rr() + (7 if i == j else 0)
    V = sp.Matrix(N, N, lambda i, j: rr())
    Phi = sp.symbols(f'Phi0:{N}')
    B = 2 * c3 * sp.diag(*Phi) * V
    A = sp.BlockMatrix([[K, B], [B.T, M]]).as_explicit()
    detA = sp.expand(A.det(method='berkowitz'))
    det0 = detA.subs({p: 0 for p in Phi})
    G = sp.I * K.inv()
    W = V * (sp.I * M.inv()) * V.T
    ok_der, ok_prt = True, True
    ratio = None
    for a_ in range(N):
        for b_ in range(N):
            # d^2 ln det at Phi=0 = det_ab/det - det_a det_b/det^2
            da = sp.diff(detA, Phi[a_]).subs({p: 0 for p in Phi})
            db = sp.diff(detA, Phi[b_]).subs({p: 0 for p in Phi})
            dab = sp.diff(detA, Phi[a_], Phi[b_]).subs({p: 0 for p in Phi})
            hess_lndet = dab / det0 - da * db / det0**2          # ln det(-iA) has the same Phi-derivatives
            minus_iM2 = sp.simplify(-sp.Rational(1, 2) * hess_lndet)
            der = sp.simplify(-4 * kt**2 * G[a_, b_] * W[a_, b_])
            prt = sp.simplify(-kt**2 * G[a_, b_] * W[a_, b_])
            ok_der &= sp.simplify(minus_iM2 - der) == 0
            ok_prt &= sp.simplify(minus_iM2 - prt) == 0
            if a_ == 0 and b_ == 1:
                ratio = sp.simplify(minus_iM2 / prt)
    return ok_der, ok_prt, ratio


# ----------------------------------------------------------------------------------------------------- V3
def ff(z, n):
    """falling factorial z (z-1) ... (z-n+1)"""
    return sp.prod([z - j for j in range(n)])


def Ipow(p, n):
    """n-fold indefinite integral of y^p (no constants): y^(p+n) / ((p+1)...(p+n))"""
    return 1 / sp.prod([p + j for j in range(1, n + 1)])


def _clean(e):
    """simplify a D-dependent expression in which 2^(2D) and 4^D may appear as separate atoms"""
    t = sp.Symbol('t_pow', positive=True)
    e = sp.simplify(e)
    e = e.subs({2**(2 * D): t, 4**D: t, 2**(-2 * D): 1 / t, 4**(-D): 1 / t})
    e = sp.factor(sp.simplify(e))
    assert not e.has(t), e
    return e


def v3():
    """Residuals (printed total minus prediction, in units of the printed prefactor) at the leading power(s)."""
    Gm = sp.gamma(D / 2 - 1)
    pref = sp.Symbol('Hfac', positive=True)          # H^(D-2)/(4 pi)^(D/2): common factor of F, A, B, C
    K = pref * Gm * 2**(D - 2)                        # F = K y^(1-D/2), 4^(D/2-1) = 2^(D-2)  (A (34)/(63)); leading term of A, B, C
    lead = 1 - D / 2
    # coefficient of y^(2-D) in I^4[F X^(4)] and of y^(3-D) in I^5[F X^(4)] from the leading term of X
    L4 = sp.simplify(K * K * ff(lead, 4) * Ipow(lead + lead - 4, 4))
    L5 = sp.simplify(K * K * ff(lead, 4) * Ipow(lead + lead - 4, 5))
    # the printed totals are written with H^(2D-4) pi^(-D) Gamma(D/2-1)^2  ==  Hfac^2 4^D Gamma^2  =: U
    U = pref**2 * 2**(2 * D) * Gm**2
    tot = {'IX': -(D + 2) * (D + 4) / (128 * (D - 2) * (D + 1)) * U,      # Table IX total, (1/y)^(D-2) term
           'X': (D - 1) * (D + 2) * (D + 4) / (128 * (D + 1)) * U,         # Table X total
           'XI': -(D - 2) * (D + 2) * (D + 4) / (256 * (D + 1)) * U,       # Table XI total
           'XV': 0, 'XV literal header': 0, 'XIX lead': 0}                 # Table XV: only H^4/(32 pi^4)/y; XIX: 0
    sA = pref * sp.gamma(D / 2 + 1) / (D / 2 - 2) * 2**(D - 4)               # A (48): (4/y)^(D/2-2) term
    sB = pref * sp.gamma(D / 2) * 2**(D - 4)                                  # A (49): n=0 term -(-Gamma(D/2)/Gamma(2))(y/4)^(2-D/2)
    sC = -pref * (3 - D / 2) * sp.gamma(D / 2 - 1) * 2**(D - 4)               # A (50): n=0 term -(n-D/2+3)Gamma(n+D/2-1)/Gamma(n+2)
    sub = 2 - D / 2
    I4sub = K * ff(sub, 4) * Ipow(lead + sub - 4, 4)                          # I4[F (y^(2-D/2))^(4)] coefficient, per unit s_X
    res = {}
    for name, C in (('derived', C_DER), ('printed', C_PRT)):
        pred = {
            'IX': (C['C1a'] + C['C1c']) * L4,                                       # f_alpha = C1a I4[FA4] + C1c I4[FC4]
            'X': -(D - 2) * (D - 1) * (C['C1a'] + C['C1c']) * L4,                    # f_beta1(1a,1c) = -(D-2)(D-1) I4[F X4]
            'XI': sp.Rational(1, 2) * (D - 2)**2 * (C['C1a'] + C['C1c']) * L4,       # f_beta2(1a,1c) = 1/2 (D-2)^2 I4[F X4]
            'XV': (-(C['C1a'] + C['C3a']) + C['Cb'] / 2 - (C['C1c'] + C['C3c'])) * L4,
            'XV literal header': (-(C['C1a'] + C['C3a']) + C['Cb'] / 2 - (C['C1a'] + C['C3c'])) * L4,
        }
        wA = C['C1a'] + C['C2a'] + 2 * C['C3a']; wB = -C['Cb']; wC = C['C1c'] + C['C2c'] + 2 * C['C3c']
        pred['XIX lead'] = (wA + wB + wC) * L4                                       # I4 weights 1,1,2,-1,1,1,2
        r = {k: _clean((tot[k] - pred[k]) / U) for k in pred}
        # next power y^(3-D) of Table XIX (total 0): I5 of the leading terms + I4 of the subleading terms of A (48)-(50)
        part_I5 = (D - 2) / 2 * (C['C1a'] + C['C3a'] - C['Cb'] / 2 + C['C1c'] + C['C3c']) * L5
        part_I4 = (wA * sA + wB * sB + wC * sC) * I4sub
        r['XIX next (I5 part)'] = _clean(sp.gammasimp(part_I5 / U))
        r['XIX next (I4-subleading part)'] = _clean(sp.gammasimp(part_I4 / U))
        res[name] = r
    # solve the printed totals for C1c (Table IX) and then C3c (Table XIX lead), given C1a, C2a, C3a, Cb, C2c
    c1c, c3c = sp.symbols('c1c c3c')
    s1 = sp.solve(sp.Eq((C_PRT['C1a'] + c1c) * L4, tot['IX']), c1c)[0]
    s3 = sp.solve(sp.Eq(C_PRT['C1a'] + C_PRT['C2a'] + 2 * C_PRT['C3a'] - C_PRT['Cb'] + s1 + C_PRT['C2c'] + 2 * c3c, 0), c3c)[0]
    return res, sp.factor(sp.simplify(s1)), sp.factor(sp.simplify(s3))


# ----------------------------------------------------------------------------------------------------- V4
def v4():
    ktk2 = (D - 2)**2 / (64 * (D - 1)**2)            # kappa_t^2 / kappa^2  (A (19))
    Gh = sp.gamma(D / 2)
    common = Gh / ((D - 4) * (D - 3))                # Table I-III multiplier  i kappa_t^2 H^(D-4)/(4pi)^(D/2) Gamma(D/2)/((D-4)(D-3))
    P3 = D**7 - 29 * D**6 + 282 * D**5 - 540 * D**4 - 856 * D**3 + 224 * D**2 + 1664 * D + 3328
    tabI = P3 / (32 * (D - 2)**2 * (D + 1))                                        # Table I total
    d3 = P3 * Gh / (2**11 * (D - 4) * (D - 3) * (D - 1)**2 * (D + 1))             # A (126), first line
    P4 = 3 * D**5 - 3 * D**4 - 34 * D**3 + 96 * D**2 + 112 * D - 192
    tabII_3 = P4 / ((D - 2)**2 * (D**2 - 1))                                       # Table II, H^2 nabla^2 total
    d4 = P4 * Gh / (2**6 * (D - 4) * (D - 3) * (D - 1)**2 * (D**2 - 1))           # A (127), first line
    tabII_2 = (D - 4) * (D**4 - 23 * D**3 + 124 * D**2 + 260 * D + 208) / (8 * (D - 2)**2 * (D + 1))
    d2_D4 = sp.Rational(7, 80)                                                      # A (125)
    tabIII_2 = (D - 4) * (D**4 - 23 * D**3 + 124 * D**2 + 356 * D + 400) / (8 * (D - 2) * (D + 1))
    r = {}
    r['d3 / (kt^2/k^2 * TableI * mult)'] = sp.simplify(d3 / (ktk2 * tabI * common))
    r['d4 / (kt^2/k^2 * TableII_H2nabla2 * mult)'] = sp.simplify(d4 / (ktk2 * tabII_3 * common))
    r['d2(D=4) / lim (kt^2/k^2 * TableII_H2a2Box * mult)'] = sp.simplify(d2_D4 / sp.limit(ktk2 * tabII_2 * common, D, 4))
    r['(9/40) / lim (kt^2/k^2 * TableIII_H3ad0 * mult)'] = sp.simplify(sp.Rational(9, 40) / sp.limit(ktk2 * tabIII_2 * common, D, 4))
    return r


if __name__ == '__main__':
    rng = random.Random(19102026)
    print('V1  (26) -> (66) for ARBITRARY f(y): Faa di Bruno, exact rationals, random spacelike points')
    for Dv, npts in ((4, 3), (5, 2), (6, 2), (7, 1)):
        results, klog = v1(Dv, npts, rng)
        for eq_der, eq_prt, eq_plc, defect_ok, nz in results:
            print(f'  D={Dv}: derived (67) == bracket (all f): {eq_der};  printed (67) per type A,B,C: '
                  f'{eq_prt["A"]},{eq_prt["B"]},{eq_prt["C"]};  printed-(67) defect == C1c,C3c terms: {defect_ok};'
                  f'  printed index placement same: {eq_plc};  (f-vector of C part nonzero: {nz})')
        print(f'  D={Dv}: every d_m d_n d\'_r d\'_s [ln a + ln a\'] == 0: {klog}')
    print()
    ok_der, ok_prt, ratio = v2()
    print('V2  overall factor via the one-loop fluctuation determinant (N=3, exact):')
    print(f'  -iM^2 == -4 kappa_t^2 (G o W): {ok_der};   == printed -kappa_t^2 (G o W): {ok_prt};   ratio derived/printed = {ratio}')
    print()
    res, s1, s3 = v3()
    print('V3  leading-power test of the printed Table totals, general D (residual = printed total - prediction,')
    print('    in units of H^(2D-4) pi^-D Gamma(D/2-1)^2; 0 = consistent):')
    for name in ('derived', 'printed'):
        print(f'  with the {name} C1c, C3c:')
        for k, v in res[name].items():
            print(f'     {k:34s}: {v}')
    print(f'  C1c solved from the Table IX total             : {s1}')
    print(f'  C3c solved from the Table XIX total (lead) + C1c: {s3}')
    print()
    print('V4  normalization chain Tables I-III -> d_i and 9i kappa^2/40 term of (123) (ratio 1 = no extra factor 4):')
    for k, v in v4().items():
        print(f'  {k:52s} = {v}')
    print('  observation (outside T04): (123) has -i kappa^2 a^2 d_i (d_i = + kappa_t^2/kappa^2 x Table totals x mult),')
    print('  i.e. the Table totals enter with -i kappa_t^2 (the sign of (66)), while +9 i kappa^2/40 equals +i kappa_t^2 x Table III;')
    print('  the Table captions say +i kappa_t^2.  Relative sign to be settled by T11/T12.')
