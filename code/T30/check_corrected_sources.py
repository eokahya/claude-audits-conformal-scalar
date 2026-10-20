"""check_corrected_sources.py -- T30 (sequential pass): the key integrals applied to the CORRECTED
nonlocal kernel of Paper C, and a representation test of the nabla^2 truncation implied by (54).

Purpose
    Hand-off computation (not a printed T30 target).  The corrected nonlocal tables of the earlier
    tasks (T24: Table VI' = C Table II'; T26: Table X' = C Table III'; T12: C Table I' = 0) are fed
    through the generic source term (55) with the key integrals S_K[f] of Tables IV-VII:
        (55) = nu * c * u0(0,k) * H^4/(4 pi)^2 * a^(4-K) * Dop^N S_K[f],   Dop = -(a^2 d_a^2 + 4 a d_a)
    (derived in the T30 notes; nu = 1 for Table II', 1/12 for Table III' in kappa^2 units).
    Row types:  (aa')^3 (Box/H^2)^N H^4 f       -> K = 3, prefactor a
                (aa')^2 (a^2+a'^2) (Box/H^2)^N H^4 f -> K = 2 (prefactor a^2) + K = 4 (prefactor 1)
    nabla^2 rows are dropped, as (54) requires.

Checks
    (1) Null relation eps1[g] = gamma1[P g] + gamma2[Q g] (T24 (5); P = 4(y-2)d^2 + 6d, Q = 4d^2, D=4):
        under (55)/(54) eps1 -> 0, so a S_3[P g] + a^2 S_2[Q g] + S_4[Q g] must vanish.  Tested for
        g = y^lam exactly in lam with the generating function S_K[x^mu] = g(mu) int ... (skint).
    (2) Late-time source of each corrected representation, exactly through O(a^0):
        T24 representation R (rows R1-R8; nabla^2 rows dropped), T24 canonical, T26 canonical,
        T26 R3 (with the W^2 pair kept together as -12 (aa')^2 (a-a')^2 H^4 / x^2).
    (3) First correction to (54) in k/H: u0(eta') = u0(0)[1 + i k/(H a') + O(k^2/H^2a'^2)], which turns
        the weight a'^K into (i k/H) a'^(K-1); evaluated for the same rows (leading orders).
    (4) The weight (aa')^2(a-a')^2 with f = 1/x^2 (needed only by R3/R2) by analytic continuation of the
        generating function to lam = -2 (legitimate for this combination: the s-integrand is
        (1-s)^(5+2 lam), convergent for lam > -3, and the weight vanishes like Deta^2 at coincidence).

Method
    skint.S (generating-function route, independent of (45)-(46)) for S_K[1/x], S_K[ln x/x] through
    a^-4; Dop applied exactly (it preserves powers of a, so truncation commutes with it).

Expected result
    (1) coefficient identically 0.
    (2) every representation: no a ln a and no a term; T26 canonical (cross part) gives 0 through O(a^0);
        the full numbers are printed and compared between representations.
    (3) the O(k/H) correction also has no a ln a / a term for the canonical and R rows.
    (4) -2 (ln a - 1 + 1/a).
Runtime ~10 s.
"""
import sympy as sp
import skint
from skint import a, La

R = sp.Rational
lam = sp.Symbol('lam')


def Dop(f):
    d1 = skint.d_a(f)
    d2 = skint.d_a(d1)
    return sp.expand(-(a**2*d2 + 4*a*d1))


def DopN(f, N):
    for _ in range(N):
        f = Dop(f)
    return f


SK = {}


def S(K, f):
    if (K, f) not in SK:
        SK[(K, f)] = skint.S(K, f, order=4)
    return SK[(K, f)]


FMAP = {'L': 'lnx/x', 'W': '1/x'}


def row_source(kind, N, coeffs, shift=0):
    """late-time (55)/(nu u0 H^4/(4pi)^2) of one row; shift=1 gives the weight a'^(K-1) (k/H term)."""
    out = 0
    parts = [(3, a)] if kind == 'p3' else [(2, a**2), (4, sp.Integer(1))]
    for K, pref in parts:
        for fn, c in coeffs.items():
            if fn == 'W2':
                continue
            out += c*pref*DopN(S(K - shift, FMAP[fn]), N)
    return sp.expand(out)


def W2_pair_source():
    """(aa')^2 (a-a')^2 H^4 * (1/x^2): a^2 S_2 - 2 a S_3 + S_4 at lam = -2 (analytic continuation)."""
    s = sp.Symbol('s', positive=True)
    g = sp.sin(sp.pi*lam)*sp.gamma(R(3, 2))*sp.gamma(lam + 1)/(4*sp.pi*sp.gamma(lam + R(5, 2)))
    gm2 = sp.limit(g, lam, -2)
    X0 = (1 - s)**2/(4*s)
    integrand = sp.simplify(s**-3*(1 - s)**5*X0**-2)
    val = sp.integrate(integrand, (s, 1/a, 1))
    return gm2, sp.expand(sp.simplify(gm2*val).subs(sp.log(a), La))


REPS = {
    'T24 rep R (Table VI\', nabla^2 rows dropped)': (1, [
        ('p3', 3, {'L': R(1, 3)}), ('p3', 2, {'L': R(-28, 3), 'W': R(-35, 3)}),
        ('p3', 1, {'L': R(209, 6), 'W': R(-8, 3)}), ('p3', 0, {'L': -35, 'W': R(107, 2)}),
        ('p2s', 3, {'L': R(-1, 6)}), ('p2s', 2, {'L': R(17, 12), 'W': R(-1, 6)}),
        ('p2s', 1, {'L': R(-11, 3), 'W': R(-23, 12)}), ('p2s', 0, {'L': 3, 'W': R(9, 2)})]),
    'T24 canonical (Table VI\')': (1, [
        ('p3', 3, {'L': R(-5, 4)}), ('p3', 2, {'L': 8, 'W': R(-5, 4)}),
        ('p3', 1, {'L': -17, 'W': R(11, 2)}), ('p3', 0, {'L': 12, 'W': -6}),
        ('p2s', 3, {'L': R(5, 8)}), ('p2s', 2, {'L': R(-5, 2), 'W': R(5, 8)}),
        ('p2s', 1, {'L': R(5, 2), 'W': R(-5, 4)})]),
    'T26 canonical (Table X\', weight 1/12)': (R(1, 12), [
        ('p3', 3, {'L': 2}), ('p3', 2, {'L': 4, 'W': 2}),
        ('p3', 1, {'L': -40, 'W': 8}), ('p3', 0, {'L': 48, 'W': -24})]),
    'T26 R3 (Table X\', weight 1/12; W^2 pair kept together)': (R(1, 12), [
        ('p3', 3, {'L': 2}), ('p3', 2, {'L': 4, 'W': 2}),
        ('p3', 1, {'L': -16, 'W': 8}), ('p3', 0, {'W2': 24}),
        ('p2s', 1, {'L': -12}), ('p2s', 0, {'L': 24, 'W': -12, 'W2': -12})]),
}


def collect(e):
    e = skint.truncate(sp.expand(e), 0)
    return sp.collect(e, [a*La, a, La**2, La], evaluate=True)


if __name__ == '__main__':
    print('(1) Null relation eps1[g] = gamma1[Pg] + gamma2[Qg] under (55)/(54), g = y^lam')
    g = lambda mu: sp.sin(sp.pi*mu)*sp.gamma(mu + 1)/sp.gamma(mu + R(5, 2))   # common factors dropped
    coef = lam*(4*lam + 2)*g(lam - 1) + 4*lam*(lam - 1)*g(lam - 2)
    coef = coef.subs(sp.gamma(lam + R(3, 2)), (lam + R(1, 2))*sp.gamma(lam + R(1, 2)))
    coef = sp.gammasimp(coef)
    print('    coefficient of int s^(-lam-1)(1-s)^(2lam+1) ds :', sp.simplify(sp.combsimp(coef)))
    print('    (derivation: a S_3[Pg] + a^2 S_2[Qg] + S_4[Qg]; the Q-terms combine as s^-3 - 2 s^-2 + s^-1)')

    gm2, w2 = W2_pair_source()
    print('\n(4) g(-2) =', gm2, ';  (aa\')^2(a-a\')^2 weight with 1/x^2  ->', w2)
    W2_late = w2

    print('\n(2) Late-time sources, units nu-included: coefficient of u0(0,k) H^4/(4 pi)^2 (exact through O(a^0))')
    totals = {}
    for name, (nu, rows) in REPS.items():
        tot = 0
        sub = {'p3': 0, 'p2s': 0}
        for kind, N, co in rows:
            r_ = row_source(kind, N, co)
            sub[kind] += r_
            tot += r_
        if 'R3' in name:
            tot += -12*W2_late          # the W^2 pair: 24 p^3 - 12 p^2 sigma = -12 p^2 (a-a')^2
        tot = nu*tot
        totals[name] = collect(tot)
        # growing parts of the (aa')^2 sigma rows separately (K=2 piece)
        print(f'  {name}:\n      (aa\')^3 rows: {collect(nu*sub["p3"])};  (aa\')^2 sigma rows: {collect(nu*sub["p2s"])}'
              + ('  [+ W^2 pair: ' + str(collect(-12*nu*W2_late)) + ']' if 'R3' in name else '')
              + f'\n      source = {totals[name]}')
    kin_R = totals['T24 rep R (Table VI\', nabla^2 rows dropped)']
    kin_C = totals['T24 canonical (Table VI\')']
    crs_C = totals['T26 canonical (Table X\', weight 1/12)']
    crs_3 = totals['T26 R3 (Table X\', weight 1/12; W^2 pair kept together)']
    print('\n  kinetic: rep R - canonical =', sp.simplify(kin_R - kin_C))
    print('  cross  : R3 - canonical    =', sp.simplify(crs_3 - crs_C))
    print('  total (T24 canonical + T26 canonical) =', collect(kin_C + crs_C))

    print('\n(2b) Pointwise check of the input rows (x != x\', D = 4): canonical form of each table')
    y = sp.Symbol('y', positive=True)
    def Bop(f):
        return sp.expand((4*y - y**2)*sp.diff(f, y, 2) + 4*(2 - y)*sp.diff(f, y))
    def BopN(f, N):
        for _ in range(N):
            f = Bop(f)
        return f
    FUN = {'L': sp.log(y/4)/(y/4), 'W': 4/y, 'W2': 16/y**2}
    for name, (nu, rows) in REPS.items():
        pp = 0; ps = 0
        for kind, N, co in rows:
            t = sum(c*BopN(FUN[fn], N) for fn, c in co.items())
            if kind == 'p3':
                pp += t
            else:
                ps += t
        # (aa')^2 sigma = p^2 sigma; canonical: aa'[p^2 Phi_pp + p sigma Phi_ps]
        print(f'  {name}: Phi_pp = {sp.simplify(nu*pp)},  Phi_ps = {sp.simplify(nu*ps)}')
    print('  targets: T24 (1) Phi_pp = 3840/y^4 - 384/y^3, Phi_ps = -1920/y^4 (rep R: the nabla^2 rows carry',
          'Phi_ps = 96/y^3 - 2432/y^4, Phi_pp part not listed);  T26 (1)/12: Phi_pp = -128(y+4)/y^4, Phi_ps = 0')

    print('\n(3) First k/H correction to (54): weight a\'^K -> (i k/H) a\'^(K-1); leading orders')
    for name, (nu, rows) in REPS.items():
        if 'R3' in name:
            continue
        tot = 0
        for kind, N, co in rows:
            tot += row_source(kind, N, co, shift=1)
        print(f'  {name}: (i k/H) x', collect(nu*tot))
