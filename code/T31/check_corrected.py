"""check_corrected.py -- T31 sequential pass: corrected Tables VIII'-X' from the corrected Tables I'-III'.

Purpose
    Feed OUR corrected nonlocal tables (corrected_inputs.py: C Table I' = T12, Table II' = T24, Table III' = T26)
    through the source rule derived in the chapter,
        entry = nu * c * a^(p-2) Dop^N S_K[f]        (units u0(0,k) H^4/(4 pi)^2; Dop = Box/H^2 at k = 0),
    (aa')^3 -> (p, K) = (3, 3);  (aa')^2(a^2+a'^2) -> (4, 2) + (2, 4);  nabla^2 rows -> 0 under (54) (exact),
    and evaluate every row EXACTLY through O(a^0) (not only the paper's a ln a and a terms).

    For each table and representation it prints
      * the paper-format entries (coefficients of a ln a and a) of rows 1-8 and the Total (= corrected
        Tables VIII', IX', X'),
      * the complete late-time content through O(a^0) (ln^2 a, ln a, constant) of each family and of the Total,
      * the tail coefficients T_lambda = sum_N 2^N alpha_N and T_omega = sum_N (2^N beta_N - N 2^(N-1) alpha_N)
        of the (aa')^2(a^2+a'^2) family (a ln a coefficient = -nu T_lambda, a coefficient = nu (3 T_lambda - T_omega)),
      * differences between representations of the same kernel (must be pure constants: contact terms
        under (54) give only H^4 a^2 delta^4 -> constant sources).
    The 1/x^2 entries (R3, R2 of Table III') are evaluated as the pair (aa')^2 (a-a')^2 H^4/x^2, by two routes:
      (A) analytic continuation of the power formula S_K[x^lam] at lam = -2;
      (B) the light-cone delta' :  1/(u+i0)^2 - 1/(u-i0)^2 = 2 pi i delta'(u), u = y_r, done symbolically.
    Table I' (T12 V5, V5b) is a null combination; its rows without nabla^2 are evaluated only as a test
    (they must give a pure constant, since the nabla^2 rows vanish exactly under (54)).

Independence: uses engine_T31.py (T31's own exact engine; two routes for 1/x and ln x/x, validated in
check_engine.py), not the printed Tables IV-VII and not T30's code.
Expected result: no a ln a, a, ln^2 a or ln a term in any Total, in every representation; representation
differences are constants (also through a^-2); the T12 tests give constants; the W^2 pair = -2 (ln a - 1 + 1/a)
by both routes; first falling terms -9/a^2 (Table II'), +2/a^2 (Table III', nu = 1/12 included), 0 (Table I').
Runtime: about 3 s.
"""
import sympy as sp
import engine_T31 as E
import corrected_inputs as CI

a, La = E.a, E.La
R = sp.Rational
D4 = {CI.D: 4}
FMAP = {'L': 'lnx/x', 'W': '1/x'}
PIECES = {'33': [(3, 3)], '22': [(4, 2), (2, 4)]}
M_ASYM = 8


_KEY = {}


def key(K, f):
    """S_K[f] expanded through a^-M_ASYM (exact expansion of the exact engine expression; Dop preserves
    powers of a, so applying Dop after the truncation is exact for every retained power)"""
    if (K, f) not in _KEY:
        _KEY[(K, f)] = E.asym(E.S(K, f), M_ASYM)
    return _KEY[(K, f)]


def d_a(f):
    return sp.diff(f, a) + sp.diff(f, La)/a


def Dop(f):
    """Box/H^2 at k = 0 on polynomials in a, 1/a, La"""
    return sp.expand(-(a**2*d_a(d_a(f)) + 4*a*d_a(f)))


def late(expr, n=0):
    """terms a^m (m >= -n), any power of La"""
    return E.truncate(sp.expand(expr), n)


def row_value(row, n=0):
    """exact value of one row without nabla^2 through O(a^-n) (W2 part excluded: pair)."""
    lab, st, nb, nl, coef = row
    assert nl == 0 and st in PIECES and n + 4 <= M_ASYM
    tot = 0
    for (p, K) in PIECES[st]:
        g = 0
        for f, c in coef.items():
            if f == 'W2':
                continue
            g += c*key(K, FMAP[f])
        g = E.truncate(sp.expand(g), p - 2 + n)  # only powers a^m with m >= -(p-2+n) can reach a^-n
        for _ in range(nb):
            g = Dop(g)
        tot += a**(p - 2)*g
    return late(tot, n)


def falling(table, rep, nu, W2pair, n=2):
    """Total of a corrected representation through O(a^-n), with the W2 pair kept together"""
    rows = CI.no_nabla_rows(CI.TABLES_CORR[table][rep])
    tot = sum(row_value(r, n) for r in rows)
    c22 = sum(r[4].get('W2', 0) for r in rows if r[1] == '22')
    return sp.expand(nu*(tot + c22*E.truncate(sp.expand(W2pair), n)))


def lead_pair(expr):
    """(coefficient of a ln a, coefficient of a) and the a^0 part"""
    d = E.split(expr)
    c1 = sp.expand(d.get(1, 0))
    for pw in d:
        assert pw <= 1, f"faster growth than a: {d}"
    assert sp.Poly(c1, La).degree() <= 1 if c1 != 0 else True
    return (sp.expand(c1.coeff(La, 1)), sp.expand(c1.coeff(La, 0))), sp.expand(d.get(0, 0))


# --------------------------------------------------------------------------------------------------
# the 1/x^2 pair:  W2[a^2 S_2 - 2 a S_3 + S_4] for the weight (aa')^2 (a - a')^2
# --------------------------------------------------------------------------------------------------
def w2_pair_routeA():
    lam = sp.Symbol('lam')
    ap = sp.Symbol('ap', positive=True)
    c = -sp.gamma(R(3, 2))/(4*sp.gamma(-lam)*sp.gamma(lam + R(5, 2)))
    deta = 1/ap - 1/a
    # sum over the three weights of a'^(K-2+lam) a^(p-2): a'^lam (a - a')^2, and (a - a') = a a' deta
    integrand = (a/4)**lam*a**2*ap**(lam + 2)*deta**(5 + 2*lam)
    val = c.subs(lam, -2)*sp.integrate(integrand.subs(lam, -2), (ap, 1, a))
    return sp.simplify(val)


def w2_pair_routeB():
    ap, u, rr = sp.symbols('ap u r', positive=True)
    deta = 1/ap - 1/a
    # inside the past cone y_r = a a' (r^2 - deta^2) (H = 1); Delta(1/x^2) = 16 * 2 pi i delta'(y_r)
    t = sp.Symbol('t', positive=True)                # a = ap + t > ap inside the integration range
    r_of_u = sp.sqrt(u/(a*ap) + deta**2)
    g = r_of_u**2*sp.diff(r_of_u, u)                 # r^2 dr/du
    int_delta_prime = -sp.diff(g, u).subs(u, 0)      # int delta'(u) g(u) du = -g'(0)
    d3x = 4*sp.pi*16*2*sp.pi*sp.I*int_delta_prime    # int d^3x' Delta(1/x^2)
    d3x = sp.simplify(sp.simplify(d3x.subs(a, ap + t)).subs(t, a - ap))   # deta > 0: |a - a'| = a - a'
    S_of = lambda K: -sp.I/(16*sp.pi**2)*d3x*ap**K/ap**2         # integrand in a' (d eta' = da'/a'^2)
    integrand = sp.simplify(a**2*S_of(2) - 2*a*S_of(3) + S_of(4))
    val = sp.integrate(sp.expand(integrand), (ap, 1, a), conds='none')
    val = sp.piecewise_fold(val)
    if isinstance(val, sp.Piecewise):                # a > 1 branch
        val = [e for e, c in val.args if c == True or c.subs(a, 2) == True][0]
    return sp.simplify(val), sp.simplify(d3x)


def tails(rows):
    TL = TW = 0
    for (lab, st, nb, nl, coef) in rows:
        if st == '22' and nl == 0:
            al, be = coef.get('L', 0), coef.get('W', 0)
            TL += 2**nb*al
            TW += 2**nb*be - nb*2**(nb - 1)*al if nb > 0 else be
    return sp.nsimplify(TL), sp.nsimplify(TW)


def evaluate(table, rep, nu, W2pair, verbose=True):
    rows = CI.no_nabla_rows(CI.TABLES_CORR[table][rep])
    fam = {'33': 0, '22': 0}
    lead_rows = []
    w2 = {'33': 0, '22': 0}
    for r in rows:
        v = row_value(r)
        fam[r[1]] += v
        (cL, c1), a0 = lead_pair(v)
        lead_rows.append((r[0], (sp.nsimplify(nu*cL), sp.nsimplify(nu*c1)), sp.expand(nu*a0)))
        if 'W2' in r[4]:
            assert r[2] == 0
            w2[r[1]] += r[4]['W2']
    pair = 0
    if w2['33'] != 0 or w2['22'] != 0:
        assert sp.simplify(w2['33'] + 2*w2['22']) == 0, "W2 entries do not form the (a-a')^2 pair"
        pair = sp.expand(w2['22']*E.truncate(sp.expand(W2pair), 0))
    total = sp.expand(nu*(fam['33'] + fam['22'] + pair))
    if verbose:
        print(f"--- Table {table}' [{rep}] -> Table {CI.RESULT_OF[table]}'   (nu = {nu}) ---")
        for lab, ld, a0 in lead_rows:
            s = '0' if ld == (0, 0) else f"a[{ld[0]} ln a + {ld[1]}]"
            print(f"   {lab:34s} paper format: {s:28s} | a^0 part: {a0}")
        TL, TW = tails(rows)
        print(f"   (aa')^2 sigma family tails: T_lambda = {TL}, T_omega = {TW}  -> predicted lead "
              f"a[{-nu*TL} ln a + {nu*(3*TL - TW)}]")
        print(f"   family (aa')^3 through O(a^0): {sp.expand(nu*fam['33'])}")
        print(f"   family (aa')^2(a^2+a'^2) through O(a^0): {sp.expand(nu*fam['22'])}")
        if pair != 0:
            print(f"   W2 pair (aa')^2(a-a')^2 H^4/x^2 x {w2['22']}: {sp.expand(nu*pair)}")
        print(f"   TOTAL through O(a^0): {total}")
    return total, lead_rows


if __name__ == '__main__':
    pA = w2_pair_routeA()
    pB, d3x = w2_pair_routeB()
    print(f"W2 pair, route A (analytic continuation, lam = -2): {sp.expand(pA)}")
    print(f"W2 pair, route B (light-cone delta'):                {sp.expand(pB)}   [int d^3x' Delta(1/x^2) = {d3x}]")
    print(f"   routes agree: {sp.simplify(pA - pB) == 0}")
    W2pair = sp.expand(pA.subs(sp.log(a), La))
    nu = {k: sp.nsimplify(v.subs(D4)) for k, v in CI.NU_CORR.items()}
    print(f"corrected weights at D = 4: {nu}\n")
    res = {}
    for table, reps in (('II', ('R', 'canonical')), ('III', ('canonical', 'R3', 'R2')), ('I', ('V5', 'V5b'))):
        for rep in reps:
            res[(table, rep)] = evaluate(table, rep, nu[table], W2pair)[0]
            print()
    print("=== first falling terms of the Totals (through a^-2; must not depend on the representation) ===")
    fall = {}
    for (t, rep) in res:
        fall[(t, rep)] = falling(t, rep, nu[t], W2pair, 2)
        print(f"   Table {t}' [{rep}]: {fall[(t, rep)]}")
    print("=== representation differences (must be pure constants) ===")
    for (t, r1, r2) in (('II', 'R', 'canonical'), ('III', 'R3', 'canonical'), ('III', 'R2', 'canonical'),
                        ('I', 'V5', 'V5b')):
        d = sp.expand(res[(t, r1)] - res[(t, r2)])
        d2 = sp.expand(fall[(t, r1)] - fall[(t, r2)])
        print(f"   Table {t}': {r1} - {r2} = {d}   pure constant: {not d.has(a) and not d.has(La)}"
              f"   (through a^-2: {d2})")
    print("=== checks ===")
    ok = True
    for k, v in res.items():
        const = (not v.has(a)) and (not v.has(La))
        ok &= const
        print(f"   {k}: total through O(a^0) = {v}   (pure constant: {const})")
    tot_canon = sp.expand(res[('II', 'canonical')] + res[('III', 'canonical')])
    tot_R = sp.expand(res[('II', 'R')] + res[('III', 'R2')])
    print(f"   sum of the corrected late-time sources, canonical forms (II + III, I' = 0): {tot_canon}")
    print(f"   sum with the paper's row structures (II rep R + III R2): {tot_R}")
    print("ALL CORRECTED TOTALS ARE PURE CONSTANTS (no a ln a, a, ln^2 a, ln a)" if ok else "NON-CONSTANT TOTAL FOUND")
