"""engine_T31.py -- exact closed-form engine for the key integrals S_K[f] (helper module).

Purpose
    Independent evaluation (written for T31, not copied) of
        S_K[f] = -(i H^4/16 pi^2) int_{eta_i}^0 d eta' a'^K int d^3x' { f(y++/4) - f(y+-/4) }
    (the quantity of Paper C Tables IV-VII), at k = 0, H = 1, eta_i = -1 (a(eta_i) = 1), for
    f = ln x, ln^2 x, 1/x, ln x/x and for the extra weight ln a' needed by the ln(aa')/x term of
    Table II row 4.  The result is EXACT: a polynomial in a, 1/a, La = ln a, l1 = ln(1 - 1/a) and
    Li = Li_2(1/a).  Truncated asymptotic series follow by expanding l1 and Li.

Method (derivation in the chapter, Sec. "Key integrals")
    Inside the past light cone y++ = -|y| + i0, y+- = -|y| - i0 (Paper C (15)-(16)).  With
    s = a'/a, Delta eta = (1-s)/(a s), r = Delta eta z, the angular and z integrals give
        S_K[ln x]   = (a^(K-4)/6) int_eps^1 s^(K-5) (1-s)^3 ds,
        S_K[ln^2 x] = a^(K-4) int_eps^1 s^(K-5) (1-s)^3 [ (2/3) ln(1-s) - (1/3) ln s - 8/9 ] ds,
    (eps = 1/a; the ln 2 of int z^2 ln(1-z^2) = (2/3) ln 2 - 8/9 cancels against ln(1/4)).
    For f = 1/x and ln x/x two routes are coded:
      route 'box'  : the paper's identities (45)-(46) with Box/H^2 = Dop = -(a^2 d_a^2 + 4 a d_a)
                     (Eq. (47) at k = 0):  S[1/x] = Dop S[ln x],
                     S[ln x/x] = Dop( S[ln^2 x]/2 - S[ln x] ) + 3 S[ln x];
      route 'power': analytic continuation in the power, f = x^lambda (no identity needed):
                     S_K[x^lam] = (sin(pi lam)/2pi) B_lam (a/4)^lam int d eta' a'^(K+lam) Deta^(3+2 lam),
                     B_lam = int_0^1 z^2 (1-z^2)^lam dz, which at lam = -1 gives
                     S_K[1/x]     = -a^(K-4) int_eps^1 s^(K-4) (1-s) ds,
                     S_K[ln x/x]  =  a^(K-4) int_eps^1 s^(K-4) (1-s) [2 + ln s - 2 ln(1-s)] ds,
                     S_K^{ln a'}[1/x] = -a^(K-4) int_eps^1 s^(K-4) (1-s) (La + ln s) ds.
    The s-integrals of s^p, s^p ln s, s^p ln(1-s) are done with hand-written antiderivatives
    (verified by differentiation in check_engine.py).

Main functions
    S(K, f, route='power')   exact S_K[f]; f in 'lnx', 'ln2x', '1/x', 'lnx/x', '1/x*lnap'
    d_a(expr), Dop(expr)     exact derivative and Box/H^2 at k = 0 on (a, La, l1, Li) expressions
    asym(expr, M)            replace l1, Li by their series through a^-M (exact for powers a^-n, n<=M)
    split(expr)              {a-power: polynomial in La} of an asymptotic expression
    numeric(expr, aval)      mpmath value of an exact expression at a = aval

Expected result: no output when imported.  Import time < 1 s.
"""
import sympy as sp
import mpmath as mp

a, La = sp.symbols('a L_a', positive=True)        # La = ln a
l1, Li = sp.symbols('l1 Li')                       # l1 = ln(1 - 1/a), Li = Li_2(1/a)
s = sp.Symbol('s', positive=True)


# ---------------------------------------------------------------------------------------------
# exact s-integrals over [eps, 1], eps = 1/a, ln eps = -La, ln(1 - eps) = l1, Li_2(eps) = Li
# ---------------------------------------------------------------------------------------------
def I1(p):
    """int_eps^1 s^p ds"""
    if p == -1:
        return La
    m = p + 1
    return sp.Rational(1, m) - a**(-m)/m


def Ilns(p):
    """int_eps^1 s^p ln s ds"""
    if p == -1:
        return -La**2/2
    m = p + 1
    return -sp.Rational(1, m**2) + a**(-m)*(La/m + sp.Rational(1, m**2))


def poly_m(m, sval, lnval):
    """Poly_m(s): int s^m/(1-s) ds = -ln(1-s) + Poly_m(s)"""
    if m >= 1:
        return -sum(sval**j/j for j in range(1, m + 1))
    # m <= -1
    return lnval + sum(sval**(j + 1)/(j + 1) for j in range(m, -1))


def Iln1ms(p):
    """int_eps^1 s^p ln(1-s) ds"""
    if p == -1:
        return -sp.pi**2/6 + Li
    m = p + 1
    F1 = poly_m(m, sp.Integer(1), 0)/m                       # F(1): the (s^m-1) ln(1-s) term -> 0
    Feps = (a**(-m) - 1)*l1/m + poly_m(m, 1/a, -La)/m        # F(eps)
    return sp.expand(F1 - Feps)


def antiderivative_ln1ms(p):
    """explicit antiderivative of s^p ln(1-s) in s (for the differentiation test)"""
    if p == -1:
        return -sp.polylog(2, s)
    m = p + 1
    return (s**m - 1)*sp.log(1 - s)/m + poly_m(m, s, sp.log(s))/m


def sint(poly, kind):
    """int_eps^1 poly(s) * g(s) ds with g = 1, ln s, ln(1-s); poly is a Laurent polynomial in s"""
    poly = sp.expand(poly)
    out = 0
    for t in sp.Add.make_args(poly):
        c, pw = t.as_coeff_exponent(s)
        pw = int(pw)
        out += c*{'1': I1, 'lns': Ilns, 'ln1ms': Iln1ms}[kind](pw)
    return sp.expand(out)


# ---------------------------------------------------------------------------------------------
# derivative and the operator (47) at k = 0
# ---------------------------------------------------------------------------------------------
def d_a(e):
    """d/da with dLa/da = 1/a, dl1/da = 1/(a(a-1)), dLi/da = l1/a"""
    return (sp.diff(e, a) + sp.diff(e, La)/a + sp.diff(e, l1)/(a*(a - 1)) + sp.diff(e, Li)*l1/a)


def Dop(e):
    """Box/H^2 at k = 0:  -(a^2 d_a^2 + 4 a d_a)"""
    return sp.expand(-(a**2*d_a(d_a(e)) + 4*a*d_a(e)))


def Dop_n(e, n):
    for _ in range(n):
        e = Dop(e)
    return e


# ---------------------------------------------------------------------------------------------
# the key integrals
# ---------------------------------------------------------------------------------------------
_cache = {}


def S(K, f, route='power'):
    """exact S_K[f] (H = 1, eta_i = -1).  f: 'lnx', 'ln2x', '1/x', 'lnx/x', '1/x*lnap'."""
    key = (K, f, route)
    if key in _cache:
        return _cache[key]
    pre = a**(K - 4)
    if f == 'lnx':
        r = pre*sint(s**(K - 5)*(1 - s)**3, '1')/6
    elif f == 'ln2x':
        w = s**(K - 5)*(1 - s)**3
        r = pre*(sp.Rational(2, 3)*sint(w, 'ln1ms') - sp.Rational(1, 3)*sint(w, 'lns')
                 - sp.Rational(8, 9)*sint(w, '1'))
    elif f == '1/x':
        if route == 'box':
            r = Dop(S(K, 'lnx'))
        else:
            r = -pre*sint(s**(K - 4)*(1 - s), '1')
    elif f == 'lnx/x':
        if route == 'box':
            r = Dop(S(K, 'ln2x')/2 - S(K, 'lnx')) + 3*S(K, 'lnx')
        else:
            w = s**(K - 4)*(1 - s)
            r = pre*(2*sint(w, '1') + sint(w, 'lns') - 2*sint(w, 'ln1ms'))
    elif f == '1/x*lnap':      # weight a'^K ln a' with f = 1/x  (ln a' = La + ln s)
        w = s**(K - 4)*(1 - s)
        r = -pre*(La*sint(w, '1') + sint(w, 'lns'))
    else:
        raise ValueError(f)
    r = sp.expand(r)
    _cache[key] = r
    return r


# ---------------------------------------------------------------------------------------------
# asymptotics and numerics
# ---------------------------------------------------------------------------------------------
def asym(e, M=8):
    """replace l1 = ln(1-1/a) and Li = Li_2(1/a) by their series through a^-M; 1/(a-1) likewise.
    Exact for every power a^-n with n <= M (Dop preserves powers of a)."""
    l1s = -sum(a**(-n)/sp.Integer(n) for n in range(1, M + 1))
    Lis = sum(a**(-n)/sp.Integer(n**2) for n in range(1, M + 1))
    e = sp.expand(e.subs({l1: l1s, Li: Lis}))
    if e.has(a - 1) or any(t.has(1/(a - 1)) for t in sp.Add.make_args(e)):
        eps = sp.Symbol('eps', positive=True)
        e2 = sp.series(e.subs(a, 1/eps), eps, 0, M + 1).removeO()
        e = sp.expand(e2.subs(eps, 1/a))
    return truncate(e, M)


def apower(t):
    c, ex = t.as_coeff_exponent(a)
    return ex


def truncate(e, n):
    """keep terms a^p (any power of La) with p >= -n"""
    out = 0
    for t in sp.Add.make_args(sp.expand(e)):
        if apower(t) >= -n:
            out += t
    return sp.expand(out)


def split(e):
    """{power of a: coefficient polynomial in La}"""
    d = {}
    for t in sp.Add.make_args(sp.expand(e)):
        p = apower(t)
        d[p] = sp.expand(d.get(p, 0) + sp.expand(t/a**p))
    return d


def numeric(e, aval, dps=40):
    """mpmath value of an exact (a, La, l1, Li) expression at a = aval"""
    mp.mp.dps = dps
    av = mp.mpf(aval)
    f = sp.lambdify((a, La, l1, Li), e, modules='mpmath')
    return f(av, mp.log(av), mp.log(1 - 1/av), mp.polylog(2, 1/av))
