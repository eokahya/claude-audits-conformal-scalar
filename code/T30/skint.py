"""skint.py -- helper module (T30): exact late-time evaluation of the key integrals of Paper C.

Purpose
    Exact expansion in 1/a (with all powers of ln a) of
        S_K[f] = -(i H^4/16 pi^2) int_{eta_i}^0 d eta' a'^K int d^3x' { f(y++/4) - f(y+-/4) }
    for any integer K and f in {1/x, ln x/x, ln x, ln^2 x}  (headers of Tables IV-VII, Paper C).
    Units H = 1; the symbol L_a stands for ln a.

Method (written for T30, independent of the KW08 engine; derivation in notes T30, Sec. "Generating function")
    Inside the past light cone y++ = -|y| + i0, y+- = -|y| - i0, so for any power
        Delta x^lam = 2 i sin(pi lam) |x|^lam theta(Deta - r),  |x| = X0 (1 - z^2),  X0 = a a' Deta^2/4.
    The angular and z integrals then give
        S_K[x^lam] = g(lam) int_1^a da' a'^(K-2) Deta^3 X0^lam,   g(lam) = sin(pi lam) B(lam)/(2 pi),
        B(lam) = int_0^1 z^2 (1-z^2)^lam dz = Beta(3/2, lam+1)/2,
    which is analytic in lam (the distributions (y +- i0)^lam are entire in lam).  The four functions are
        ln x = d/dlam|_0,  ln^2 x = d^2/dlam^2|_0,  1/x = value at lam=-1,  ln x/x = d/dlam|_{-1}.
    With a' = a s:  Deta = (1-s)/(a s),  X0 = (1-s)^2/(4 s)  (independent of a), so
        int_1^a da' a'^(K-2) Deta^3 X0^lam G = a^(K-4) int_eps^1 ds s^(K-5) (1-s)^3 X0^lam G,  eps = a_init/a.
    The s-integrand is a Laurent polynomial in s times {1, ln s, ln(1-s)}; each piece is integrated exactly:
        int_eps^1 s^p ds, int_eps^1 s^p ln s ds (closed form),
        int_eps^1 s^p ln(1-s) ds = C_p - sum_{n<=q} (1/n) int_eps^1 s^(p+n) ds + sum_{n>q} eps^(p+n+1)/(n(p+n+1)),
        q = max(0, -p-1),  C_p = -sum_{n>q} 1/(n(n+p+1))  (evaluated by sympy.summation; gives -pi^2/6 at p=-1).
    The tail is kept through a fixed order in eps, so the result is exact through a^(-order).

Main functions
    g_series()            -> g(lam) data: g(0), g'(0), g''(0), g(-1), g'(-1)
    S(K, f, order, a_init) exact expansion of S_K[f] (generating-function route, no identity (45)/(46) used)
    elementary integrals  Ipow, Iln, Il1

Expected result / runtime: no output on import; import < 1 s.
"""
import functools
import sympy as sp

a, La = sp.symbols('a L_a', positive=True)
eps, Le = sp.symbols('epsilon L_eps')          # Le = ln(eps)
s, lam, z, n_ = sp.symbols('s lambda z n', positive=True)
Ls, L1 = sp.symbols('Ls L1')                    # placeholders for ln s, ln(1-s)


# ------------------------------------------------------------------ elementary s-integrals
def Ipow(p):
    """int_eps^1 s^p ds (exact)."""
    if p == -1:
        return -Le
    return (1 - eps**(p + 1))/sp.Integer(p + 1)


def Iln(p):
    """int_eps^1 s^p ln s ds (exact)."""
    if p == -1:
        return -Le**2/2
    q = sp.Integer(p + 1)
    return -1/q**2 - eps**q*Le/q + eps**q/q**2


@functools.lru_cache(maxsize=None)
def Cconst(p):
    """C_p = int_0^1 s^p [ln(1-s) + sum_{n<=q} s^n/n] ds = -sum_{n>q} 1/(n(n+p+1)),  q = max(0,-p-1)."""
    q = max(0, -p - 1)
    return sp.nsimplify(sp.simplify(-sp.summation(1/(n_*(n_ + p + 1)), (n_, q + 1, sp.oo))))


def Il1(p, mmax):
    """int_eps^1 s^p ln(1-s) ds, exact through eps^mmax."""
    q = max(0, -p - 1)
    res = Cconst(p)
    for n in range(1, q + 1):
        res -= sp.Rational(1, n)*Ipow(p + n)
    n = q + 1
    while p + n + 1 <= mmax:
        res += eps**(p + n + 1)/sp.Integer(n*(p + n + 1))
        n += 1
    return res


# ------------------------------------------------------------------ generating function g(lam)
@functools.lru_cache(maxsize=None)
def g_series():
    """g(lam) = sin(pi lam) B(lam)/(2 pi), B(lam) = int_0^1 z^2 (1-z^2)^lam dz = Beta(3/2, lam+1)/2.
    Returns exact g(0), g'(0), g''(0), g(-1), g'(-1)."""
    B = sp.gamma(sp.Rational(3, 2))*sp.gamma(lam + 1)/(2*sp.gamma(lam + sp.Rational(5, 2)))
    g = sp.sin(sp.pi*lam)*B/(2*sp.pi)
    mu = sp.Symbol('mu')
    ser0 = sp.series(g.subs(lam, mu), mu, 0, 3).removeO()
    ser1 = sp.series(g.subs(lam, -1 + mu), mu, 0, 2).removeO()
    out = {'g0': sp.simplify(ser0.coeff(mu, 0)), 'dg0': sp.simplify(ser0.coeff(mu, 1)),
           'd2g0': sp.simplify(2*ser0.coeff(mu, 2)),
           'gm1': sp.simplify(ser1.coeff(mu, 0)), 'dgm1': sp.simplify(ser1.coeff(mu, 1))}
    out = {kk: sp.nsimplify(sp.expand_log(sp.simplify(v), force=True)) if v.has(sp.log) else v
           for kk, v in out.items()}
    return out


def X0_of_s():
    """X0 = a a' Deta^2/4 with H=1, Deta = 1/a' - 1/a, a' = a s  -> function of s only."""
    ap = a*s
    return sp.simplify(a*ap*(1/ap - 1/a)**2/4)


# ------------------------------------------------------------------ integration of Laurent poly x {1, ln s, ln(1-s)}
def integrate_s(expr, mmax):
    """int_eps^1 expr ds, expr = sum_p s^p (c0 + c1 Ls + c2 L1)."""
    expr = sp.expand(expr)
    res = 0
    for term in sp.Add.make_args(expr):
        c, rest = term.as_independent(s, Ls, L1)
        pw_ls = sp.degree(rest, Ls) if rest.has(Ls) else 0
        pw_l1 = sp.degree(rest, L1) if rest.has(L1) else 0
        sp_part = rest.subs({Ls: 1, L1: 1})
        p = sp.degree(sp_part*s**10, s) - 10 if sp_part != 1 else 0
        assert sp.simplify(sp_part - s**p) == 0, term
        if pw_ls == 0 and pw_l1 == 0:
            res += c*Ipow(p)
        elif pw_ls == 1 and pw_l1 == 0:
            res += c*Iln(p)
        elif pw_ls == 0 and pw_l1 == 1:
            res += c*Il1(p, mmax)
        else:
            raise ValueError(term)
    return sp.expand(res)


def lnX0_expr():
    """ln X0 in terms of Ls = ln s, L1 = ln(1-s)  (derived from X0_of_s)."""
    X0 = X0_of_s()
    e = sp.expand_log(sp.log(sp.factor(X0)), force=True)
    e = e.subs(sp.log(1 - s), L1).subs(sp.log(s - 1), L1).subs(sp.log(s), Ls)
    return sp.expand(e)


def integrand(K, f):
    """s-integrand (Laurent poly in s times {1, Ls, L1}) of S_K[f] = a^(K-4) int_eps^1 (...) ds."""
    G = g_series()
    X0 = X0_of_s()
    base = s**(K - 5)*(1 - s)**3
    lnX0 = lnX0_expr()
    if f == 'lnx':          # d/dlam at 0 of g X0^lam  = g'(0)  (g(0)=0)
        assert G['g0'] == 0
        e = G['dg0']*base
    elif f == 'ln2x':       # d^2/dlam^2 at 0 = g''(0) + 2 g'(0) ln X0
        e = (G['d2g0'] + 2*G['dg0']*lnX0)*base
    elif f == '1/x':        # value at -1 = g(-1) / X0
        e = G['gm1']*sp.cancel(base/X0)
    elif f == 'lnx/x':      # d/dlam at -1 = [g'(-1) + g(-1) ln X0] / X0
        e = (G['dgm1'] + G['gm1']*lnX0)*sp.cancel(base/X0)
    else:
        raise ValueError(f)
    return sp.expand(e)


def S(K, f, order=6, a_init=1):
    """Exact expansion of S_K[f] through a^(-order) (ln a counted as O(1)); a_init = a(eta_i)."""
    mmax = order + K + 1
    I = integrate_s(integrand(K, f), mmax)
    a_init = sp.nsimplify(a_init)
    res = sp.expand(a**(K - 4)*I.subs({eps: a_init/a, Le: sp.log(a_init) - La}))
    res = sp.expand(sp.expand_log(res, force=True))
    return truncate(res, order)


# ------------------------------------------------------------------ utilities
def apower(t):
    t = t.subs(La, 2)  # logs do not count
    c, e = sp.Mul(t).as_coeff_exponent(a)
    return e


def truncate(f, n):
    """keep terms a^m with m >= -n (powers of ln a do not count)."""
    out = 0
    for t in sp.Add.make_args(sp.expand(f)):
        if apower(t) >= -n:
            out += t
    return sp.expand(out)


def leading_dropped(full, n):
    """the largest term of `full` that is dropped by truncate(full, n)."""
    rest = sp.expand(full - truncate(full, n))
    if rest == 0:
        return sp.Integer(0)
    m = max(apower(t) for t in sp.Add.make_args(rest))
    return sp.expand(sum(t for t in sp.Add.make_args(rest) if apower(t) == m))


def d_a(f):
    """total a-derivative with La = ln a."""
    return sp.expand(sp.diff(f, a) + sp.diff(f, La)/a)
