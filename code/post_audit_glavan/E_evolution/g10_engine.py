# PROVENANCE: unchanged copy of code/G10/g10_engine.py of the audit (copied for task E of the post-audit comparison,
# code/post_audit_glavan/E_evolution). Only these comment lines were added; the code below is byte-identical.
"""g10_engine.py -- G10 helper: an independent light-cone engine for the Paper C key integrals.

Purpose
    Exact closed forms (all orders in 1/a) and an independent numerical quadrature for
        S_K[f](a) = -(i H^4/16 pi^2) int_{eta_i}^0 d eta' a'^K int d^3x' { f(y++/4) - f(y+-/4) }
    (the column of C Tables IV-VII), for f in {ln x, ln^2 x, 1/x, ln x/x}, K = 1..4, plus the
    1/x^2 pair and an extra ln a' weight needed for the corrected / printed tables.  Units H = 1,
    a(eta_i) = 1, x = y/4.  This route is new for G10: it uses neither the identities (45)-(46)
    (the KW08/T30 route) nor the analytic continuation in x^lambda (T30/T31 power route).

Method (route L, "light-cone distributions")
    Inside the past light cone x_{++} = x + i0, x_{+-} = x - i0 with x = (aa'/4)(r^2 - Deta^2) real.
    With r^2 dr = g(x) dx, g(x) = 4 (aa')^(-3/2) sqrt(X0 + x), X0 = aa' Deta^2/4, the d^3x' integral
    becomes 4 pi int_{-X0}^inf g(x) Delta f(x) dx with the boundary-value jumps
        Delta ln x = 2 pi i theta(-x),   Delta ln^2 x = 4 pi i theta(-x) ln|x|,
        Delta 1/x  = -2 pi i delta(x),   Delta ln x/x = 2 pi i d/dx[theta(-x) ln|x|],
        Delta 1/x^2 = 2 pi i delta'(x).
    The x-integrals are elementary in X0.  With s = a'/a one has X0 = (1-s)^2/(4s) and aa' = a^2 s,
    and every S_K reduces to int_{1/a}^1 ds s^p (1-s)^n {1, ln s, ln(1-s)}, which is done exactly here
    (antiderivatives; Li2(1/a) appears only for p = -1).  Result: exact functions of a built from
    a, ln a, ln(1 - 1/a), Li2(1/a), pi^2, ln 2.

Method (route Q, numerical, no distribution theory)
    For fixed a' the jump integral int g Delta f dx equals the closed contour integral of g(x) f(x)
    around the segment [-X0, 0] (circle |x| = X0 started and ended at the branch point -X0, where g = 0);
    = 2 i Im int_{upper half circle, -X0 -> X0} g f dx.  The circle integral is done by Gauss-Legendre in
    double precision (substitution theta = pi(1 - t^2) removes the sqrt endpoint), the a' integral by
    mpmath tanh-sinh.  This tests the jump formulas above and the exact integrator independently.

Main functions
    S_exact(K, f)            exact sympy expression in the symbol a          (f in 'ln','ln2','W','L')
    S_series(K, f, M)        expansion through a^-M; ln a -> symbol La
    S_lnaprime_series(K,f,M) same with the extra weight ln a' (f = 'W' only)
    pair_W2_exact()          a^2 S_2 - 2 a S_3 + S_4 for f = 1/x^2 (finite only as this combination)
    Dop(expr), Dop_series    Box/H^2 at k = 0: -(a^2 d_a^2 + 4 a d_a)
    S_quad(K, f, a)          route Q (float)

Expected result / runtime
    No output when imported.  Import < 1 s.
"""
import cmath
import math
import sympy as sp
import mpmath as mp

a = sp.Symbol('a', positive=True)
La = sp.Symbol('La', positive=True)       # ln a in series expressions
s = sp.Symbol('s', positive=True)
Ls, L1s = sp.symbols('Ls L1s')            # ln s, ln(1-s) inside integrands
eps, Le, L1e, Li2e = sp.symbols('epsilon Le L1e Li2e')   # 1/a, ln eps, ln(1-eps), Li2(eps)
LN2 = sp.log(2)

# ---------------------------------------------------------------- constants of the inner x-integrals
u = sp.Symbol('u', positive=True)
# Beta-function derivatives: int_0^1 u^(b-1)... -> B(1,c)[psi(1) - psi(1+c)], c = 3/2 and 1/2.
# (sympy's integrate returns wrong signs/branches for these two integrals, so they are fixed by hand
#  and checked by mpmath quadrature right here.)
C1 = -sp.Rational(16, 9) + sp.Rational(4, 3)*sp.log(2)                     # int_0^1 sqrt(1-u) ln u du
C2 = -4 + 4*sp.log(2)                                                       # int_0^1 ln u/sqrt(1-u) du
assert abs(mp.quad(lambda t: mp.sqrt(1 - t)*mp.log(t), [0, 1]) - mp.mpf(sp.N(C1, 30))) < 1e-12
assert abs(mp.quad(lambda t: mp.log(t)/mp.sqrt(1 - t), [0, 1]) - mp.mpf(sp.N(C2, 30))) < 1e-12


def _H(n):
    return sum(sp.Rational(1, k) for k in range(1, n + 1))


# ---------------------------------------------------------------- exact int_eps^1 s^p {1, ln s, ln(1-s)}
def A(p):
    if p == -1:
        return -Le
    return (1 - eps**(p + 1))/sp.Integer(p + 1)


def B(p):
    if p == -1:
        return -Le**2/2
    q = sp.Integer(p + 1)
    return -1/q**2 - eps**(p + 1)*(Le/q - 1/q**2)


def C(p):
    """int_eps^1 s^p ln(1-s) ds, exact (antiderivatives derived in the G10 notes)."""
    if p >= 0:
        q = p + 1
        F = lambda S, LS1: (S**q - 1)*LS1/q - sum(S**j/sp.Integer(j) for j in range(1, q + 1))/q
        return -_H(q)/q - F(eps, L1e)
    if p == -1:
        return -sp.pi**2/6 + Li2e
    q = -p - 1                                   # p = -q-1, q >= 1
    def G(S, LS, LS1):
        return (1 - S**(-q))*LS1/q - (LS - sum(S**(1 - j)/sp.Integer(j - 1) for j in range(2, q + 1)))/q
    return _H(q - 1)/sp.Integer(q) - G(eps, Le, L1e)


def integrate_s(expr):
    """exact int_{eps}^1 ds expr, expr a polynomial in Ls, L1s (degree <= 1 in total) times Laurent
    polynomial in s."""
    expr = sp.expand(expr)
    res = 0
    for term in sp.Add.make_args(expr):
        c, rest = term.as_independent(s, Ls, L1s)
        pw = sp.Poly(rest, Ls, L1s).monoms() if rest.has(Ls, L1s) else [(0, 0)]
        dLs = sp.degree(rest, Ls) if rest.has(Ls) else 0
        dL1 = sp.degree(rest, L1s) if rest.has(L1s) else 0
        if dLs + dL1 > 1:
            raise ValueError('product of logs not supported: %s' % term)
        sp_part = rest.subs({Ls: 1, L1s: 1})
        cs, e = sp_part.as_coeff_exponent(s)
        c = c*cs
        p = int(e)
        if dLs:
            res += c*B(p)
        elif dL1:
            res += c*C(p)
        else:
            res += c*A(p)
    return sp.expand(res)


# ---------------------------------------------------------------- integrands of S_K in the s variable
LNX0 = 2*L1s - Ls - 2*LN2


def integrand(K, f):
    """S_K[f] = a^(K-4) int_{1/a}^1 ds integrand(K, f)   (prefactors of route L included)"""
    if f == 'ln':
        return sp.Rational(1, 6)*s**(K - 5)*(1 - s)**3
    if f == 'W':
        return -s**(K - 4)*(1 - s)
    if f == 'ln2':
        return sp.Rational(1, 2)*s**(K - 5)*(1 - s)**3*(sp.Rational(2, 3)*LNX0 + C1)
    if f == 'L':
        return -sp.Rational(1, 2)*s**(K - 4)*(1 - s)*(2*LNX0 + C2)
    raise ValueError(f)


def to_exact(expr):
    return expr.subs({Le: -sp.log(a), L1e: sp.log(1 - 1/a), Li2e: sp.polylog(2, 1/a)}).subs(eps, 1/a)


def to_series(expr, M):
    ser_L1 = -sum(eps**k/sp.Integer(k) for k in range(1, M + 8))
    ser_Li = sum(eps**k/sp.Integer(k)**2 for k in range(1, M + 8))
    e = sp.expand(expr.subs({Le: -La, L1e: ser_L1, Li2e: ser_Li}).subs(eps, 1/a))
    return truncate(e, M)


def S_raw(K, f, lnaprime=False):
    ig = integrand(K, f)
    if lnaprime:                                  # weight ln a' = ln a + ln s
        if f != 'W':
            raise ValueError('ln a\' weight implemented for 1/x only')
        return a**(K - 4)*(Le*0 + integrate_s(ig*Ls)) + a**(K - 4)*sp.Symbol('LNA')*integrate_s(ig)
    return a**(K - 4)*integrate_s(ig)


def S_exact(K, f, lnaprime=False):
    e = S_raw(K, f, lnaprime)
    return to_exact(e).subs(sp.Symbol('LNA'), sp.log(a))


def S_series(K, f, M=6, lnaprime=False):
    e = S_raw(K, f, lnaprime)
    e = sp.expand(e.subs(sp.Symbol('LNA'), -Le))
    return to_series(e, M)


def pair_W2_raw():
    """a^2 S_2[1/x^2] - 2 a S_3[1/x^2] + S_4[1/x^2]: route L gives -2 a^(K-4) int s^(K-3)/(1-s) for each K;
    the combination has integrand -2 (1 - 2 s + s^2)/(s (1-s)) = -2 (1-s)/s."""
    return integrate_s(-2*(1 - s)/s)


def pair_W2_exact():
    return to_exact(pair_W2_raw())


def pair_W2_series(M=6):
    return to_series(pair_W2_raw(), M)


# ---------------------------------------------------------------- operators
def d_a_series(f):
    return sp.expand(sp.diff(f, a) + sp.diff(f, La)/a)


def Dop_series(f):
    return sp.expand(-(a**2*d_a_series(d_a_series(f)) + 4*a*d_a_series(f)))


def Dop(f):
    return -(a**2*sp.diff(f, a, 2) + 4*a*sp.diff(f, a))


def apower(t):
    t = t.subs(La, 1)
    c, e = t.as_coeff_exponent(a)
    return e


def truncate(f, n):
    out = 0
    for t in sp.Add.make_args(sp.expand(f)):
        if apower(t) >= -n:
            out += t
    return sp.expand(out)


# ---------------------------------------------------------------- route Q: numerical contour quadrature
_GL = None


def _gl_nodes(n=48):
    """Gauss-Legendre nodes/weights on [0, 1] (mpmath.gauss_quadrature, converted to floats)."""
    global _GL
    if _GL is None or len(_GL[0]) != n:
        X, W = mp.gauss_quadrature(n, 'legendre')
        _GL = ([float((x + 1)/2) for x in X], [float(w/2) for w in W])
    return _GL


FUN = {'ln': lambda z: cmath.log(z),
       'ln2': lambda z: cmath.log(z)**2,
       'W': lambda z: 1/z,
       'L': lambda z: cmath.log(z)/z,
       'W2': lambda z: 1/z**2}


def jump_integral(f, X0, aap):
    """int_{-X0}^inf g(x) [f(x+i0) - f(x-i0)] dx = 2 i Im int_{upper half circle} g f dx (route Q)."""
    xs, ws = _gl_nodes()
    F = FUN[f]
    tot = 0j
    for t, w in zip(xs, ws):
        th = math.pi*(1 - t*t)                    # theta: pi -> 0 as t: 0 -> 1
        dth = -2*math.pi*t                        # d theta/dt
        z = X0*cmath.exp(1j*th)
        g = 4*aap**-1.5*cmath.sqrt(X0 + z)
        tot += w*g*F(z)*1j*z*dth
    return 2j*tot.imag


def S_quad(K, f, aval):
    """route Q: S_K[f](a) = -(i/4 pi) int_1^a da' a'^(K-2) jump_integral   (H = 1, eta_i = -1)"""
    aval = float(aval)

    def outer(ap):
        ap = float(ap)
        X0 = (aval - ap)**2/(4*aval*ap)
        if X0 == 0.0:
            return 0.0
        J = jump_integral(f, X0, aval*ap)
        return ((-1j/(4*math.pi))*ap**(K - 2)*J).real
    pts = [1.0] + [p for p in (2.0, 5.0, 10.0, 0.5*aval, 0.9*aval) if 1.0 < p < aval] + [aval]
    pts = sorted(set(pts))
    return float(mp.quad(outer, pts))
