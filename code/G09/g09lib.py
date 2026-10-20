"""g09lib.py -- G09 engine: contact (delta-function) content of D = 4 distributions built from the
nonlocal tables of Papers A and B.

Objects.  A table row is   c * A(a,a') * H^h * Lap^j Box^k [ g(x) ],   x = y/4 = a a' H^2 Dx^2 / 4,
with A a polynomial in a = a(eta), a' = a(eta') written to the LEFT of the derivatives (the a' factors
commute with the x-derivatives), Box the D = 4 de Sitter d'Alembertian (A (62)) and Lap the flat spatial
Laplacian, both acting on x.  The row functions g are
    'om'  : 1/x                    = x^-nu                at nu = 1,
    'lam' : ln(x)/x                = -d/dnu x^-nu         at nu = 1,
    'ell' : ln x                   = -d/dnu x^-nu         at nu = 0,
    'w2'  : P(a,a') x^-nu at nu = 2 (only used with P = (a-a')^2 times a polynomial; locally integrable).
The operators act on these locally integrable functions as distributions.

Exponent scheme (derived in the chapter G09.tex).  Away from coincidence
    Lap^j Box^k [x^-nu] = sum_M C_M(nu) a^alpha a'^beta x^-(nu+i),       M = (alpha, beta, i),
with polynomials C_M(nu) (pointwise engine, `pointwise`).  Each monomial T_M(nu) = a^alpha a'^beta x^-(nu+i),
continued analytically in nu, is a distribution with simple poles at nu + i = 2 + n (n = 0, 1, ...), residue
R_M = Res a^alpha a'^beta x^-s at s = s0 = 2+n (`residue`).  Since x^-nu is locally integrable for nu < 2,
O[x^-nu] is analytic there, so  sum_M C_M(nu0) R_M = 0  for every row (pole check), and
    O[1/x]   = sum_M [ C_M(1) F_M + C_M'(1) R_M ],
    O[ln x/x]= - sum_M [ C_M'(1) F_M + C_M(1) F_M' + (1/2) C_M''(1) R_M ]        (F = finite parts).
For a combination of rows that vanishes pointwise the F, F' terms cancel identically and the distribution is
the canonical local kernel  sum_M R_M [ sum_om C_M' - (1/2) sum_lam C_M'' - (1/2) sum_ell C_M'' ].
For a single row this defines its contact content in the exponent scheme (scheme dependent unless the
pointwise part is locally integrable, e.g. Box^k acting on 1/x).

Residues.  x^-s = (4/H^2)^s (aa')^-s (Dx^2)^-s with Dx^2 = -Deta^2 + r^2 (Feynman prescription, as in the
papers: d^2 (1/Dx^2) = 4 pi^2 i delta^4, equivalently the delta of A (105)/(109)).
  Res_{s=2+n} (Dx^2)^-s = i pi^2 (d^2)^n delta^4 / (4^n n! (n+1)!);
  Deta^j (Dx^2)^-s = [ d0 (Deta^(j-1) (Dx^2)^(1-s)) - (j-1) Deta^(j-2) (Dx^2)^(1-s) ] / (2(s-1));
  a'^g = a^g sum_j (-1)^j (g)_j / j! (H a Deta)^j     (exact Taylor series of a(eta') about eta).
Local kernels are stored in the canonical form  sum c_{PQ}(a, H) d0^P Lap^Q delta^4(x-x')  (coefficients on the
left, derivatives on x), and decomposed on the basis of T10:
  S1 a^2 Box^2, S2 H^2 a^2 Box, S3 H^4 a^2, S4 H^2 Lap, S5 H a d0 Box, S6 H^3 a d0, S7 Lap Box, S8 a^-2 Lap^2,
  S9 H a^-1 Lap d0   (acting on delta^4(x-x')).
Counterterm span (T10, D = 4): V[P1] = S1 + 2 S2 + 4 S5, V[P2] = S2 + 2 S6 (= H^2 d^2), S3, S4.
x<->x' symmetric kernels: s5 = 4 s1, s6 = 2 s2 - 4 s1, s9 = 4 s7.
"""
from functools import lru_cache
import sympy as sp

a, ap, H, nu = sp.symbols('a ap H nu', positive=True)
R = sp.Rational
I = sp.I
PI2 = sp.pi**2

# ----------------------------------------------------------------------------------------------------------
# pointwise engine
# ----------------------------------------------------------------------------------------------------------
GINFO = {'om': (1, 0), 'lam': (1, 1), 'ell': (0, 1), 'w2': (2, 0)}     # g -> (nu0, number of -d/dnu)


def pointwise(astruct, h, k, j):
    """Lap^j Box^k [x^-nu] times astruct(a,a') H^h, away from coincidence.
    Returns {(alpha, beta, i): C(nu)} meaning sum C a^alpha a'^beta x^-(nu+i) (C contains the H powers)."""
    terms = {0: sp.Integer(1)}                       # i -> coefficient (function of a, ap, nu, H)
    for _ in range(k):                               # Box x^-s = H^2 [ s(s-1) x^-(s+1) + s(3-s) x^-s ]
        new = {}
        for i, c in terms.items():
            s = nu + i
            new[i + 1] = new.get(i + 1, 0) + H**2*s*(s - 1)*c
            new[i] = new.get(i, 0) + H**2*s*(3 - s)*c
        terms = new
    for _ in range(j):                               # Lap x^-s = aa'H^2 s(s-1/2) x^-(s+1) + H^2 s(s+1)(a-a')^2/4 x^-(s+2)
        new = {}
        for i, c in terms.items():
            s = nu + i
            new[i + 1] = new.get(i + 1, 0) + a*ap*H**2*s*(s - R(1, 2))*c
            new[i + 2] = new.get(i + 2, 0) + H**2*s*(s + 1)*(a - ap)**2/4*c
        terms = new
    out = {}
    for i, c in terms.items():
        poly = sp.Poly(sp.expand(astruct*H**h*c), a, ap)
        for (al, be), cc in poly.terms():
            key = (al, be, i)
            out[key] = sp.expand(out.get(key, 0) + cc)
    return {k_: v for k_, v in out.items() if v != 0}


# ----------------------------------------------------------------------------------------------------------
# residues of Deta^j (Dx^2)^-s and of a^alpha a'^beta x^-s
# ----------------------------------------------------------------------------------------------------------
@lru_cache(maxsize=None)
def eres(j, s0):
    """Res_{s=s0} Deta^j (Dx^2)^-s as {(p, q): number}  <->  sum number d0^p (d^2)^q delta^4(x-x')."""
    if s0 < 2 or j < 0:
        return {}
    if j == 0:
        n = s0 - 2
        return {(0, n): I*PI2/(4**n*sp.factorial(n)*sp.factorial(n + 1))}
    out = {}
    for (p, q), c in eres(j - 1, s0 - 1).items():
        out[(p + 1, q)] = out.get((p + 1, q), 0) + c/(2*(s0 - 1))
    if j >= 2:
        for (p, q), c in eres(j - 2, s0 - 1).items():
            out[(p, q)] = out.get((p, q), 0) - (j - 1)*c/(2*(s0 - 1))
    return {k_: sp.nsimplify(v) for k_, v in out.items() if v != 0}


def to_canonical(pq_dict, coeff):
    """coeff * sum c d0^p (d^2)^q delta  ->  {(P, Q): coefficient} with d^2 = -d0^2 + Lap."""
    out = {}
    for (p, q), c in pq_dict.items():
        for r in range(q + 1):
            key = (p + 2*(q - r), r)
            out[key] = out.get(key, 0) + coeff*c*sp.binomial(q, r)*(-1)**(q - r)
    return out


@lru_cache(maxsize=None)
def residue(al, be, s0):
    """Res_{s=s0} a^al a'^be x^-s as a canonical local kernel {(P,Q): coeff(a,H)}."""
    n = s0 - 2
    if n < 0:
        return {}
    g = be - s0
    out = {}
    for jj in range(0, 2*n + 1):
        cj = (-1)**jj*sp.rf(g, jj)/sp.factorial(jj)*H**jj
        if cj == 0:
            continue
        pref = cj*(4/H**2)**s0*a**(al + be - 2*s0 + jj)
        for key, v in to_canonical(eres(jj, s0), pref).items():
            out[key] = out.get(key, 0) + v
    return {k_: sp.expand(v) for k_, v in out.items() if sp.expand(v) != 0}


def ladd(L, M, f=1):
    out = dict(L)
    for k_, v in M.items():
        out[k_] = sp.expand(out.get(k_, 0) + f*v)
    return {k_: v for k_, v in out.items() if v != 0}


# ----------------------------------------------------------------------------------------------------------
# rows, contents and pointwise sums
# ----------------------------------------------------------------------------------------------------------
def row_terms(row):
    """row = (coef, astruct, h, k, j, gtype).  Returns (nu0, e, {M: C(nu)})."""
    coef, astr, h, k, j, gt = row
    nu0, e = GINFO[gt]
    pw = pointwise(astr, h, k, j)
    return nu0, e, {M: sp.expand(coef*C) for M, C in pw.items()}


def row_content(row, check_pole=True):
    """Exponent-scheme contact content of one row (canonical local kernel).  Raises if the pole check fails."""
    nu0, e, pw = row_terms(row)
    pole, loc = {}, {}
    for (al, be, i), C in pw.items():
        s0 = nu0 + i
        Rm = residue(al, be, s0)
        if not Rm:
            continue
        pole = ladd(pole, Rm, C.subs(nu, nu0))
        if e == 0:
            loc = ladd(loc, Rm, sp.diff(C, nu).subs(nu, nu0))
        else:
            loc = ladd(loc, Rm, -R(1, 2)*sp.diff(C, nu, 2).subs(nu, nu0))
    if check_pole and pole:
        raise ValueError('pole check failed for row %s: %s' % (str(row), pole))
    return loc


def pointwise_sum(rows):
    """Pointwise value of sum of rows: {(alpha, beta, s, logpower): coefficient}; empty <=> null combination."""
    out = {}
    for row in rows:
        nu0, e, pw = row_terms(row)
        for (al, be, i), C in pw.items():
            s = nu0 + i
            if e == 0:
                vals = {0: C.subs(nu, nu0)}
            else:                                     # -d/dnu [C x^-nu-i] = -C' x^-s + C ln x x^-s
                vals = {0: -sp.diff(C, nu).subs(nu, nu0), 1: C.subs(nu, nu0)}
            for lp, v in vals.items():
                key = (al, be, s, lp)
                out[key] = sp.expand(out.get(key, 0) + v)
    return {k_: v for k_, v in out.items() if v != 0}


def content(rows):
    loc = {}
    for row in rows:
        loc = ladd(loc, row_content(row))
    return loc


# ----------------------------------------------------------------------------------------------------------
# local-kernel algebra and the S basis
# ----------------------------------------------------------------------------------------------------------
DELTA = {(0, 0): sp.Integer(1)}


def lmul(f, L):
    return {k_: sp.expand(f*v) for k_, v in L.items() if sp.expand(f*v) != 0}


def ld0(L):
    out = {}
    for (P, Q), c in L.items():
        out[(P, Q)] = out.get((P, Q), 0) + sp.diff(c, a)*H*a**2        # d0 a = H a^2
        out[(P + 1, Q)] = out.get((P + 1, Q), 0) + c
    return {k_: sp.expand(v) for k_, v in out.items() if sp.expand(v) != 0}


def llap(L):
    return {(P, Q + 1): c for (P, Q), c in L.items()}


def lbox(L):
    t = ladd(lmul(-1, ld0(ld0(L))), lmul(-2*H*a, ld0(L)))
    t = ladd(t, llap(L))
    return lmul(a**-2, t)


S = {
    'S1': lmul(a**2, lbox(lbox(DELTA))),
    'S2': lmul(H**2*a**2, lbox(DELTA)),
    'S3': lmul(H**4*a**2, DELTA),
    'S4': lmul(H**2, llap(DELTA)),
    'S5': lmul(H*a, ld0(lbox(DELTA))),
    'S6': lmul(H**3*a, ld0(DELTA)),
    'S7': llap(lbox(DELTA)),
    'S8': lmul(a**-2, llap(llap(DELTA))),
    'S9': lmul(H/a, llap(ld0(DELTA))),
}
SNAMES = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8', 'S9']


def decompose(L, unit=1):
    """Write a canonical local kernel L as sum sigma_j S_j.  Returns ({Sj: sigma_j/unit}, leftover)."""
    sig = sp.symbols('g1:10')
    trial = {}
    for nm, sj in zip(SNAMES, sig):
        trial = ladd(trial, S[nm], sj)
    eqs = []
    keys = set(trial) | set(L)
    for k_ in keys:
        diff = sp.expand(trial.get(k_, 0) - L.get(k_, 0))
        if diff != 0:
            num, den = sp.fraction(sp.together(diff))
            eqs += sp.Poly(sp.expand(num), a).coeffs()
    sol = sp.solve(eqs, sig, dict=True)
    if not sol:
        return None, 'no solution (kernel outside span S1..S9)'
    sol = sol[0]
    res = {nm: sp.nsimplify(sp.simplify(sol.get(sj, 0)/unit)) for nm, sj in zip(SNAMES, sig)}
    free = [sj for sj in sig if sj not in sol]
    return res, ('free symbols %s' % free if free else '')


def symmetric_ok(s):
    """x<->x' symmetry relations at D = 4 (T10): s5 = 4 s1, s6 = 2 s2 - 4 s1, s9 = 4 s7."""
    return (sp.simplify(s['S5'] - 4*s['S1']) == 0 and sp.simplify(s['S6'] - 2*s['S2'] + 4*s['S1']) == 0
            and sp.simplify(s['S9'] - 4*s['S7']) == 0)


def counterterm_coords(s):
    """If s lies in span{V[P1], V[P2], S3, S4}, return (c1, c2, c3, c4) (D = 4), else None."""
    c1 = s['S1']
    c2 = s['S2'] - 2*c1
    ok = (sp.simplify(s['S5'] - 4*c1) == 0 and sp.simplify(s['S6'] - 2*c2) == 0
          and s['S7'] == 0 and s['S8'] == 0 and s['S9'] == 0)
    return (c1, c2, s['S3'], s['S4']) if ok else None


# unit of the S coefficients for a table entry: -iM~^2 > W H^4/(4pi)^4 sum sigma_j S_j = i kappa^2 sum h_j S_j/16pi^2
# with sigma_j = (i pi^2/H^4) * s_j  ->  h_j = (W/kappa^2) s_j/16.
SIGMA_UNIT = I*PI2/H**4


def h_values(L, w_over_k2):
    """Contact content L of a table (in table units) -> h_j in units i kappa^2 S_j/(16 pi^2), B/C sign."""
    s, left = decompose(L, SIGMA_UNIT)
    if s is None:
        return None, left
    return {nm: sp.nsimplify(w_over_k2*v/16) for nm, v in s.items()}, left


def transpose(L):
    """Kernel K(x,x') -> K(x',x) for a canonical local kernel: c(eta) d0^P Lap^Q delta  ->  (-1)^P d0^P Lap^Q [c delta]."""
    out = {}
    for (P, Q), c in L.items():
        t = {(0, 0): c}
        for _ in range(P):
            t = ld0(t)
        for _ in range(Q):
            t = llap(t)
        out = ladd(out, t, (-1)**P)
    return out
