"""common.py -- shared SymPy machinery for task T10 (counterterms for the rescaled CC scalar).

Purpose
    Helper functions used by every T10 script: coordinates, the scale factor, the de Sitter
    d'Alembertian built from the printed coefficients, Euler-Lagrange (= second variation)
    operators, flat-measure adjoints, a canonical form for expressions with symbolic D,
    and the decomposition of an operator into a basis of local structures acting on
    delta^D(x-x').

Conventions (Paper A = arXiv:1409.7753v2, Paper B = arXiv:1704.05880v3)
    * conformal time eta is the symbol t (negative); spatial coordinates x1, x2, x3.
      D enters only through powers of a and through the coefficients of Box; no trace
      delta_ii = D-1 ever occurs in the T10 identities, so three explicit spatial
      coordinates are enough for identities with symbolic D.
    * a = -1/(H eta), d_0 a = H a^2 (Paper A after (4)).
    * Box = c_tt a^-2 d_0^2 + c_t H a^-1 d_0 + c_lap a^-2 Lap, printed (A (62) = B (55)):
      c_tt = -1, c_t = -(D-2), c_lap = 1.
    * A kernel K(x,x') = K_x delta^D(x-x') is identified with the operator K acting on a
      test function f(eta, x): K(x,x') applied to f(x') and integrated over x' gives K f.
      The vertex of a quadratic action S[phi] is delta^2 S/delta phi(x) delta phi(x'),
      whose operator is the Euler-Lagrange expression E[phi] = delta S/delta phi(x)
      (linear in phi): E[phi] = K phi.
    * Flat-measure adjoint: K^dagger g = E_f[g K f]  (Euler-Lagrange derivative wrt f).
      The kernel is symmetric under x <-> x' iff K^dagger = K.

Basis of local structures (all a's to the left; the operators act on delta^D(x-x')):
    S1 = a^2 Box^2        S2 = H^2 a^2 Box      S3 = H^4 a^2         S4 = H^2 Lap
    S5 = H a d_0 Box      S6 = H^3 a d_0        S7 = Lap Box         S8 = a^-2 Lap^2
    S9 = H a^-1 d_0 Lap
S1-S6 are the six structures named in the task; S7-S9 complete the list of operators of
the same dilatation weight (a^2 x [rotation-invariant operator of mass dimension 4 built
from a^-1 d_mu and H], with d_0^2 eliminated through Box).

Runtime: imported by the other scripts (no output of its own).
"""
import sympy as sp
from sympy.calculus.euler import euler_equations

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
t = sp.Symbol('t', negative=True)          # conformal time eta < 0
X1, X2, X3 = sp.symbols('x1 x2 x3', real=True)
XS = (X1, X2, X3)
COORDS = (t, X1, X2, X3)
A_ = sp.Symbol('A', positive=True)         # placeholder for a(eta) in canonical forms

a = -1/(H*t)

f = sp.Function('f')(*COORDS)
g = sp.Function('g')(*COORDS)
phi = sp.Function('phi')(*COORDS)          # physical (un-rescaled) field  varphi
pt = sp.Function('pt')(*COORDS)            # rescaled field  phi-tilde

STRUCT_NAMES = ['a^2 Box^2', 'H^2 a^2 Box', 'H^4 a^2', 'H^2 Lap', 'H a d0 Box',
                'H^3 a d0', 'Lap Box', 'a^-2 Lap^2', 'H a^-1 d0 Lap']


def d0(F):
    return sp.diff(F, t)


def lap(F):
    return sum(sp.diff(F, xi, 2) for xi in XS)


def flat_box(F):
    """eta^{mu nu} d_mu d_nu F = -d_0^2 F + Lap F."""
    return -sp.diff(F, t, 2) + lap(F)


def flat_grad_sq(F):
    """eta^{mu nu} d_mu F d_nu F."""
    return -d0(F)**2 + sum(sp.diff(F, xi)**2 for xi in XS)


def spatial_grad_sq(F):
    return sum(sp.diff(F, xi)**2 for xi in XS)


def make_box(box_coeffs, Dv=None):
    """Return the operator F -> Box F from the coefficients {c_tt, c_t, c_lap} (functions of D).
    Dv: optional numerical value of D."""
    c = {k: (sp.sympify(v) if Dv is None else sp.sympify(v).subs(D, Dv)) for k, v in box_coeffs.items()}

    def box(F):
        return (c['c_tt']*sp.diff(F, t, 2) + c['c_lap']*lap(F))/a**2 + c['c_t']*H/a*sp.diff(F, t)
    return box


def EL(L, F):
    """Euler-Lagrange expression delta S/delta F of the density L (flat measure d^D x)."""
    return sp.expand(euler_equations(L, [F], COORDS)[0].lhs)


def adjoint(Kf, F=f, G=g):
    """Flat-measure adjoint: given the expression K F (linear in F), return K^dagger G."""
    return EL(G*Kf, F)


def _dsym(d, name):
    cnt = [0, 0, 0, 0]
    if isinstance(d, sp.Derivative):
        for v, n in d.variable_count:
            cnt[COORDS.index(v)] += n
    return sp.Symbol('%s_%d%d%d%d' % (name, cnt[0], cnt[1], cnt[2], cnt[3]))


def canon(expr, funcs=(f,)):
    """Canonical form: derivatives of the given functions -> symbols, eta -> -1/(H A) with A = a > 0,
    powers combined. For local structures of definite weight the result is a Laurent polynomial in A."""
    expr = sp.expand(expr)
    rep = {}
    for F in funcs:
        name = F.func.__name__
        for d in expr.atoms(sp.Derivative):
            if d.expr == F:
                rep[d] = _dsym(d, name)
        rep[F] = _dsym(F, name)
    expr = expr.xreplace(rep)
    expr = expr.subs(t, -1/(H*A_))
    expr = sp.expand(sp.powsimp(sp.expand(expr), force=True))
    return expr


def is_zero(expr, funcs=(f,)):
    e = canon(expr, funcs)
    if e == 0:
        return True
    return sp.simplify(e) == 0


def linear_equations(expr, unknowns, funcs=(f,), shift=None):
    """Coefficient equations of expr (linear in the unknowns): one equation per (power of A, derivative symbol).
    Powers of A may be symbolic (e.g. A**(D/2)); distinct exponents are treated as independent functions,
    which is correct for generic D."""
    e = sp.expand(canon(expr, funcs))
    if e == 0:
        return []
    gens = sorted(e.free_symbols - set(unknowns) - {D, H, A_}, key=str)
    groups = {}
    for term in sp.Add.make_args(e):
        pd = term.as_powers_dict()            # sums the exponents of equal bases, e.g. A**D * A**-2 -> A: D-2
        ex = pd.pop(A_, sp.Integer(0))
        c = sp.Mul(*[b**p for b, p in pd.items()])
        indep, dep = c.as_independent(*gens, as_Add=False) if gens else (c, sp.Integer(1))
        key = (sp.simplify(ex), dep)
        groups[key] = groups.get(key, 0) + indep
    return [sp.expand(v) for v in groups.values() if sp.expand(v) != 0]


def solve_checked(eqs, unknowns):
    """sp.solve for a linear system, with back-substitution into EVERY equation.
    (sp.solve silently drops equations that contain none of the unknowns, e.g. '-H**4 = 0', and would then
    report a spurious solution.)  Free unknowns are set to 0.  Returns a dict or None if inconsistent."""
    sol = sp.solve(eqs, unknowns, dict=True)
    if not sol:
        return None
    s = {k: sol[0].get(k, sp.Integer(0)) for k in unknowns}
    s = {k: sp.sympify(v).subs({u: 0 for u in unknowns if u not in sol[0]}) for k, v in s.items()}
    if any(sp.simplify(sp.sympify(e).subs(s)) != 0 for e in eqs):
        return None
    return s


def decompose(expr, basis, funcs=(f,), prefix='k'):
    """Solve expr = sum_j k_j basis_j for constants k_j (functions of D only). Returns list or None
    (None if expr is not in the span; checked by back-substitution into all coefficient equations)."""
    ks = sp.symbols('%s0:%d' % (prefix, len(basis)))
    eqs = linear_equations(sum(k*b for k, b in zip(ks, basis)) - expr, ks, funcs)
    s = solve_checked(eqs, ks)
    if s is None:
        return None
    return [sp.factor(sp.simplify(s[k])) for k in ks]


def structures(box, F=f, n=9):
    """The basis structures S1..S9 applied to F (all a's to the left)."""
    bF = box(F)
    S = [a**2*box(bF), H**2*a**2*bF, H**4*a**2*F, H**2*lap(F), H*a*d0(bF), H**3*a*d0(F),
         lap(bF), lap(lap(F))/a**2, H/a*d0(lap(F))]
    return S[:n]


def fmt_vec(v, names=STRUCT_NAMES):
    return ', '.join('%s: %s' % (n, sp.factor(c)) for n, c in zip(names, v) if c != 0) or '0'
