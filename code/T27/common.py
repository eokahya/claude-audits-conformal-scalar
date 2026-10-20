"""
common.py -- T27 shared helpers (sympy only).  No physics input lives here; printed inputs are in
printed_inputs.py.

Contents
  * D, eps, gE (Euler's constant) and the three D-dependent building blocks of the printed d_i of Paper B
        G = Gamma(D/2)/((D-4)(D-3)),   R = Gamma(D-1)/Gamma(D/2),   P = pi*cot(pi*D/2);
  * laurent(expr): exact Laurent data at D = 4 + eps,  expr = A/eps + B + C*gamma + O(eps)  ->  (A, B, C);
  * a test-function operator calculus in conformal coordinates of the rescaled frame, used to decompose
    local operators (acting on delta^D(x-x') from the left) into the basis
        E1 = a^2 Box^2, E2 = H^2 a^2 Box, E3 = H^4 a^2, E4 = H^2 Lap, E5 = H a d0 Box, E6 = H^3 a d0
    (plus Lap Box and H a^-1 Lap d0 when needed).  Box is the D-dimensional de Sitter d'Alembertian
        Box = a^-2 ( -d0^2 - (D-2) H a d0 + Lap ),   d0 a = H a^2,
    which is the operator of Paper B Eq. (55) and of (148)-(150).  The time variable is a itself
    (d0 = H a^2 d/da), so that symbolic powers a^n combine exactly.  A local kernel L_x delta^D(x-x')
    acts on a test function phi(x') as L phi; factors a'^m in front are moved to the right of L
    (L a'^m delta = L a^m delta), which is the kernel rule used throughout.
  * flat-measure adjoints of the basis operators (Box^dagger = a^D Box a^-D), used for the x <-> x'
    symmetry analysis.
Runtime: imported only.
"""
import sympy as sp

D = sp.Symbol('D')
eps = sp.Symbol('epsilon')
gE = sp.EulerGamma

G = sp.gamma(D / 2) / ((D - 4) * (D - 3))
R = sp.gamma(D - 1) / sp.gamma(D / 2)
P = sp.pi * sp.cot(sp.pi * D / 2)


def laurent(expr):
    """Return (A, B, C) with expr(D=4+eps) = A/eps + B + C*EulerGamma + O(eps); exact rationals expected."""
    ex = sp.sympify(expr).subs(D, 4 + eps)
    s = sp.series(ex, eps, 0, 1).removeO()
    s = sp.expand(sp.simplify(sp.expand(s)))
    A = sp.nsimplify(s.coeff(eps, -1))
    rest = sp.expand(s - A / eps)
    C = sp.nsimplify(rest.coeff(gE))
    B = sp.nsimplify(sp.expand(rest - C * gE))
    if B.free_symbols or A.free_symbols or C.free_symbols:
        raise ValueError('non-numeric Laurent data: %s %s %s' % (A, B, C))
    return A, B, C


def fmt_laurent(t):
    A, B, C = t
    return 'A=%s  B=%s  C(gamma)=%s' % (A, B, C)


# ----------------------------------------------------------------------------------------------
# test-function operator calculus
a, H, k = sp.symbols('a H k', positive=True)
X = sp.Symbol('X')
g = sp.Function('g')
PHI = g(a) * sp.exp(sp.I * k * X)          # generic test function (one spatial direction suffices)


def d0(f):
    return H * a ** 2 * sp.diff(f, a)


def lap(f):
    return sp.diff(f, X, 2)


def box(f):
    return sp.expand(a ** -2 * (-d0(d0(f)) - (D - 2) * H * a * d0(f) + lap(f)))


BASIS_NAMES = ['E1_a2Box2', 'E2_H2a2Box', 'E3_H4a2', 'E4_H2Lap', 'E5_Had0Box', 'E6_H3ad0']
BASIS_EXTRA = ['E7_LapBox', 'E8_Hainv_Lapd0']


def apply_basis(name, f):
    if name == 'E1_a2Box2':
        return a ** 2 * box(box(f))
    if name == 'E2_H2a2Box':
        return H ** 2 * a ** 2 * box(f)
    if name == 'E3_H4a2':
        return H ** 4 * a ** 2 * f
    if name == 'E4_H2Lap':
        return H ** 2 * lap(f)
    if name == 'E5_Had0Box':
        return H * a * d0(box(f))
    if name == 'E6_H3ad0':
        return H ** 3 * a * d0(f)
    if name == 'E7_LapBox':
        return lap(box(f))
    if name == 'E8_Hainv_Lapd0':
        return H / a * lap(d0(f))
    raise KeyError(name)


def apply_adjoint(name, f):
    """Flat-measure adjoint L^dagger of basis operator L, applied to f.  Box^dagger = a^D Box a^-D,
    d0^dagger = -d0, Lap^dagger = Lap, multiplication operators are self-adjoint."""
    if name == 'E1_a2Box2':
        return a ** D * box(box(a ** (2 - D) * f))
    if name == 'E2_H2a2Box':
        return H ** 2 * a ** D * box(a ** (2 - D) * f)
    if name == 'E3_H4a2':
        return H ** 4 * a ** 2 * f
    if name == 'E4_H2Lap':
        return H ** 2 * lap(f)
    if name == 'E5_Had0Box':
        return -H * a ** D * box(a ** (-D) * d0(a * f))
    if name == 'E6_H3ad0':
        return -H ** 3 * d0(a * f)
    if name == 'E7_LapBox':
        return lap(a ** D * box(a ** (-D) * f))
    if name == 'E8_Hainv_Lapd0':
        return -H * lap(d0(f / a))
    raise KeyError(name)


_G = [sp.Symbol('G%d' % i) for i in range(6)]


def _to_poly(expr):
    ex = sp.expand(sp.powsimp(sp.expand(expr * sp.exp(-sp.I * k * X)), force=True))
    for n in range(5, 0, -1):
        ex = ex.subs(sp.Derivative(g(a), (a, n)), _G[n])
    ex = ex.subs(g(a), _G[0])
    return sp.expand(sp.powsimp(ex, force=True))


def decompose(expr, names=None):
    """Write the local operator whose action on PHI is `expr` as sum_j c_j E_j (constant c_j, which may
    depend on D only).  Returns dict name -> c_j, or raises if expr is not in the span."""
    names = names or BASIS_NAMES
    cs = sp.symbols('c0:%d' % len(names))
    combo = sum(c * apply_basis(nm, PHI) for c, nm in zip(cs, names))
    diff = _to_poly(expr - combo)
    eqs = []
    dd = sp.collect(diff, _G + [k], evaluate=False)
    for val in dd.values():
        v = sp.expand(sp.powsimp(val, force=True))
        groups = {}
        for t in sp.Add.make_args(v):
            c, rest = t.as_independent(a, H)
            groups[rest] = groups.get(rest, 0) + c
        eqs += list(groups.values())
    sol = sp.solve(eqs, cs, dict=True)
    if not sol:
        raise ValueError('expression not in the span of %s' % names)
    return {nm: sp.factor(sol[0].get(c, 0)) for nm, c in zip(names, cs)}


def vec(dec, names=None):
    names = names or BASIS_NAMES
    return sp.Matrix([dec.get(nm, 0) for nm in names])
