# PROVENANCE: unchanged copy of code/G12/g12_local.py of the audit (copied for task E of the post-audit comparison,
# code/post_audit_glavan/E_evolution). Only these comment lines were added; the code below is byte-identical.
"""g12_local.py -- G12 helper: local delta^4 structures acting on the tree mode, and exact late-time rules.

Purpose
    (i) For a local kernel K(x,x') = w(x,x') O_x delta^4(x-x') inside -i M~^2 (rescaled frame, D = 4, H = 1),
        compute the right-hand side of the mode equation (C.27') it produces on the tree mode, exactly in
        k and a, and its non-falling part.  (ii) Exact late-time particular solutions of
        (theta^2 + c theta) P = src, theta = a d/da, for the derived operator (c = 1, ledger T29-1) and
        the printed operator of C (27) (c = 3).

Conventions (derived in the G12 notes; inputs: C (26)-(27), the SK rule T29-4, M~^2 = i(-i M~^2)):
    tree mode u0 = e^{-ik eta}/sqrt(2k) (C (23)); g(x) = e^{-ik eta} e^{ik x1}  (u0/u0(0,k) times the phase);
    a = -1/eta;  covariant scalar d'Alembertian  Box f = a^-2 d^2 f - 2 a^-1 d_0 f   (d^2 = -d_0^2 + d_1^2);
    T10 structures (all a's to the left, kernel = O_x delta^4):
        S1 = a^2 Box^2, S2 = a^2 Box, S3 = a^2, S4 = Lap, S5 = a d0 Box, S6 = a d0,
        S7 = Lap Box, S8 = a^-2 Lap^2, S9 = a^-1 d0 Lap   (H = 1; Lap = d_1^2 here).
    int d^4x' w O_x delta^4(x-x') g(x') = O_x[w(x,x) g] for w depending on x' only through a'
        (w = 1: O g;  w = ln(aa'): ln a O g + O(ln a g)).
    A term  +i kappa^2 c K  in -i M~^2  gives  M~^2 = -kappa^2 c K, hence
        RHS(27) = -a^-2 int M~^2 u0 e^{...} = +kappa^2 c a^-2 (O-action on g) e^{-ik x1}  [units kappa^2 u0(0,k) H^4].
Main functions
    box, S_op(j), act(j, weight), rhs(j, weight), nonfalling(expr)       (sympy, symbol eps = 1/a)
    late_solution(src_nonfalling, c)   exact particular solution for src = s0 + s1 ln a (+ s2 ln^2 a)
Expected result: no output when imported.
"""
import sympy as sp

k = sp.Symbol('k', positive=True)
eta = sp.Symbol('eta', negative=True)
x1 = sp.Symbol('x1', real=True)
eps = sp.Symbol('epsilon', positive=True)      # 1/a
La = sp.Symbol('La', positive=True)            # ln a (for results)
a_ = -1/eta
g = sp.exp(-sp.I*k*eta)*sp.exp(sp.I*k*x1)


def d0(f):
    return sp.diff(f, eta)


def lap(f):
    return sp.diff(f, x1, 2)


def d2(f):
    return -sp.diff(f, eta, 2) + lap(f)


def box(f):
    return a_**-2*d2(f) - 2*a_**-1*d0(f)


S_OPS = {
    1: lambda f: a_**2*box(box(f)),
    2: lambda f: a_**2*box(f),
    3: lambda f: a_**2*f,
    4: lambda f: lap(f),
    5: lambda f: a_*d0(box(f)),
    6: lambda f: a_*d0(f),
    7: lambda f: lap(box(f)),
    8: lambda f: a_**-2*lap(lap(f)),
    9: lambda f: a_**-1*d0(lap(f)),
}
S_NAMES = {1: 'S1 = a^2 Box^2', 2: 'S2 = H^2 a^2 Box', 3: 'S3 = H^4 a^2', 4: 'S4 = H^2 Lap', 5: 'S5 = H a d0 Box',
           6: 'S6 = H^3 a d0', 7: 'S7 = Lap Box', 8: 'S8 = a^-2 Lap^2', 9: 'S9 = H a^-1 d0 Lap'}

# T10 / C vertices at D = 4:  V[P1] = S1 + 2 S2 + 4 S5,  V[P2] = S2 + 2 S6 = H^2 d^2,  V[P3] = S3,  V[P4] = S4
VERTICES = {'V[P1]': {1: 1, 2: 2, 5: 4}, 'V[P2]': {2: 1, 6: 2}, 'V[P3]': {3: 1}, 'V[P4]': {4: 1}}


def act(j, weight='1'):
    """O_j acting on g, with weight w(x,x') = 1 or ln(aa')"""
    O = S_OPS[j]
    if weight == '1':
        return O(g)
    if weight == 'ln':
        La_eta = sp.log(a_)
        return La_eta*O(g) + O(La_eta*g)
    raise ValueError(weight)


def rhs(j, weight='1'):
    """RHS(27) per unit coefficient of +i kappa^2 (w S_j) delta^4 in -i M~^2, units kappa^2 u0(0,k) H^4, as a
    function of eps = 1/a (and La)"""
    e = sp.expand(sp.simplify(a_**-2*act(j, weight)*sp.exp(-sp.I*k*x1)))
    e = e.subs(sp.log(-1/eta), La).subs(sp.log(-eta), -La)
    e = e.subs(eta, -eps)
    e = sp.expand(sp.expand_log(sp.simplify(e), force=True))
    e = e.subs(sp.log(eps), -La)               # ln a = -ln eps
    return sp.expand(e)


def rhs_combo(combo, weight='1'):
    return sp.expand(sum(c*rhs(j, weight) for j, c in combo.items()))


def nonfalling(expr):
    """non-falling part (eps^0 terms, with La) of an expression in eps = 1/a and La; exp(ik eps) expanded"""
    e = sp.expand(expr)
    ser = sp.series(e, eps, 0, 1).removeO()
    return sp.expand(sp.simplify(ser.subs(eps, 0) if not ser.has(1/eps) else ser))


def late_solution(src, c):
    """exact particular solution P(La) of (theta^2 + c theta) P = src(La), src a polynomial in La (non-falling,
    a^0 sector); theta = d/dLa on functions of La.  Resonant (a^0) ansatz P = sum_n p_n La^(n+1)."""
    src = sp.expand(src)
    deg = sp.degree(src, La) if src.has(La) else 0
    ps = sp.symbols(f'p0:{deg + 1}')
    P = sum(ps[n]*La**(n + 1) for n in range(deg + 1))
    eq = sp.expand(sp.diff(P, La, 2) + c*sp.diff(P, La) - src)
    sol = sp.solve([eq.coeff(La, n) for n in range(deg + 1)], ps, dict=True)[0]
    return sp.expand(P.subs(sol))


def late_solution_growing(A, B, c):
    """exact particular solution of (theta^2 + c theta) P = A a La + B a: P = alpha a La + beta a"""
    al, be = sp.symbols('alpha beta')
    a = sp.Symbol('a', positive=True)
    # theta(a La) = a La + a, theta(a) = a
    th = lambda e: sp.expand(a*sp.diff(e, a))
    P = al*a*sp.log(a) + be*a
    eq = sp.expand(th(th(P)) + c*th(P) - A*a*sp.log(a) - B*a)
    eq = eq.subs(sp.log(a), La)
    sol = sp.solve([eq.coeff(La, 1).coeff(a, 1), eq.coeff(La, 0).coeff(a, 1)], [al, be], dict=True)[0]
    return sp.simplify(sol[al]), sp.simplify(sol[be])
