"""k2common.py -- shared helpers for the K2 post-audit comparison (local ln(aa') terms, counterterms).

Purpose
    Exact-in-D operator algebra for local kernels of the rescaled field phi~ = a^{D/2-1} phi on de Sitter
    in conformal coordinates, used by the check_K2*.py scripts of this folder.

Conventions (identical in Glavan, Miao, Prokopec, Woodard, PRD 101, 106016 (2020) [GMPW] and in the audit)
    * spacelike signature, a = -1/(H eta), d_0 a = H a^2, flat d'Alembertian  d^2 = -d_0^2 + Lap;
    * de Sitter scalar d'Alembertian  Box F = a^-D d_mu(a^{D-2} eta^{mu nu} d_nu F)
          = -a^-2 d_0^2 F - (D-2) H a^-1 d_0 F + a^-2 Lap F           (audit T10, A (62) = B (55));
    * a local kernel K(x,x') = O_x delta^D(x-x') (all scale factors to the LEFT of the derivatives) is
      identified with the operator O:   int d^Dx' K(x,x') F(x') = O F(x);
    * test functions F = f(eta) exp(i k.x) in D-1 space dimensions, so Lap -> -k^2 (exact in D);
    * the T10 structures (audit notation)
          S1 = a^2 Box^2, S2 = H^2 a^2 Box, S3 = H^4 a^2, S4 = H^2 Lap, S5 = H a d_0 Box, S6 = H^3 a d_0,
          S7 = Lap Box,   S8 = a^-2 Lap^2,  S9 = H a^-1 d_0 Lap.
    * GMPW's counterterm structures (their (107)-(110)) as operators:
          d^2 d'^2 [delta/(a a')]  ->  F |-> d^2 ( a^-2 d^2 F )      (= vertex of J1 = (1/2) a^-2 (d^2 phi~)^2)
          d.d' delta               ->  F |-> -d^2 F
          grad.grad' delta         ->  F |-> -Lap F
          a^2 delta                ->  F |-> a^2 F

Main objects
    D, H, k, eta, f, a_of_eta;  d0, lap, d2, box;  S_op(j);  decompose(op, nmax);  adjoint(coeffs)
Expected result: no output when imported.
"""
import sympy as sp

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
k = sp.Symbol('k', positive=True)
eta = sp.Symbol('eta', negative=True)
f = sp.Function('f')
a_of_eta = -1/(H*eta)


def d0(F):
    return sp.diff(F, eta)


def lap(F):
    return -k**2*F


def d2(F):
    return -sp.diff(F, eta, 2) + lap(F)


def box(F, Dval=D):
    a = a_of_eta
    return -a**-2*sp.diff(F, eta, 2) - (Dval - 2)*H*a**-1*sp.diff(F, eta) + a**-2*lap(F)


def S_op(j, Dval=D):
    """Return the T10 structure S_j as a python function F -> S_j F (exact in D)."""
    a = a_of_eta
    B = lambda F: box(F, Dval)
    table = {
        1: lambda F: a**2*B(B(F)),
        2: lambda F: H**2*a**2*B(F),
        3: lambda F: H**4*a**2*F,
        4: lambda F: H**2*lap(F),
        5: lambda F: H*a*d0(B(F)),
        6: lambda F: H**3*a*d0(F),
        7: lambda F: lap(B(F)),
        8: lambda F: a**-2*lap(lap(F)),
        9: lambda F: H*a**-1*d0(lap(F)),
    }
    return table[j]


def V_J1(F):
    """GMPW (107): -i alpha d^2 d'^2[i delta/(aa')] ... as the operator F -> d^2(a^-2 d^2 F)."""
    return d2(a_of_eta**-2*d2(F))


def V_P2(F):
    """Vertex of P2 = -(1/2) H^2 d phi~ . d phi~ :  H^2 d^2 (T10)."""
    return H**2*d2(F)


def _coeff_vector(expr, nmax=4, kmax=2):
    """Coefficients of f^{(n)}(eta) k^{2m} in expr (expr linear in f and its derivatives)."""
    expr = sp.expand(expr)
    vec = {}
    for n in range(nmax + 1):
        dn = sp.Derivative(f(eta), (eta, n)) if n > 0 else f(eta)
        cn = sp.expand(expr.coeff(dn)) if n > 0 else None
        if n == 0:
            # remove all derivative terms, keep the f(eta) coefficient
            tmp = expr
            for m in range(1, nmax + 1):
                tmp = tmp.subs(sp.Derivative(f(eta), (eta, m)), 0)
            cn = sp.expand(tmp.coeff(f(eta)))
        for m in range(kmax + 1):
            vec[(n, m)] = sp.simplify(sp.expand(cn).coeff(k, 2*m))
    return vec


def decompose(op, structures=(1, 2, 3, 4, 5, 6, 7, 8, 9), Dval=D):
    """Solve op = sum_j c_j S_j for constant c_j (exact in D); return dict j -> c_j or None if impossible."""
    F = f(eta)
    target = _coeff_vector(op(F))
    cs = sp.symbols('c1:%d' % (max(structures) + 1))
    combo = 0
    for j in structures:
        combo += cs[j - 1]*S_op(j, Dval)(F)
    cand = _coeff_vector(combo)
    eqs = []
    for key in target:
        e = sp.simplify(sp.expand(cand[key] - target[key]))
        if e != 0:
            # coefficients depend on eta (through a); require equality as functions of eta
            num = sp.numer(sp.together(e))
            poly = sp.Poly(sp.expand(num), eta)
            eqs += [sp.expand(c) for c in poly.all_coeffs()]
    unknowns = [cs[j - 1] for j in structures]
    sol = sp.solve(eqs, unknowns, dict=True)
    if not sol:
        return None
    sol = sol[0]
    return {j: sp.factor(sp.simplify(sol.get(cs[j - 1], cs[j - 1]))) for j in structures}
