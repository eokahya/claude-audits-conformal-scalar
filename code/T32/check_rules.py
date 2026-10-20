"""check_rules.py -- T32: the late-time rules C (28)-(33) for the printed and the derived operator.

Purpose
    Substitute each printed particular solution of C (28)-(33) into the printed operator
    d_t^2 + 3 H d_t (k^2/a^2 dropped at late times) and report the residual; derive the exact
    particular solutions for the operator d_t^2 + c H d_t with c = 3 (printed) and c = 1 (derived
    from C (26), see check_operator.py).  (28) and (31) are the rules used for C (56).

Method (sympy, exact; independent of derived.py)
    With theta = a d/da one has d_t = H theta, so d_t^2 + c H d_t = H^2 (theta^2 + c theta).
    For each source s(a) the ansatz is a combination of a^n ln^m a; the residual of the printed
    solution is (theta^2 + 3 theta) u_printed - s.  sympy.dsolve is used as an independent
    confirmation of the general solution for the combined source a (A ln a + B).

Expected result
    (28), (29), (30), (32), (33) are exact particular solutions of the printed operator;
    (31) is not: residual + a/4, i.e. the correct subleading term is -5a/(16 H^2), not -a/(4 H^2).
    For c = 1: a -> a/(2H^2), a ln a -> (a ln a)/(2H^2) - 3a/(4H^2), 1 -> ln a/H^2, 1/a resonant.
    Runtime ~3 s.
"""
import sympy as sp

a = sp.Symbol('a', positive=True)
L = sp.log(a)
th = lambda f: sp.expand(a*sp.diff(f, a))
op = lambda f, c: sp.expand(th(th(f)) + c*th(f))

printed = {          # source : printed solution (H = 1), C (28)-(33)
    'a': (a, a/4),
    '1': (sp.Integer(1), L/3),
    '1/a': (1/a, -1/(2*a)),
    'a ln a': (a*L, a*L/4 - a/4),
    'ln a': (L, L**2/6 - L/9),
    'ln a/a': (L/a, -L/(2*a) - 1/(4*a)),
}
print('Printed rules (28)-(33) substituted into theta^2 + 3 theta (printed operator, H = 1):')
for lab, (src, sol) in printed.items():
    res = sp.simplify(op(sol, 3) - src)
    print(f'   source {lab:7s}: residual = {res}')

# exact particular solutions from the ansatz a^n (alpha ln^2 a + beta ln a + gamma)
al, be, ga = sp.symbols('alpha beta gamma')


def solve_part(src, n, c):
    ans = a**n*(al*L**2 + be*L + ga)
    eqs = sp.expand((op(ans, c) - src)/a**n)
    eqs = sp.Poly(eqs.subs(L, sp.Symbol('l')), sp.Symbol('l')).all_coeffs()
    sol = sp.solve(eqs, [al, be, ga], dict=True)
    if not sol:
        return None
    s0 = sol[0]
    out = ans.subs(s0)
    free = out.free_symbols & {al, be, ga}
    return sp.simplify(out.subs({f: 0 for f in free}))     # drop homogeneous pieces


nmap = {'a': 1, '1': 0, '1/a': -1, 'a ln a': 1, 'ln a': 0, 'ln a/a': -1}
for c in (3, 1):
    print(f'Exact particular solutions for theta^2 + {c} theta (multiply by 1/H^2):')
    for lab, (src, _) in printed.items():
        print(f'   source {lab:7s} -> {solve_part(src, nmap[lab], c)}')

# dsolve cross-check for the combined source a (A ln a + B), in N = ln a
N = sp.Symbol('N', real=True)
A, B = sp.symbols('A B', real=True)
y = sp.Function('y')
for c in (3, 1):
    ode = sp.Eq(y(N).diff(N, 2) + c*y(N).diff(N), sp.exp(N)*(A*N + B))
    gsol = sp.dsolve(ode).rhs
    part = sp.expand(gsol.subs({sp.Symbol('C1'): 0, sp.Symbol('C2'): 0}))
    print(f'dsolve, c = {c}: particular part = {sp.collect(part, [N*sp.exp(N), sp.exp(N)])}')
