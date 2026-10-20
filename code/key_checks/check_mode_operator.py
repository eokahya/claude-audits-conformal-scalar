"""check_mode_operator.py -- key check 4 (Paper C): the mode operator of C (27) and the late-time particular solutions.

Paper C = S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 96, 105003 (2017), arXiv:1708.01831.  Findings S39, S40.

The equation.  Paper C works with the rescaled field phi~ = a phi on g~ = eta + kappa h, for which the effective field
equation is flat:  d^2 phi~ - int d^4x' M~^2(x;x') phi~(x') = 0  (C (9), (20), (26)).  A plane wave u~(eta) e^{ik.x}
therefore obeys  (-d_eta^2 - k^2) u~ = source.  With physical time t (dt = a d eta, a = e^{Ht} = -1/(H eta)):
    -d_eta^2 - k^2 = -a^2 [ d_t^2 + H d_t + k^2/a^2 ]                                         (derived)
C (27) prints d_t^2 + 3H d_t + k^2/a^2, the physical-frame operator of the MINIMALLY coupled scalar (KW08).  In the
physical frame the conformal mode u = u~/a does have friction 3H, but only together with the conformal mass 2H^2 = xi R.

At late times the source of u~1 is a sum of terms a^p (ln a)^m, and with d_t = H a d/da the operator is
    O_c = d_t^2 + c H d_t = H^2 [ a^2 d^2/da^2 + (1 + c) a d/da ],   c = 1 (derived) or c = 3 (printed),
with homogeneous solutions 1 and a^-c.  The particular solutions for the sources a ln a, a and 1 decide C (56):
the printed rules are C (31) a ln a -> a ln a/(4H^2) - a/(4H^2), C (28) a -> a/(4H^2), C (29) 1 -> ln a/(3H^2).
Audit code: ../T29/check_mode_equation.py, ../T29/check_particular_symbolic.py, ../G12/.   Runtime: about 1 s (sympy).
Each output line states a claim of the audit; PASS means that this script reproduces it.
"""
import sympy as sp

H, k = sp.symbols('H k', positive=True)
eta = sp.Symbol('eta', negative=True)                 # conformal time, eta < 0
t, a = sp.symbols('t a', positive=True)               # physical time and scale factor
ok_all = True

def report(ok, text):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(('PASS  ' if ok else 'FAIL  ') + text)

# 1. The operator, for an arbitrary function F(eta): d_t = (1/a) d_eta because dt = a d eta
F = sp.Function('F')(eta)
a_eta = -1/(H*eta)
dt = lambda f: sp.diff(f, eta)/a_eta
conformal = -sp.diff(F, eta, 2) - k**2*F                               # the flat operator of C (26)
derived = -a_eta**2*(dt(dt(F)) + H*dt(F) + k**2/a_eta**2*F)
printed = -a_eta**2*(dt(dt(F)) + 3*H*dt(F) + k**2/a_eta**2*F)
report(sp.simplify(conformal - derived) == 0,
       '[S39] -d_eta^2 - k^2 = -a^2 [d_t^2 + H d_t + k^2/a^2] for every F(eta): the friction is H d_t')
report(sp.simplify(printed - conformal - (-2*a_eta**2*H*dt(F))) == 0,
       'the printed d_t^2 + 3H d_t differs from it by the extra friction 2H d_t (times -a^2)')

# 2. The tree mode C (23) must solve the zeroth-order equation
u0 = sp.exp(-sp.I*k*eta)/sp.sqrt(2*k)
res_der = sp.simplify(dt(dt(u0)) + H*dt(u0) + k**2/a_eta**2*u0)
res_pri = sp.simplify((dt(dt(u0)) + 3*H*dt(u0) + k**2/a_eta**2*u0)/u0)
print(f'   tree mode u~0 = exp(-ik eta)/sqrt(2k):  derived operator -> {res_der};  printed operator -> '
      f'({sp.simplify(res_pri.subs(eta, -1/(H*a)))}) u~0')
report(res_der == 0 and sp.simplify(res_pri + 2*sp.I*k*H/a_eta) == 0,
       'the derived operator annihilates the tree mode; the printed one leaves -2ikH u~0/a')

# 3. Physical frame u = u~/a (a = e^{Ht}): the 3H friction comes with the conformal mass 2H^2
u = sp.Function('u')(t)
at = sp.exp(H*t)
lhs = sp.diff(at*u, t, 2) + H*sp.diff(at*u, t) + k**2/at**2*(at*u)
report(sp.simplify(lhs - at*(sp.diff(u, t, 2) + 3*H*sp.diff(u, t) + 2*H**2*u + k**2/at**2*u)) == 0,
       '[d_t^2 + H d_t + k^2/a^2](a u) = a [d_t^2 + 3H d_t + 2H^2 + k^2/a^2] u: 3H d_t only with xi R = 2H^2')

# 4. Late-time particular solutions, by an ansatz a^p (polynomial in ln a)
L = sp.log(a)
O = lambda c, f: H**2*(a**2*sp.diff(f, a, 2) + (1 + c)*a*sp.diff(f, a))

def particular(c, p, m):
    """Solution of O_c u = a^p (ln a)^m without the homogeneous pieces 1 and a^-c."""
    al = sp.symbols(f'al0:{m + 2}')
    trial = a**p*sum(al[j]*L**j for j in range(m + 2))
    eq = sp.expand(sp.simplify((O(c, trial) - a**p*L**m)/a**p))
    sol = sp.solve(sp.Poly(eq, L).coeffs(), al, dict=True)[0]
    return sp.expand(trial.subs(sol).subs({x: 0 for x in al}))

SOURCES = {'a ln a': (1, 1), 'a': (1, 0), '1': (0, 0)}
PRINTED = {'a ln a': a*L/(4*H**2) - a/(4*H**2), 'a': a/(4*H**2), '1': L/(3*H**2)}    # C (31), (28), (29)
EXPECT = {1: {'a ln a': a*L/(2*H**2) - 3*a/(4*H**2), 'a': a/(2*H**2), '1': L/H**2},
          3: {'a ln a': a*L/(4*H**2) - 5*a/(16*H**2), 'a': a/(4*H**2), '1': L/(3*H**2)}}
print('   particular solutions u~1 (homogeneous pieces dropped):')
print(f'   {"source":8s} {"derived d_t^2 + H d_t":34s} {"printed d_t^2 + 3H d_t":34s} printed rule in C')
sol = {c: {n: particular(c, *pm) for n, pm in SOURCES.items()} for c in (1, 3)}
for n in SOURCES:
    print(f'   {n:8s} {str(sol[1][n]):34s} {str(sol[3][n]):34s} {str(PRINTED[n])}')
report(all(sp.simplify(sol[c][n] - EXPECT[c][n]) == 0 for c in (1, 3) for n in SOURCES),
       'derived operator: a ln a -> a ln a/(2H^2) - 3a/(4H^2), a -> a/(2H^2), 1 -> ln a/H^2;  printed operator: '
       'a ln a -> a ln a/(4H^2) - 5a/(16H^2), a -> a/(4H^2), 1 -> ln a/(3H^2)')
resid = {n: sp.simplify(O(3, PRINTED[n]) - a**SOURCES[n][0]*L**SOURCES[n][1]) for n in SOURCES}
print(f'   printed rules inserted into their own operator (c = 3), residual: {resid}')
report(resid['a'] == 0 and resid['1'] == 0 and sp.simplify(resid['a ln a'] - a/4) == 0,
       '[S40] C (28), (29) solve the printed operator, but C (31) does not even do that: it solves a ln a + a/4 '
       '(the a term should be -5a/(16H^2))')
report(all(sp.simplify(O(1, PRINTED[n]) - a**SOURCES[n][0]*L**SOURCES[n][1]) != 0 for n in SOURCES),
       'none of the printed rules solves the derived operator; a constant source gives ln a/H^2, three times C (29)')
print('   (with the correct operator a constant source s0 gives u~1 = s0 ln a/H^2, which resums to a^{nu - 1/2},')
print('    a mass shift; the a ln a and a sources come only from the printed tables, see check_late_time.py)')
print('ALL CHECKS PASS' if ok_all else 'NOT ALL CHECKS PASS')
