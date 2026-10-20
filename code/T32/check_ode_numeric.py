"""check_ode_numeric.py -- T32: numerical ODE checks of u~1 for the combined source.

Purpose
    Integrate the one-loop mode equation numerically for the combined late-time source built from the
    printed Totals (weights (1, 1, 1/12)) and compare the late-time solution with
      (a) the printed rules (28) + (31),
      (b) the exact particular solution of the printed operator d_t^2 + 3 H d_t,
      (c) the exact particular solution of the derived operator d_t^2 + H d_t;
    and check the operator itself by integrating the conformal-time equation C (26) directly.

Method (mpmath, 30 digits; independent of the sympy derivation)
    Units H = 1, u~0(0,k) = 1, N = ln a = H t.  Source (right-hand side of (27)):
        S(N) = (A N e^N + B e^N)/(16 pi^2),   A = -1201/40,  B = 42827/240.
    1. t-form:  u'' + c u' + khat^2 e^{-2N} u = S(N),  u(0) = u'(0) = 0,  c in {3, 1}, khat in {0, 1}.
       Extract  r(N) = [u(N) - q1 N e^N]/e^N  with the exact q1 = A/((1+c) 16 pi^2); r(N) must tend to
       the coefficient q0 of a in the particular solution (corrections ~ e^{-N}).
    2. eta-form: C (26) with RHS(26) = -a^2 RHS(27):  d_eta^2 u = a^2 S(a) - khat^2 u, a = -1/eta,
       from eta = -1 (a = 1) to a = e^8, same initial data; compare with the t-form solutions.
    The source is the late-time form at all times; this tests the late-time rules and the operator,
    not the early-time behaviour of the true source.

Expected result
    c = 3: r(N) -> (B - 5A/4)/(64 pi^2) (exact particular solution), not (B - A)/(64 pi^2) (printed (31)).
    c = 1: r(N) -> (B - 3A/2)/(32 pi^2).  khat = 1 changes only decaying terms.
    The eta-form solution coincides with the c = 1 t-form solution (relative difference ~1e-20) and
    differs from the c = 3 one at O(1).  Runtime ~1-2 min.
"""
import mpmath as mp

mp.mp.dps = 30
A = mp.mpf(-1201)/40
B = mp.mpf(42827)/240
pi2 = 16*mp.pi**2


def S(N):
    return (A*N*mp.e**N + B*mp.e**N)/pi2


def solve_t(c, khat):
    f = lambda N, y: [y[1], S(N) - c*y[1] - khat**2*mp.e**(-2*N)*y[0]]
    return mp.odefun(f, 0, [mp.mpf(0), mp.mpf(0)])


print('Source: S = (A N e^N + B e^N)/(16 pi^2), A =', mp.nstr(A, 10), ' B =', mp.nstr(B, 15))
targets = {3: {'printed (31)': (B - A)/(4*pi2), 'exact': (B - mp.mpf(5)/4*A)/(4*pi2)},
           1: {'exact': (B - mp.mpf(3)/2*A)/(2*pi2)}}
sol_t = {}
for c in (3, 1):
    q1 = A/((1 + c)*pi2)
    for khat in (0, 1):
        sol = solve_t(c, khat)
        sol_t[(c, khat)] = sol
        print(f'c = {c}, khat = {khat}:  q1 (exact, coefficient of a ln a) = {mp.nstr(q1, 12)}')
        for N in (8, 12, 16, 20):
            u = sol(N)[0]
            r = (u - q1*N*mp.e**N)/mp.e**N
            line = f'    N = {N:2d}: r(N) = {mp.nstr(r, 15)}'
            for lab, val in targets[c].items():
                line += f'   r - q0[{lab}] = {mp.nstr(r - val, 6)}'
            print(line)

print('eta-form, C (26) integrated directly (khat = 0 and 1), compared with the t-form at the same a:')
for khat in (0, 1):
    def f_eta(eta, y):
        a = -1/eta
        return [y[1], a**2*S(mp.log(a)) - khat**2*y[0]]
    sol_eta = mp.odefun(f_eta, -1, [mp.mpf(0), mp.mpf(0)])
    for N in (4, 6, 8):
        eta_N = -mp.e**(-N)
        ue = sol_eta(eta_N)[0]
        u1 = sol_t[(1, khat)](N)[0]
        u3 = sol_t[(3, khat)](N)[0]
        print(f'    khat = {khat}, N = {N}: u_eta = {mp.nstr(ue, 15)}   rel.diff to c=1: {mp.nstr((ue - u1)/u1, 3)}'
              f'   rel.diff to c=3: {mp.nstr((ue - u3)/u3, 6)}')
