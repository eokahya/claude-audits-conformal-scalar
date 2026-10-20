"""
propagation_leading.py -- informational: size of the change that the corrected
Table VII eps1 row induces in the leading (1/y)^{D-2} coefficient of the eps1
components f_eps1(3a), f_eps1(3c) of Paper A, Table XVI (which copy Table VII).

Inputs
    Corrected minus printed Table VII eps1 row:  Delta = -8(D-1) I^2[K2],
    K2 = I[F'X''] + I^2[F'X'''] with X = A or C (derived in check_symbolic.py).
    Leading terms (A.48), (A.50), (A.63): F, A, C all start with
    N (4/y)^{D/2-1},  N = H^{D-2} Gamma(D/2-1)/(4 pi)^{D/2}.
    Only these leading terms contribute to the (1/y)^{D-2} power of I^2[K2]
    (subleading terms give (1/y)^{D-3} or softer).
Method
    Exact symbolic power counting with I[y^s] = y^{s+1}/(s+1) (dimensional
    regularization: non-integer powers, no integration constants).
Output
    The coefficient c(D) in  Delta_(3x) = c(D) H^{2D-4} pi^{-D} Gamma(D/2-1)^2 (1/y)^{D-2},
    the same for both X = A and X = C.  The change of the Table XVI Total is
    (C3a + C3c) c(D) in these units; C3a, C3c are taken from (A.67)/(A.60) by task T05/T08
    and are NOT fixed here.  Value at D = 4 also printed.
Runtime  < 2 s.
"""
import sympy as sp
from common import y, D, I, d

N = sp.Symbol('N')
F = N*(4/y)**(D/2 - 1)
X = F
K2 = I(sp.expand(d(F)*d(X, 2), power_exp=False)) + I(sp.expand(d(F)*d(X, 3), power_exp=False), 2)
Delta = -8*(D - 1)*I(K2, 2)
# coefficient of N^2 4^{D-2} y^{2-D}
c = sp.simplify(sp.powsimp(sp.expand(Delta / (N**2 * 4**(D - 2) * y**(2 - D)), power_exp=False), force=True))
c = sp.simplify(sp.powsimp(sp.powdenest(c, force=True), force=True))
# N^2 4^{D-2} = H^{2D-4} Gamma^2 pi^{-D} 4^{D-2}/4^D = (1/16) H^{2D-4} Gamma^2 pi^{-D}
cunits = sp.factor(sp.simplify(c / 16))
print('Delta f_eps1(3x), leading term = c(D) * H^(2D-4) pi^(-D) Gamma(D/2-1)^2 (1/y)^(D-2) with')
print('   c(D) =', cunits)
print('   c(4) =', sp.simplify(cunits.subs(D, 4)))
print('Check that only the (1/y)^(D-2) power arises from the leading terms:', not c.has(y))
