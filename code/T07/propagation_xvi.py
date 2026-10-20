"""
propagation_xvi.py -- does the printed Table XVI Total of Paper A (arXiv:1409.7753v2)
use the misprinted Table VII eps1 row?  (Sequential pass of T07; cross-check for T08,
which owns Table XVI.)

Inputs
    * Table XVI component rows f_eps1(s), s in {1a,2a,3a,b,1c,2c,3c}, transcribed from
      the rendered p. 25: (1a),(1c) = printed Table VI eps1 row (A -> C); (2a),(2c) =
      4(D+1) I^3[F'X''']; (3a),(3c) = printed Table VII eps1 row (A -> C); (b) = printed
      Table VIII eps1 row.  The (3a),(3c) rows are evaluated as printed and with the
      T07 correction +4(D-1)(I^3[F'X'']+I^4[F'X''']) -> -4(D-1)(...).
    * Corrected coefficients of (A.66)/(A.67) (ledger T04-2):
      C1a=-4(D-1)/(D-3), C2a=-2(D-2)/(D-3), C3a=4(D-2)/(D-3), Cb=4,
      C1c=2(D-1)^2/((D-3)(D-2)), C2c=2/((D-3)(D-2)), C3c=-2(D-1)/((D-3)(D-2)).
    * Propagator terms that can reach (1/y)^{D-2} (rendered p. 6, (A.48)-(A.50), (A.63)).
      The rows contain parts of net y-degree -1 (e.g. I^3[F'X''']), so besides the
      leading y^{1-D/2} the first subleading half-family term y^{2-D/2} is needed.
      In units N g, N = H^{D-2}/(4pi)^{D/2}, g = Gamma(D/2-1) 4^{D/2}, h = D/2:
         F = (1/4) y^{1-D/2}                               (exact)
         A = (1/4) y^{1-D/2} + h(h-1)/(16(h-2)) y^{2-D/2} + ...
         B = (1/4) y^{1-D/2} + (h-1)/16 y^{2-D/2} + ...
         C = (1/4) y^{1-D/2} - (3-h)/16 y^{2-D/2} + ...
      Integer-power terms times F give y^{j-D/2} and never reach y^{j-D}; parts of net
      degree >= +1 on the leading terms give y^{3-D} or softer.
Method
    Exact generic-power algebra (common.GP), I[y^s] = y^{s+1}/(s+1).  The coefficient of
    y^{2-D} is then in units U = N^2 g^2 = H^{2D-4} pi^{-D} Gamma(D/2-1)^2, the unit of the
    printed Total.
Expected result
    * with the printed Table VII row: (D^4+12D^3-24D^2-20D+16)/(64(D^2-1)) = printed Total;
    * with the corrected row: (D^4-12D^3+4D^2+24D-32)/(64(D^2-1));
    * corrected - printed = -(2D-3)(3D+4)/(16(D+1)) = (C3a+C3c) c(D),
      c(D) = -(D-2)(3D+4)/(32(D+1)) from propagation_leading.py.
    Only the (1/y)^{D-2} coefficient is tested; the 1/y term at D=4 is not.
Runtime  a few seconds.
"""
import sympy as sp
from common import GP, D, I, d
from common import y as Y

R = sp.Rational
h = D/2
F = GP(1 - h, {0: R(1, 4)})
SUB = {'A': h*(h-1)/(16*(h-2)), 'B': (h-1)/16, 'C': -(3-h)/16}


def parts(name):
    X = GP(1 - h, {0: R(1, 4), 1: SUB[name]})
    return d(F), d(X, 1), d(X, 2), d(X, 3), d(X, 4)


def row_1(name):   # Table VI eps1 row as printed (= Table XVI f_eps1(1a), (1c))
    Fp, X1, X2, X3, X4 = parts(name)
    return (R(1, 2)*(D-2)*2*D*I(F*X4, 4) + 2*(D-2)*I(Y*I(F*X4, 2)) - R(1, 2)*(D-2)*I(Y**2*I(F*X4, 2))
            - R(1, 2)*(D-2)*D*I(Y*I(F*X4, 3)) - R(1, 4)*(D-2)**3*I(F*X4, 5) - (D-2)**2*I(F*X4, 4)
            - (D-2)*(D-1)*I(F*X4, 4) + (I(Fp*X1, 3) + I(Fp*X2, 4) + I(Fp*X3, 5))
            + 10*I(Y*I(Fp*X2) + Y*I(Fp*X3, 2), 2) - 4*(I(Fp*X2, 3) + I(Fp*X3, 4))
            + 7*I(Y**2*I(Fp*X3), 2) - 14*I(Y*I(Fp*X3), 2) + 12*I(Fp*X3, 3))


def row_2(name):   # f_eps1(2a), (2c) = (78)
    Fp, X1, X2, X3, X4 = parts(name)
    return 4*(D+1)*I(Fp*X3, 3)


def row_3(name, sign):   # Table VII eps1 row; sign=+1 printed, -1 corrected
    Fp, X1, X2, X3, X4 = parts(name)
    return (-(D-2)*(D-1)*I(F*X4, 4) + sign*4*(D-1)*(I(Fp*X2, 3) + I(Fp*X3, 4))
            + 4*(D+4)*I(Fp*X3, 3) - 2*(D-1)*I(Y*I(Fp*X3), 2))


def row_b(name):   # Table VIII eps1 row as printed
    Fp, X1, X2, X3, X4 = parts(name)
    return (R(1, 2)*(D-2)*(D-1)*I(F*X4, 4) + 2*(D+1)*(I(Fp*X2, 3) + I(Fp*X3, 4))
            + (D+4)*I(Y*I(Fp*X3), 2) - 2*(D+4)*I(Fp*X3, 3))


C = {'1a': -4*(D-1)/(D-3), '2a': -2*(D-2)/(D-3), '3a': 4*(D-2)/(D-3), 'b': sp.Integer(4),
     '1c': 2*(D-1)**2/((D-3)*(D-2)), '2c': 2/((D-3)*(D-2)), '3c': -2*(D-1)/((D-3)*(D-2))}


def coeff(g, power):
    """coefficient of y^{power} in a GP."""
    g = g.simplified()
    k0 = sp.simplify(power - g.s)
    assert k0.is_Integer
    return sp.factor(g.terms.get(int(k0), 0))


def total(sign, power):
    rows = {'1a': (row_1, 'A'), '2a': (row_2, 'A'), '3a': (lambda X: row_3(X, sign), 'A'),
            'b': (row_b, 'B'), '1c': (row_1, 'C'), '2c': (row_2, 'C'),
            '3c': (lambda X: row_3(X, sign), 'C')}
    return sp.factor(sp.simplify(sum(C[s]*coeff(fn(X), power) for s, (fn, X) in rows.items())))


printed_total = (D**4 + 12*D**3 - 24*D**2 - 20*D + 16)/(64*(D**2 - 1))
print('Table XVI Total (f_eps1), units U = H^(2D-4) pi^(-D) Gamma(D/2-1)^2')
print('  (1/y)^(D-1) coefficient, printed / corrected Table VII row:',
      total(+1, 1 - D), '/', total(-1, 1 - D), '  (printed Total: 0)')
t_pr = total(+1, 2 - D)
t_co = total(-1, 2 - D)
print('  (1/y)^(D-2) with printed Table VII eps1 row  :', t_pr)
print('  printed Table XVI Total                      :', sp.factor(printed_total))
print('  equal?                                       :', sp.simplify(t_pr - printed_total) == 0)
print('  (1/y)^(D-2) with corrected Table VII eps1 row:', t_co)
print('  corrected - printed                          :', sp.factor(t_co - t_pr))
cD = -(D-2)*(3*D+4)/(32*(D+1))
print('  (C3a+C3c) c(D)                               :', sp.factor((C['3a'] + C['3c'])*cD))
print('  values at D=4: printed row', t_pr.subs(D, 4), ', corrected row', t_co.subs(D, 4))
