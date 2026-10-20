"""check_06_sign_and_bookkeeping.py -- insertion sign of the counterterm vertices; A (128), B (171)-(172), C (40)-(41).

Purpose
    (a) the insertion sign: the definition A (14) (= B (13)) gives -iM^2_ct = < i delta^2 Delta S/delta phi delta phi' >
        = + i delta^2 Delta S/delta phi delta phi' (counterterm vertices ADDED), and the effective field equation A (2)
        gives the same; a finite-dimensional Gaussian model (exact Legendre transform, symbolic 3x3 matrices)
        illustrates both statements: a quadratic Delta S adds its Hessian to Gamma'' (exact, all orders);
    (b) the bookkeeping: which insertion sign the printed parametrisations need -- A (123) with (128) -> (129),
        B (152)/(159)/(165) with (171)-(172) -> (174), C (34) with (40)-(41) -> (43) -- with the printed vertices
        and with the literal vertices V(P1..P4) (from derived.assemble);
    (c) the sign of the d_i terms of A (123) relative to A's own Tables I-III (whose entries multiply +i kt^2 ...),
        and of the finite (9/40) H^3 a d0 term (comparison of printed numbers; observation only);
    (d) the finite H^3 a d0 coefficient of A (129) that follows from the literal c2 vertex with A's choice
        c2 = -d2 + Dc2 and the printed d2 = 7/80 (A (125)).

Expected result
    (a) +1 from (14) and from (2); toy model Gamma'' = A + B.  (b) A needs subtraction (-1), B and C need addition (+1);
    literal vertices: renormalized family Dc1 V(P1) + Dc2 V(P2) + Dc3 V(P3) + Dc4 V(P4); B/C need
    d6 = (D-2)(d2 - (D-2) d1).  (c) A (123) d-terms carry the opposite sign to the tables, the 9/40 term the same sign.
    (d) 9/40 -> 2/5 with the printed A (123) sign, 9/40 -> 1/20 with the sign of A's tables (each plus a term tied
    to Dc2).  Runtime: about 10 s.
"""
import sympy as sp
import time
from printed_inputs import INPUTS
from printed_targets import BOOKKEEPING, A_TOTALS, A_D_CLOSED, A_D, A_FINITE_H3
from derived import assemble

T0 = time.time()
D = sp.Symbol('D')
R = assemble()

print('== (a) insertion sign ==')
print('  from A (14):  -iM^2_ct = (vertex_rule) d^2 Delta S, vertex_rule =', INPUTS['vertex_rule'],
      '-> sign relative to i d^2 Delta S:', R['insertion_sign']['from (14)'])
print('  from A (2):   eq2_sign * M^2_ct = d^2 Delta S, eq2_sign =', INPUTS['eq2_sign'],
      '-> -iM^2_ct = (-1/eq2_sign) i d^2 Delta S, sign:', R['insertion_sign']['from (2)'])
# Gaussian model with e^{iS}: S = 1/2 phi.A.phi + 1/2 phi.B.phi (B = counterterm), Z[J] = int exp(i S + i J.phi)
n = 3
Am = sp.Matrix(n, n, lambda i, j: sp.Symbol('A%d%d' % (min(i, j), max(i, j))))
Bm = sp.Matrix(n, n, lambda i, j: sp.Symbol('B%d%d' % (min(i, j), max(i, j))))
M = Am + Bm
J = sp.Matrix(sp.symbols('J0:%d' % n))
ph = sp.Matrix(sp.symbols('p0:%d' % n))
# Gaussian integral: Z[J] = N exp(-(i/2) J.M^-1.J)  =>  W = -i ln Z = -1/2 J.M^-1.J + const
Minv = M.inv()
W = -(J.T*Minv*J)[0]/2
phicl = sp.Matrix([sp.diff(W, Ji) for Ji in J])            # phi = dW/dJ = -M^-1 J
Jofphi = -M*ph                                               # inverse map
Gam = sp.simplify((W - (J.T*ph)[0]).subs(dict(zip(J, Jofphi))))
Hess = sp.Matrix(n, n, lambda i, j: sp.simplify(sp.diff(Gam, ph[i], ph[j])))
print('  Gaussian model: phi_cl(J) = -M^-1 J:', sp.simplify(phicl + Minv*J) == sp.zeros(n, 1),
      '| Gamma\'\' = A + B (exact):', sp.simplify(Hess - M) == sp.zeros(n, n))
print('  => the counterterm part of Gamma\'\' is +B = +d^2 Delta S; with A (2), -M^2_ct = d^2 Delta S, -iM^2_ct = +i d^2 Delta S')

print('\n== (b) bookkeeping with the printed parametrisations ==')
for paper, entry in R['bookkeeping'].items():
    bk = BOOKKEEPING[paper]
    for (label, sigma), e in entry.items():
        if not e['finite']:
            continue
        extra = ('   [requires d6 = %s]' % e['need_d6']) if e['need_d6'] is not None else ''
        print('  %s with %-16s: divergences cancel only for sigma = %+d (%s); renormalized coefficients of i k^2 S1..S6 = %s%s'
              % (paper, label, sigma, 'added' if sigma > 0 else 'subtracted', e['renormalized'], extra))
    print('     printed renormalized family (%s): sign %+d, %s' % ({'A': 'A (129)', 'B': 'B (174)', 'C': 'C (43)'}[paper],
                                                                 bk['ren_sign'], bk['ren']))
print('  D = 4 forms (literal vertices):')
Dc = sp.symbols('Dc1:5')
d = sp.symbols('d1:7')
for paper in ('A', 'B'):
    for (label, sigma), e in R['bookkeeping'][paper].items():
        if label == 'literal vertices' and e['finite']:
            print('    %s: %s' % (paper if paper == 'A' else 'B, C', [sp.factor(x.subs(D, 4)) for x in e['renormalized']]))

print('\n== (c) sign of the A (123) terms relative to A Tables I-III ==')
kt2 = ((D - 2)/(8*(D - 1)))**2                           # kappa~^2/kappa^2
table_coef = {j: sp.simplify(kt2*sp.gamma(D/2)*A_TOTALS[j]/((D - 4)*(D - 3))) for j in ('S2', 'S3', 'S4', 'S6')}
print('  table coefficient of i k^2 H^(D-4)(4pi)^(-D/2) H^4 a^2 delta  =  d3 of A (126):',
      sp.simplify(table_coef['S3'] - A_D_CLOSED['d3']) == 0)
print('  table coefficient of i k^2 ... H^2 Lap delta                  =  d4 of A (127):',
      sp.simplify(table_coef['S4'] - A_D_CLOSED['d4']) == 0)
print('  table coefficient of H^2 a^2 Box at D = 4:', sp.nsimplify(sp.limit(table_coef['S2'], D, 4)), ' (A (125): d2 = 7/80)')
print('  table coefficient of H^3 a d0 at D = 4  :', sp.nsimplify(sp.limit(table_coef['S6'], D, 4)), ' (A (123): + 9/40)')
print('  => tables give -iM^2 = + i k^2 a^2 (d_i ...) for the d-terms, but A (123) prints - i k^2 a^2 (d_i ...);')
print('     the 9/40 term is printed with the table sign.  A (128) "c_i = -d_i + Dc_i" then needs subtracted vertices.')

print('\n== (d) A (129) with the literal c2 vertex V(P2) = H^2 a^2 Box + (D-2) H^3 a d0 ==')
# X = coefficient of i k^2 H^2 a^2 Box delta in -iM^2_reg (units 1/16pi^2 at D = 4).  The literal c2 vertex that removes
# X (c2 = -X + Dc2 with added vertices, the definition sign) adds (D-2)(-X + Dc2) i k^2 H^3 a d0 delta.
for label, X in (('A (123) as printed (X = -d2, vertices subtracted)', -A_D['d2']),
                 ('A Tables I-III sign (X = +d2, vertices added)    ', +A_D['d2'])):
    print('  %s: H^3 a d0 coefficient (units i k^2/16pi^2) = 9/40 - 2X = %s, plus a term 2 Dc2 (sign by convention)'
          % (label, A_FINITE_H3 - 2*X))
print('  (the second value equals the finite S6 excess of A Table III over (D-2) x Table II, see check_07)')
print('runtime %.1f s' % (time.time() - T0))
