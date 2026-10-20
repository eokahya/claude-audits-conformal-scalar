"""
propagation_tableII.py -- effect of the Table VII eps1 correction (T07-1) on the local
H^2 nabla^2 delta^D column of Paper A Table II (arXiv:1409.7753v2).  Sequential pass of
T07; information for T11 (owner of Tables I-III and d4).  Arithmetic on printed values
plus the T07/T08 corrected Table XVI coefficient; it is not a re-derivation of Table II.

Inputs
    * (A.112), local part (confirmed by T09):
        (1/y)^{D-2} = K 16(D-2) delta^D/a^D + nonlocal,
        K = i H^{-D} pi^{D/2} / ((D-4)(D-3) Gamma(D/2) 4^{D/2}).
      With U = H^{2D-4} pi^{-D} Gamma(D/2-1)^2 (unit of the Table XVI Total) and
      Gamma(D/2-1) = 2 Gamma(D/2)/(D-2):
        U K 16(D-2) = 64/(D-2) x [i H^{D-4} Gamma(D/2) / ((4pi)^{D/2} (D-4)(D-3))],
      and the bracket is the Table I-III header unit (without kappa_t^2).
      eps1 = aa' H^2 nabla^2 -> a^2 H^2 nabla^2 at coincidence, so
        Table II eps1 entry (H^2 nabla^2 column) = 64/(D-2) x [(1/y)^{D-2} coefficient of the XVI Total].
      Calibration: this reproduces the printed eps1 entry from the printed XVI Total.
    * Printed Table II H^2 nabla^2 column (p. 15): alpha, gamma1, gamma2, eps1, eps2, eps3, Total.
    * Corrected XVI Total coefficient (propagation_xvi.py): (D^4-12D^3+4D^2+24D-32)/(64(D^2-1)).
Expected result
    * printed column sums to the printed Total (consistency, exact);
    * printed eps1 entry = 64/(D-2) x printed XVI coefficient (calibration, exact);
    * corrected eps1 entry (D^4-12D^3+4D^2+24D-32)/((D-2)(D^2-1)) (-64/5 at D=4; printed 96/5);
    * corrected Total = 3(D-4)(D^4-5D^3-6D^2+4D+8)/((D-2)^2(D^2-1)): it vanishes at D=4,
      so the 1/(D-4) pole of this column (d4) disappears; the finite remainder after the
      header's 1/(D-4) is -34/5 at D=4 (header units).
Runtime  < 2 s.
"""
import sympy as sp

D = sp.Symbol('D')
alpha = -D*(D+2)*(D+4)/(2*(D-2)*(D+1))
gamma1 = (D-20)*D*(D+2)/(2*(D-2)*(D+1))
gamma2 = 12*(D**3+8)/((D-2)**2*(D+1))
eps1_pr = (D**4+12*D**3-24*D**2-20*D+16)/((D-2)*(D**2-1))
eps2 = -(13*D**2+6*D-16)/(D**2-1)
eps3 = 2*(D-2)*(D+2)*(D+4)/(D**2-1)
total_pr = (3*D**5-3*D**4-34*D**3+96*D**2+112*D-192)/((D-2)**2*(D**2-1))

xvi_pr = (D**4+12*D**3-24*D**2-20*D+16)/(64*(D**2-1))
xvi_co = (D**4-12*D**3+4*D**2+24*D-32)/(64*(D**2-1))

print('Table II, column H^2 nabla^2 delta^D (header units)')
print('  printed column sum - printed Total            :',
      sp.factor(sp.together(alpha+gamma1+gamma2+eps1_pr+eps2+eps3-total_pr)))
print('  printed eps1 - 64/(D-2) x printed XVI coeff.  :', sp.factor(sp.together(eps1_pr-64/(D-2)*xvi_pr)))
eps1_co = sp.factor(64/(D-2)*xvi_co)
print('  corrected eps1 entry                          :', eps1_co, ' at D=4:', eps1_co.subs(D, 4),
      ' (printed at D=4:', eps1_pr.subs(D, 4), ')')
shift = sp.factor(sp.together(eps1_co-eps1_pr))
print('  corrected - printed eps1 entry                :', shift, ' at D=4:', shift.subs(D, 4))
total_co = sp.factor(sp.together(total_pr+shift))
print('  printed Total                                 :', sp.factor(total_pr), ' at D=4:', total_pr.subs(D, 4))
print('  corrected Total                               :', total_co, ' at D=4:', total_co.subs(D, 4))
fin = sp.cancel(total_co/(D-4))
print('  corrected Total/(D-4) at D=4 (finite part)    :', fin.subs(D, 4))
