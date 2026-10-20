"""
printed_targets.py -- Paper A (arXiv:1409.7753v2) Table VI, "For F(y) d0^2 d0'^2 A(y)",
p. 21, transcribed from the PDF rendered at 600 dpi.  THIS IS A TARGET, not an input.

printed_table(F, A, primes=False, swap_beta=False) returns {operator: f_X(y)}.
    primes=False   : exactly as printed: gamma1 contains "... + y I^2[F A^(3)]" and
                     gamma2 contains "I^2[F A^(3)]" (no prime on F).
    primes=True    : prime restored: F A^(3) -> F' A^(3) in those two places.
    swap_beta=True : the two beta entries exchanged (beta1 <-> beta2).
Typographical artefacts that carry no mathematical content (stray "]" after
y I^3[F A^(4)] in gamma2, stray ")" in zeta) are ignored; "(y)" after delta's entry is
the explicit argument (as in Paper A (68)), not an artefact.
"1/2 (D-2) 2D" in eps1 is read as 1/2 (D-2) * 2D = (D-2) D  (eps1_reading='times2D');
eps1_reading='squared' gives the alternative reading 1/2 (D-2)^2 D.
"""
import sympy as sp
from iops import Y, Iy
from printed_inputs import D

R = sp.Rational


def printed_table(F=None, A=None, primes=False, swap_beta=False, eps1_reading='times2D'):
    if F is None:
        F = sp.Function('F')(Y)
    if A is None:
        A = sp.Function('A')(Y)
    dA = lambda k: sp.diff(A, Y, k)
    Fp = sp.diff(F, Y)
    I = Iy
    FA4 = F*dA(4)
    a1, a2, a3 = Fp*dA(1), Fp*dA(2), Fp*dA(3)          # F'A', F'A'', F'A'''
    Fx = Fp if primes else F                            # the disputed prime
    T = {}
    T['alpha'] = I(FA4, 4)
    T['beta1'] = R(1, 2)*(D - 2)**2*I(FA4, 4)
    T['beta2'] = -(D - 2)*(D - 1)*I(FA4, 4)
    T['gamma1'] = (R(1, 2)*(D - 2)**3*(D - 1)*I(FA4, 4)
                   - 2*(D - 1)*(I(a1, 2) + I(a2, 3) + I(a3, 4))
                   + (12 + 40*Y - 26*Y**2)*(I(a2, 1) + I(a3, 2))
                   + 8*(D - 1)*(I(a2, 2) + I(a3, 3))
                   + (-48*Y + 64*Y**2 - 20*Y**3)*I(a3, 1)
                   + (D - 1)*(-24*I(a3, 2) + 28*I(Y*I(a3, 1), 1) - 14*I(Y**2*I(a3, 1), 1))
                   - 20*(D - 1)*I(Y*I(a2, 1) + Y*I(Fx*dA(3), 2), 1))
    T['gamma2'] = (R(1, 2)*(D - 2)**2*Y*I(FA4, 3)
                   - 32*Y*(I(a2, 1) + I(Fx*dA(3), 2))
                   - 12*(D - 1)*(I(a2, 2) + I(a3, 3))
                   + (D - 1)*(24*I(a3, 2) - 12*I(Y*I(a3, 1), 1))
                   + (48*Y - 26*Y**2)*I(a3, 1))
    T['gamma3'] = (R(1, 2)*(D - 2)**2*(Y**2*I(FA4, 2) + Y*I(FA4, 3))
                   + R(1, 2)*(D - 2)**3*Y*I(FA4, 3))
    T['delta'] = -I(FA4, 4)
    c2D = (D - 2)*2*D if eps1_reading == 'times2D' else (D - 2)**2*D   # '1/2 (D-2) 2D'
    T['eps1'] = (R(1, 2)*c2D*I(FA4, 4) + 2*(D - 2)*I(Y*I(FA4, 2), 1)
                 - R(1, 2)*(D - 2)*I(Y**2*I(FA4, 2), 1) - R(1, 2)*(D - 2)*D*I(Y*I(FA4, 3), 1)
                 - R(1, 4)*(D - 2)**3*I(FA4, 5) - (D - 2)**2*I(FA4, 4) - (D - 2)*(D - 1)*I(FA4, 4)
                 + (I(a1, 3) + I(a2, 4) + I(a3, 5))
                 + 10*I(Y*I(a2, 1) + Y*I(a3, 2), 2) - 4*(I(a2, 3) + I(a3, 4))
                 + 7*I(Y**2*I(a3, 1), 2) - 14*I(Y*I(a3, 1), 2) + 12*I(a3, 3))
    T['eps2'] = 6*(I(a2, 3) + I(a3, 4)) + 6*I(Y*I(a3, 1), 2) - 12*I(a3, 3)
    T['eps3'] = -(D - 2)*Y*I(FA4, 3)
    T['zeta'] = I(FA4, 4) + R(1, 2)*(D - 2)*I(FA4, 5)
    if swap_beta:
        T['beta1'], T['beta2'] = T['beta2'], T['beta1']
    return T
