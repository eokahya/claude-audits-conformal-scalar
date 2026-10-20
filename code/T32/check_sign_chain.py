"""check_sign_chain.py -- T32: factors of i and signs from -iM^2 to the right-hand side of C (27).

Purpose
    Independent bookkeeping (separate from derived.py) of every factor between the printed
    nonlocal part of -iM^2 (Tables I-III, C (43)) and the right-hand side of the mode equation C (27),
    and between the caption quantity of Tables VIII-X and that right-hand side.

Equations checked
    C (9)/(20)/(21) (M^2 enters the field equation with a minus sign; M^2_ret = M^2_{++} + M^2_{+-}),
    C (43) (nonlocal part of -iM^2 = + Table I + Table II + Table III),
    C (49) (ln y++/4 - ln y+-/4 = 2 pi i theta), C (54), C (55), the captions of Tables VIII-X,
    the header of Tables IV-VII:  S_K[f] = -(i H^4/16 pi^2) int d^4x' a'^K {f(y++/4) - f(y+-/4)}.

Method
    (a) Symbolic: T(y) = w kappa^2 H^8/(4pi)^4 E f(y) (E = dimensionless external operator, w = weight);
        M^2_{++} = i T(y++) (from M^2 = i (-iM^2)), M^2_{+-} = -i T(y+-) (vertex of the minus branch
        carries the opposite sign; no local terms).  RHS(27) = -(u0/a^2) int d^4x' M^2_ret/kappa^2.
        Compare with the caption quantity Q = -(u0/a^2)(i H^8/(4pi)^4) int d^4x' E [f(++) - f(+-)].
    (b) Express Q through S_K: int d^4x' a'^K [f(++) - f(+-)] = (16 pi^2 i/H^4) S_K.
    (c) Numerical: principal-branch logarithms with a small delta confirm (49) inside and outside
        the light cone, and show that only the sign-reversed combination T(++) - T(+-) makes the
        kernel i[...] real (the reality property claimed below (20)).
    (d) The paper's own worked example (E2) (Table IX row 5) computes the entry as
        +(1/a^2) x (operator) x (Tables V, VII values); we redo it with D = Box/H^2 = -(a^2 d_a^2 + 4 a d_a)
        and confirm the printed a[(4/3) ln a - 6].  This fixes that the printed entries are the
        caption quantity itself (no hidden sign).

Expected result
    RHS(27) = sum_T w_T Q_T exactly (ratio +1);  Q = +(u0 H^4/(4pi)^2) a^(4-K) D^N S_K;  (49) holds;
    the non-reversed combination is imaginary; (E2) reproduced.  Runtime ~1 s.
"""
import sympy as sp
import mpmath as mp

from printed_inputs import a, La

i = sp.I
pi = sp.pi
H, kap2, w, u0 = sp.symbols('H kappa2 w u0', positive=True)
Iplus, Iminus = sp.symbols('I_pp I_pm')     # int d^4x' E f(y++/4),  int d^4x' E f(y+-/4)

print('(a) symbolic chain -iM^2 -> RHS(27)')
T_pp = w*kap2*H**8/(4*pi)**4*Iplus          # integral of the nonlocal part of -iM^2_{++}
T_pm = w*kap2*H**8/(4*pi)**4*Iminus         # same with y -> y+-
M2_pp = i*T_pp                               # M^2 = i (-i M^2)
M2_pm = -i*T_pm                              # minus-branch vertex: overall sign reversed, no local terms
M2_1 = (M2_pp + M2_pm)/kap2                  # C (21): kappa^2 stripped off
RHS27 = -(u0/a**2)*M2_1                      # C (27) right-hand side after C (54)
Q = -(u0/a**2)*(i*H**8/(4*pi)**4)*w*(Iplus - Iminus)   # caption of Tables VIII-X, times the weight
print('    RHS(27) / (w x caption quantity) =', sp.simplify(RHS27/Q))

print('(b) caption quantity through the key integrals S_K of Tables IV-VII')
SK, pref = sp.symbols('S_K pref')
int_aK_Df = 16*pi**2*i/H**4*SK               # from S_K = -(i H^4/16 pi^2) int d^4x' a'^K Delta f
Qb = -(u0/a**2)*(i*H**8/(4*pi)**4)*pref*int_aK_Df   # pref = a-factors x D^N acting on the integral
print('    Q =', sp.simplify(Qb), '  -> Q/(u0 H^4/(4 pi)^2) =', sp.simplify(Qb/(u0*H**4/(4*pi)**2)))

print('(c) numerical check of (49) and of the reality of the retarded kernel')
mp.mp.dps = 30
delta = mp.mpf('1e-12')
for (deta, r) in [(1.0, 0.3), (2.0, 1.5), (1.0, 1.7), (-1.0, 0.3)]:
    deta, r = mp.mpf(deta), mp.mpf(r)
    ypp = r**2 - (abs(deta) - 1j*delta)**2   # C (15) without the positive factor H^2 a a'
    ypm = r**2 - (deta + 1j*delta)**2         # C (16)
    d_ln = mp.log(ypp/4) - mp.log(ypm/4)
    inside = (deta > r)
    print(f'    deta={float(deta):+.1f} r={float(r):.1f} inside={inside!s:5s}  ln(y++/4)-ln(y+-/4) = '
          f'{mp.nstr(d_ln, 12)}   (2 pi i theta = {mp.nstr(2j*mp.pi if inside else 0, 12)})')
    k_rev = 1j*(mp.log(ypp/4) - mp.log(ypm/4))    # i[T(++) - T(+-)] for T = ln x
    k_norev = 1j*(mp.log(ypp/4) + mp.log(ypm/4))  # i[T(++) + T(+-)] (no sign reversal)
    print(f'        i[ln++ - ln+-] = {mp.nstr(k_rev, 8)}   i[ln++ + ln+-] = {mp.nstr(k_norev, 8)}')

print('(d) worked example (E2) = Table IX row 5 with the operator D = Box/H^2 at k = 0, C (47)')
Dop = lambda f: sp.expand(-(a**2*sp.diff(f, a, 2) + 4*a*sp.diff(f, a)))
S2_lnx_x = -sp.log(a)/a + 3/a                # Table V, ln x/x
S4_lnx_x = sp.Rational(3, 4)                 # Table VII, ln x/x (leading)
coef = -sp.Rational(1, 6)                    # Table II row 5 coefficient of ln x/x
entry = sp.expand((a**4*Dop(Dop(Dop(coef*S2_lnx_x))) + a**2*Dop(Dop(Dop(coef*S4_lnx_x))))/a**2)
print('    (1/a^2)(aa\')^2(a^2+a\'^2)(Box^3/H^2)[-ln x/(6x)] ->', entry.subs(sp.log(a), La),
      '   printed: a[(4/3) ln a - 6]')
