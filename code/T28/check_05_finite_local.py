"""
check_05_finite_local.py  --  T28: the finite local terms of C (34) = (43) = (11): constants 9/40, 2 and the ln(aa') coefficients

Purpose
    Rebuild the bracket  i kappa^2 (4 pi)^-2 a^2 ( (11/4) L H^2 Box + [9/40 + (11/2) L] (H^3/a) d0 + [2 - 6 L] H^4
    - (3/2) L (H^2/a^2) Lap ) delta^4(x-x'),  L = ln(aa'),  from A (59)/(123) and B (152)/(165).

Method
    Exact SymPy.  Each printed term is written as  coefficient * i kappa^2 * H^p * a^q * (operator) * delta^4 / (16 pi^2)
    and converted to C's normalization i kappa^2 (4 pi)^-2 a^2 [...]; 16 pi^2 = (4 pi)^2 and a^2 * (H^3/a) = H^3 a are
    verified symbolically.  The 4-point bracket of A (59) is summed.

Expected result
    The bracket is reproduced exactly with the last line of A (59) (2 i kappa^2).  The first line of A (59),
    (i kt^2/3) x 6 = 2 i kt^2, would give 2 kt^2/kappa^2 = (D-2)^2/(32 (D-1)^2) -> 1/72 instead of 2.

Runtime  < 5 s.
"""
import sympy as sp
import printed_inputs as P

i_, kap, H, a, pi, D = sp.I, sp.Symbol('kappa'), sp.Symbol('H'), sp.Symbol('a'), sp.pi, P.D
d0, L = sp.Symbol('d0'), sp.Symbol('L')
print('16 pi^2 == (4 pi)^2 :', sp.simplify(16 * pi**2 - (4 * pi)**2) == 0)
unitC = i_ * kap**2 / (4 * pi)**2 * a**2          # C's prefactor

# A (123): 2 i kappa^2 (H^4 a^2 / 16 pi^2) delta^4  and  (9 i kappa^2/40) (H^3 a/16 pi^2) d0 delta^4
termA4 = 2 * i_ * kap**2 * H**4 * a**2 / (16 * pi**2)
termA9 = sp.Rational(9, 40) * i_ * kap**2 * H**3 * a / (16 * pi**2) * d0
cA4 = sp.simplify(termA4 / (unitC * H**4))
cA9 = sp.simplify(termA9 / (unitC * H**3 / a * d0))
print('A (123) 4-point term in C units: coefficient of H^4        =', cA4)
print('A (123) last term    in C units: coefficient of (H^3/a) d0 =', cA9)
s59 = sum(w * v for w, v in P.A_59_bracket)
print('A (59) bracket sum =', s59, '; first line gives', P.A_59_first_line_prefactor * s59, 'i kt^2 (...)',
      '; last line printed', P.A_59_last_line, 'i kappa^2 (...)')
print('   first-line value in kappa^2 units:', sp.factor(P.A_59_first_line_prefactor * s59 * P.KT_OVER_KAPPA**2),
      '-> D=4:', (P.A_59_first_line_prefactor * s59 * P.KT_OVER_KAPPA**2).subs(D, 4))

# B (165): i kappa^2 (4pi)^-2 a^2 ( (11/4) L H^2 Box + (11/2) L H^3 d0/a - 6 L H^4 - (3/2) L H^2 Lap/a^2 ) delta^4
bracket = {'H2Box_L': 0, 'H3d0': 0, 'H3d0_L': 0, 'H4': 0, 'H4_L': 0, 'H2Lap_L': 0}
bracket['H4'] += cA4
bracket['H3d0'] += cA9
for k, v in P.B_ln_local.items():
    bracket[k] += v
print('Combined bracket (A finite local + B kinetic ln(aa\') terms; cross part has none, B (159)):')
ok = True
for k in bracket:
    t = P.TARGETS_C_finite_local[k]
    good = sp.simplify(bracket[k] - t) == 0
    ok &= good
    print('   %-8s derived %-6s printed C (34)/(43)/(11) %-6s %s' % (k, bracket[k], t, 'OK' if good else 'DIFF'))
print('ALL FINITE LOCAL COEFFICIENTS REPRODUCED:', ok)
