"""check_09_reconstruction.py -- partial reconstruction of how the printed (57) arose (diagnosis only).

Purpose
    The printed (57) of Paper B (arXiv:1704.05880v3) does not follow from the printed (53) with the
    printed (54)-(56) (check_06 (b)).  This script tests a specific hypothesis for the finite part
    and for the pole part of the printed (57).  It is a diagnosis of the print, not a derivation:
    nothing here is used for the derived result (57') of T13.

Hypotheses tested (all at the level of the printed equations; units i kappa^2 k/H^2 as in (57),
basis H^2 a^2 Box, H^3 a d_0, H^2 lap, H^4 a^2; a^{D/2} -> a^2 since only the D = 4 finite part matters)
    (F) finite part: take the ln-term of the printed (53),
            -i kappa^2 [H^2/(4 pi^{D/2})] [D(D-1)/4 - D] d^mu(ln a d_mu delta),
        insert the printed (54) second line, and replace the prefactor H^2/(4 pi^{D/2}) (= 2k at D = 4)
        by H^2/(4 pi)^{D/2} (= k/2 at D = 4), i.e. multiply by 1/4; omit the (1/4) d_0^2 term of (53).
        Compare coefficient by coefficient with the finite part of the printed (57).
    (P) pole part: take the pole of the printed (53), Pc [D(D-1)/4 - D] d^mu d_mu delta, and replace
        d^mu d_mu by a^2 Box + (D-2) H a d_0 - lap (i.e. -d_0^2 expressed through (55), with the + lap of
        (54) line 1 dropped).  Compare with the Pc coefficients of the printed (57), exactly in D.
    (R) the ratio [H^2/(4 pi)^{D/2}] / [H^2/(4 pi^{D/2})] at D = 4, and both in units of k(4) = H^2/8pi^2.

Method
    SymPy.  Kernels are written in the paper's basis; ln(aa') X delta is kept as a formal symbol
    (no action on test functions is needed: the comparison is of printed coefficients).

Expected result
    (F): the ln(aa') H^2 a^2 Box (-1/4), ln(aa') H^3 a d_0 (-1/2) and the constant H^3 a d_0 (-1/2)
         coefficients agree exactly; the ln(aa') H^2 lap coefficient has the opposite sign
         (hypothesis +1/2, printed -1/2); with the (1/4) d_0^2 term kept, the constants do not agree.
    (P): the H^2 a^2 Box and H^2 lap Pc coefficients agree exactly in D; the H^3 a d_0 Pc coefficient
         does not ((D-2) D (D-5)/4 versus the printed D - 2).
    (R): ratio 1/4; H^2/(4 pi^{D/2}) -> 2 k(4), H^2/(4 pi)^{D/2} -> k(4)/2.

Runtime
    < 1 s.
"""
import sympy as sp
from printed_targets import TARGETS

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
R = sp.Rational
names = ('a2Box', 'Had0', 'lap', 'H4a2')

# printed (57): Pc coefficient, ln(aa') coefficient, constant, per basis element
P57 = TARGETS['eq57']
pr57 = {'a2Box': P57['Box'], 'Had0': P57['d0'], 'lap': P57['lap'], 'H4a2': P57['H4a2']}
# note the overall minus in front of the lap bracket of (57): -[Pc D(D-5)/4 + ln(aa')/2] H^2 lap
pr57_pole = {'a2Box': pr57['a2Box']['pole'], 'Had0': pr57['Had0']['pole'], 'lap': pr57['lap']['pole'], 'H4a2': 0}
pr57_ln = {'a2Box': pr57['a2Box']['ln'], 'Had0': pr57['Had0']['ln'], 'lap': pr57['lap']['ln'], 'H4a2': 0}
pr57_const = {'a2Box': pr57['a2Box']['const'], 'Had0': pr57['Had0']['const'], 'lap': pr57['lap']['const'], 'H4a2': 0}

# printed (54), second line, in the basis {ln a2Box, ln Had0, ln lap, const a2Box, const Had0, const lap}:
#   d^mu(ln a d_mu) delta = -[ H a d_0 + 1/2 ln(aa') a^2 Box + (D-2)/2 ln(aa') H a d_0 - ln(aa') lap ] delta
E54 = TARGETS['eq54b']        # coefficients of H a d_0, ln a2Box, ln Had0, ln lap (signs included)
p54_ln = {'a2Box': E54['ln_a2Box'], 'Had0': E54['ln_Had0'], 'lap': E54['ln_lap'], 'H4a2': 0}
p54_const = {'a2Box': 0, 'Had0': E54['Had0'], 'lap': 0, 'H4a2': 0}

# finite ln-term of the printed (53): -i kappa^2 [r k] [D(D-1)/4 - D] d^mu(ln a d_mu) delta, r(4) = 2.
# In units i kappa^2 k/H^2 with the basis carrying H^2, H^3: coefficient = -r [D(D-1)/4 - D] * (54 coefficients)
br53 = TARGETS['eq53']['fin_bracket_lnterm']
r_printed = 2                  # H^2/(4 pi^{D/2}) = 2 k at D = 4
r_hyp = R(1, 2)                # H^2/(4 pi)^{D/2} = k/2 at D = 4
print("== (R) prefactors at D = 4 in units of k(4) = H^2/(8 pi^2) ==")
k4 = H**2/(8*sp.pi**2)
print("  H^2/(4 pi^{D/2}) at D=4 :", sp.simplify((H**2/(4*sp.pi**2))/k4), " k(4)")
print("  H^2/(4 pi)^{D/2} at D=4 :", sp.simplify((H**2/(4*sp.pi)**2)/k4), " k(4)")
print("  ratio                   :", sp.Rational(r_hyp, r_printed))

print("== (F) finite part: printed (53) ln-term through printed (54), times 1/4, (1/4) d_0^2 omitted ==")
fac = -r_hyp*br53.subs(D, 4)
hyp_ln = {nm: sp.simplify(fac*sp.sympify(p54_ln[nm]).subs(D, 4)) for nm in names}
hyp_const = {nm: sp.simplify(fac*sp.sympify(p54_const[nm]).subs(D, 4)) for nm in names}
lab = {'a2Box': 'H^2 a^2 Box', 'Had0': 'H^3 a d_0', 'lap': 'H^2 lap', 'H4a2': 'H^4 a^2'}
for nm in names:
    pl, pc = sp.nsimplify(pr57_ln[nm]), sp.nsimplify(pr57_const[nm])
    print(f"  {lab[nm]:12s}: ln(aa') coeff hypothesis {hyp_ln[nm]!s:6s} printed {pl!s:6s} [{'agree' if hyp_ln[nm] == pl else 'DIFFER'}]"
          f" ; constant hypothesis {hyp_const[nm]!s:6s} printed {pc!s:6s} [{'agree' if hyp_const[nm] == pc else 'DIFFER'}]")
# variant: keep the (1/4) d_0^2 term: -i kappa^2 (r k)(1/4) d_0^2, d_0^2 = -a^2 Box - (D-2) H a d_0 + lap  (55)
d0sq = {'a2Box': -1, 'Had0': -(D - 2), 'lap': 1, 'H4a2': 0}
keep = {nm: sp.simplify(hyp_const[nm] - r_hyp*R(1, 4)*sp.sympify(d0sq[nm]).subs(D, 4)) for nm in names}
print("  with the (1/4) d_0^2 term kept, constants (a2Box, Had0, lap):",
      [keep[nm] for nm in ('a2Box', 'Had0', 'lap')], " printed:", [pr57_const[nm] for nm in ('a2Box', 'Had0', 'lap')])
# the same chain without the factor 1/4 (printed prefactor), for reference
ref = {nm: sp.simplify(-r_printed*br53.subs(D, 4)*sp.sympify(p54_ln[nm]).subs(D, 4)) for nm in names}
print("  reference (printed prefactor 2k, no factor 1/4): ln coefficients",
      [ref[nm] for nm in ('a2Box', 'Had0', 'lap')])

print("== (P) pole part: printed (53) pole with d^mu d_mu -> a^2 Box + (D-2) H a d_0 - lap ==")
pole53 = TARGETS['eq53']['pole_bracket']                    # D(D-1)/4 - D
hypP = {'a2Box': pole53, 'Had0': pole53*(D - 2), 'lap': -pole53, 'H4a2': 0}
corrP = {'a2Box': pole53, 'Had0': pole53*(D - 2), 'lap': 0, 'H4a2': 0}      # with the correct d^2 = a^2 Box + (D-2) H a d_0
for nm in ('a2Box', 'Had0', 'lap'):
    ok = sp.simplify(hypP[nm] - pr57_pole[nm]) == 0
    print(f"  {lab[nm]:12s}: hypothesis {sp.factor(hypP[nm])!s:22s} printed {sp.factor(pr57_pole[nm])!s:14s} [{'agree' if ok else 'DIFFER'}]"
          f" ; correct d^2 of (53): {sp.factor(corrP[nm])}")
