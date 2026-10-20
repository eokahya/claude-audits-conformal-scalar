"""check_03_powers.py -- Paper A (110)-(114) = Paper B (143)-(147): add zero, D -> 4, and the (1/y)^n forms.

Method (SymPy): formal objects.  B = Box/H^2 (commutes with numbers), Lg = (4/y)ln(y/4), Z = 4/y,
K = i H^-D pi^(D/2)/((D-4)(D-3)Gamma(D/2)4^(D/2)); local parts K P(B) delta^D/a^D exact in D, nonlocal parts
4^-D Q(B; Lg, Z) at D = 4.
  (110) = (108) - 2/((D-4)(D-3)) x (109), as a formal linear combination;
  (111): exact delta coefficient and the D = 4+eps expansion of the nonlocal brackets (independent series code);
  (112) = 4^(2-D) (111);  (113) = 1/4 [2/(D-2)^2 B - 2/(D-2)] (112);  (114) = 1/4 [2/((D-1)D)] B (113),
  each composed by hand-coded polynomial multiplication here (independent of derived.assemble, which is also
  compared).  Comparison with printed (A and B), and with the prior-verified KW07 (I.153).
Expected: all True except the flagged lines for the printed A (114)/B (147) [local B^2 power in A only;
nonlocal part in both], which print False together with the difference.
Runtime: about 1 s.
"""
import sympy as sp
from printed_inputs import D, H, B, Lg, Z, KW153
from printed_targets import P
import derived

eps = sp.Symbol('epsilon'); z = sp.Symbol('z', positive=True)
K = sp.I*H**(-D)*sp.pi**(D/2)/((D - 4)*(D - 3)*sp.gamma(D/2)*4**(D/2))
cd = (4*sp.pi)**(D/2)*H**(-D)/sp.gamma(D/2 - 1)
# (110) formal
BA, BB, dl, fA, fB = sp.symbols('BzD3 BzH delta zD3 zH')   # B z^(D-3), B z^(D/2-1), i delta/a^D, z^(D-3), z^(D/2-1)
r108 = P['108']['c1']*BA + P['108']['c2']*fA
zero109 = BB - P['109']['beta']*fB - cd*dl
r110 = P['110']['c1']*(P['110']['cdelta']*dl + BA - BB) + P['110']['c2']*(fA - P['110']['mix']*fB)
print('(110) == (108) - 2/((D-4)(D-3)) (109):', sp.simplify(sp.expand(r110 - (r108 - P['108']['c1']*zero109))) == 0)
# (111) delta coefficient, exact
loc = sp.gammasimp(2/((D - 4)*(D - 3))*cd)
print('(111) delta coefficient exact match:', sp.simplify(sp.gammasimp(loc - P['111']['loc'])) == 0)
# (111) nonlocal: expand by hand, D = 4 + eps ; z^(1+eps) = z(1 + eps ln z + ...), z^(1+eps/2) = z(1 + eps/2 ln z + ...)
s1 = sp.series(2/((1 + eps)*eps)*(z**(1 + eps) - z**(1 + eps/2)), eps, 0, 1).removeO()
s2 = sp.series(-4/eps*(z**(1 + eps) - (4 + eps)*(2 + eps)/(8*(1 + eps))*z**(1 + eps/2)), eps, 0, 1).removeO()
s1, s2 = sp.expand(sp.expand_log(s1, force=True)), sp.expand(sp.expand_log(s2, force=True))
# ln z = -ln(y/4): z ln z = -Lg
tob = lambda e: sp.expand(e.subs(sp.log(z), sp.Symbol('LN'))).subs(sp.Symbol('LN'), 0).coeff(z)*Z - sp.expand(e.subs(sp.log(z), sp.Symbol('LN'))).coeff(sp.Symbol('LN')).coeff(z)*Lg
N111 = sp.expand(B*tob(s1) + tob(s2))
print('(111) nonlocal derived =', N111, '  printed match:', sp.expand(N111 - P['111']['nonloc']) == 0)
# (112)
locP112 = sp.simplify(sp.gammasimp(4**(2 - D)*loc*sp.I/K))
Q112 = sp.expand(16*N111)
print('(112) local P =', sp.factor(locP112), ' match:', sp.simplify(locP112 - P['112']['locP']) == 0,
      '; nonlocal Q =', Q112, ' match:', sp.expand(Q112 - P['112']['nonlocQ']) == 0)
# (113)
op = (P['107']['c1']*B + P['107']['c2'])/4
locP113 = sp.expand(sp.simplify(sp.expand(op*locP112)))
Q113 = sp.expand(op.subs(D, 4)*Q112)
print('(113) local P =', locP113, ' match:', sp.simplify(locP113 - P['113']['locP']) == 0,
      '; nonlocal Q =', Q113, ' match:', sp.expand(Q113 - P['113']['nonlocQ']) == 0)
print('(113) in (4/y) units equals prior-verified KW07 (I.153):', sp.expand(Q113/4 - KW153) == 0)
# (114)
op4 = P['106']['c']*B/4
locP114 = sp.expand(op4*locP113)
Q114 = sp.expand(op4.subs(D, 4)*Q113)
print('(114) local P derived =', sp.collect(locP114, B, sp.factor))
for key in ('114A', '147B'):
    dP = sp.simplify(locP114 - P[key]['locP'])
    dQ = sp.expand(Q114 - P[key]['nonlocQ'])
    ratio = sp.simplify(P[key]['locP'].coeff(B, 2)/locP114.coeff(B, 2))
    print(f'  printed {key}: local match: {dP == 0}' + ('' if dP == 0 else
          f'   (B^1 terms agree: {sp.simplify(P[key]["locP"].coeff(B, 1) - locP114.coeff(B, 1)) == 0}; '
          f'printed/derived B^2 coefficient = {ratio}, i.e. Box^2/H^2 printed where Box^2/H^4 is required)'))
    print(f'  printed {key}: nonlocal match: {dQ == 0}' + ('' if dQ == 0 else f'   (derived - printed = {dQ})'))
print('(114) nonlocal Q derived =', Q114)
print('      i.e. -(1/4^D){ (1/12) B^3 Lg - B^2[Lg/3 - Z/12] + B[Lg/3 - Z/6] } :',
      sp.expand(Q114 + (sp.Rational(1, 12)*B**3*Lg - B**2*(Lg/3 - Z/12) + B*(Lg/3 - Z/6))) == 0)
# compare with derived.assemble()
r = derived.assemble(with_commutators=False)
print('derived.assemble agrees:', all(sp.expand(r[k]['nonlocQ'] - v) == 0 for k, v in (('112', Q112), ('113', Q113), ('114', Q114))),
      all(sp.simplify(r[k]['locP'] - v) == 0 for k, v in (('112', locP112), ('113', locP113), ('114', locP114))))
