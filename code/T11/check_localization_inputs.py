"""check_localization_inputs.py -- consistency of the local parts of Paper A (112)-(114), which T11 uses as inputs.

Purpose
  T11 takes the delta-function (local) parts of (112)-(114) [arXiv:1409.7753v2, p. 13] as printed inputs.  Their
  owner is T09.  This script only checks that they follow from (105)-(110), and records that the first term of the
  local part of (114), printed as Box^2/H^2, must be Box^2/H^4 (dimensions; composition (106) o (113)).

Method (SymPy, symbolic D)
  (a) pointwise part of (105): Box f(y) from (62) with y = a a' H^2 (r^2 - (eta-eta')^2), radial nabla^2 in D-1
      space dimensions;
  (b) pointwise (106)-(108) (power identities) and (109) (eigen-relation of (4/y)^(D/2-1));
  (c) delta normalization: Euclidean nabla^2 r^(2-D) = -(D-2) Omega_D delta^D, tested on exp(-r^2) exactly in D;
      this fixes the coefficient (4 pi)^(D/2) H^-D / Gamma(D/2-1) of (109) via the propagator equation;
  (d) local parts: (110) = (108) - 2/((D-4)(D-3)) (109); (111); (112) = 4^(2-D)(111); (113) = (107) o (112);
      (114) = (106) o (113).

Expected result: all True; the composition gives Box^2/H^4 in (114).  Runtime: about 5 s.
"""
import sympy as sp

from printed_inputs import D, H, LOCAL_FACTOR, LOCAL_112, LOCAL_113, LOCAL_114_DIMFIX, LOCAL_114_PRINTED

y = sp.Symbol('y', positive=True)
eta, etap, r = sp.symbols('eta etap r', negative=False)
Hs = H
ee, eep = sp.symbols('ee eep', negative=True)   # conformal times (negative)
a_ = -1 / (Hs * ee)
ap_ = -1 / (Hs * eep)
F = sp.Function('F')

print('== (a) pointwise part of (105) ==')
yy = a_ * ap_ * Hs**2 * (r**2 - (ee - eep) ** 2)
fy = F(yy)
box = -a_**-2 * sp.diff(fy, ee, 2) - (D - 2) * Hs / a_ * sp.diff(fy, ee) + a_**-2 * (sp.diff(fy, r, 2) + (D - 2) / r * sp.diff(fy, r))
u = sp.Symbol('u')
rhs = Hs**2 * ((4 * yy - yy**2) * sp.Subs(sp.diff(F(u), u, 2), u, yy).doit() + D * (2 - yy) * sp.Subs(sp.diff(F(u), u), u, yy).doit())
print('  Box f(y) = H^2[(4y-y^2) f\'\' + D(2-y) f\'] pointwise:', sp.simplify(sp.expand(box.doit() - rhs)) == 0)

L = lambda g: sp.expand((4 * y - y**2) * sp.diff(g, y, 2) + D * (2 - y) * sp.diff(g, y))   # pointwise Box/H^2
Z = lambda q: (4 / y) ** q
chk = lambda e: sp.simplify(sp.powsimp(sp.expand(e), force=True)) == 0
print('== (b) pointwise (106)-(109) ==')
print('  (106):', chk(Z(D) - 2 / ((D - 1) * D) * L(Z(D - 1))))
print('  (107):', chk(Z(D - 1) - 2 / (D - 2) ** 2 * L(Z(D - 2)) + 2 / (D - 2) * Z(D - 2)))
print('  (108):', chk(Z(D - 2) - 2 / ((D - 4) * (D - 3)) * L(Z(D - 3)) + 4 / (D - 4) * Z(D - 3)))
print('  (109) pointwise part:', chk(L(Z(D / 2 - 1)) - D / 2 * (D / 2 - 1) * Z(D / 2 - 1)))
print('  (4/y)^(D-1), (4/y)^(D-2), (4/y)^(D-3) have no y^(1-D/2) component for generic D -> no delta in (106)-(108)')

print('== (c) delta normalization ==')
Om = 2 * sp.pi ** (D / 2) / sp.gamma(D / 2)
rr = sp.Symbol('rr', positive=True)
lhs = Om * sp.integrate(rr ** (D - 1) * rr ** (2 - D) * (4 * rr**2 - 2 * D) * sp.exp(-rr**2), (rr, 0, sp.oo))
print('  <nabla^2 r^(2-D), e^{-r^2}> = -(D-2) Omega_D :', sp.simplify(lhs + (D - 2) * Om) == 0)
# short-distance form of the conformal propagator: H^(D-2) Gamma(D/2-1)/(4pi)^(D/2) (4/y)^(D/2-1)
#   -> a^(2-D) Gamma(D/2-1)/(4 pi^(D/2)) |dx|^(2-D);  a^-2 d^2 of it = i delta/a^D  requires
#   Gamma(D/2-1)/(4 pi^(D/2)) * (D-2) Omega_D = 1:
print('  Gamma(D/2-1)/(4 pi^(D/2)) (D-2) Omega_D = 1:', sp.simplify(sp.gammasimp(sp.gamma(D / 2 - 1) / (4 * sp.pi ** (D / 2)) * (D - 2) * Om - 1)) == 0)
c109 = (4 * sp.pi) ** (D / 2) * H ** (-D) / sp.gamma(D / 2 - 1)
print('  => Box (4/y)^(D/2-1)/H^2 contains  (4pi)^(D/2) H^-D/Gamma(D/2-1) * i delta/a^D  [= (109)]:',
      sp.simplify(sp.gammasimp(H ** (D - 2) * sp.gamma(D / 2 - 1) / (4 * sp.pi) ** (D / 2) * c109 * H**2 - 1)) == 0)

print('== (d) local parts of (110)-(114) ==')
loc111 = sp.simplify(2 / ((D - 4) * (D - 3)) * c109)                 # coefficient of i delta/a^D in (4/y)^(D-2)
print('  (111): 2 c109/((D-4)(D-3)) = (4pi)^(D/2) H^-D (D-2)/((D-4)(D-3)Gamma(D/2)) :',
      sp.simplify(sp.gammasimp(loc111 - (4 * sp.pi) ** (D / 2) * H ** (-D) * (D - 2) / ((D - 4) * (D - 3) * sp.gamma(D / 2)))) == 0)
loc112 = sp.simplify(4 ** (2 - D) * loc111 * sp.I)
print('  (112) = 4^(2-D) (111) local part = LOCAL_FACTOR*16(D-2):',
      sp.simplify(sp.gammasimp(sp.powsimp(loc112 / (LOCAL_FACTOR * LOCAL_112[0]), force=True))) == 1)
# (1/y)^(D-1) = 4^(1-D) (4/y)^(D-1) = 4^(1-D)[2/(D-2)^2 B - 2/(D-2)] 4^(D-2) (1/y)^(D-2)
B = sp.Symbol('B')            # B = Box/H^2 acting on delta/a^D
poly113 = sp.expand(4 ** (1 - D) * 4 ** (D - 2) * (2 / (D - 2) ** 2 * B - 2 / (D - 2)) * LOCAL_112[0])
print('  (113) local part from (107) o (112):', sp.simplify(poly113 - (LOCAL_113[1] * B + LOCAL_113[0])) == 0)
# (1/y)^D = 4^-D (4/y)^D = 4^-D * 2/((D-1)D) B (4/y)^(D-1) = 1/(2(D-1)D) B (1/y)^(D-1)
poly114 = sp.expand(B / (2 * (D - 1) * D) * poly113)
print('  (114) local part from (106) o (113): coefficient of B^2 =', sp.factor(poly114.coeff(B, 2)),
      ', of B =', sp.factor(poly114.coeff(B, 1)))
print('  agrees with Box^2/H^4 reading:', sp.simplify(poly114 - LOCAL_114_DIMFIX[2] * B**2 - LOCAL_114_DIMFIX[1] * B) == 0)
print('  printed (114) writes the B^2 term as Box^2/H^2 = H^2 B^2 (mass dimension 2 relative to Box/H^2): typo;',
      'printed coefficients', LOCAL_114_PRINTED)
