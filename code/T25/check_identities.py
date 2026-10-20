"""
check_identities.py -- T25: independent checks of the localization inputs (Paper B, arXiv:1704.05880v3).

Purpose
    The local parts of (145)-(146) and the identities (148)-(150) are printed inputs of T25.
    This script re-derives them independently (they are not targets; a failure would be a
    suspected input error).

Checks
  (A) Nonlocal part of (138): Box f(y) = H^2[(4y-y^2) f'' + D(2-y) f'] for x != x', with the explicit
      y = a a' H^2 (r^2 - (eta-eta')^2), a = -1/(H eta), Box of (55) in D dimensions (radial Laplacian
      in D-1 dimensions).  Tested with f = exp(c y), symbolic c and D (this fixes both coefficient
      functions uniquely).
  (B) (139)-(141) from (A) for the powers (4/y)^m (no delta term in dimensional regularization for
      non-integer powers).
  (C) (142): delta coefficient from the residue rule of (138);  (143)-(145): the local coefficient;
      (146): local part of (1/y)^(D-1) from (140) and (145).  Flat-limit residue check.
  (D) (148), (149), (150) as operator identities: the kernel  c(eta) Op_x[a^n delta^D(x-x')]  acts on a
      test function as  phi -> c Op(a^n phi).  Tested on phi = g(a) exp(i k.x) (Lap -> -k^2), with
      symbolic D, n, k^2 and generic g; d0 = H a^2 d/da.
  (E) The local part of (147) from (139) and (146); the exact identities Bop y^-n = 2n(2n+2-D) y^(-n-1) + n(D-n-1) y^-n
      behind (139)-(141) and behind the (1/y)^(D+1) rule  (1/y)^(D+1) = [Box/H^2 + D](1/y)^D/(2D(D+2))  used for
      the corrected Totals (sequential pass).

Expected: every residual printed below is 0.  Runtime: ~10 s.
Run:  python3 check_identities.py
"""
import sympy as sp

D, n, c, k2 = sp.symbols('D n c k2')
H = sp.symbols('H', positive=True)
eta, etap, r = sp.symbols('eta etap r')
a_sym = sp.symbols('a', positive=True)

ok_all = True


def report(label, expr):
    global ok_all
    z = sp.simplify(expr)
    ok = (z == 0)
    ok_all &= ok
    print('%-75s residual = %s  %s' % (label, z, 'OK' if ok else 'FAIL'))


# ---------------------------------------------------------------------------- (A)
print('(A) nonlocal part of (138)')
a = -1/(H*eta)
ap = -1/(H*etap)
y = a*ap*H**2*(r**2 - (eta - etap)**2)
f = sp.exp(c*y)
d0f = sp.diff(f, eta)
box = -a**-2*sp.diff(f, eta, 2) - (D - 2)*H/a*d0f + a**-2*(sp.diff(f, r, 2) + (D - 2)/r*sp.diff(f, r))
rhs = H**2*((4*y - y**2)*c**2*f + D*(2 - y)*c*f)
report('Box exp(cy) - H^2[(4y-y^2)f\'\' + D(2-y)f\']', sp.simplify((box - rhs)/f))

# ---------------------------------------------------------------------------- (B)
print('(B) (139)-(141)')
yy = sp.symbols('y', positive=True)


def boxpow(m):
    """(Box/H^2) (4/y)^m for x != x' (no delta for non-integer m)."""
    g = (4/yy)**m
    return (4*yy - yy**2)*sp.diff(g, yy, 2) + D*(2 - yy)*sp.diff(g, yy)


# (139): (4/y)^D = 2/((D-1)D) (Box/H^2)(4/y)^(D-1)
report('(139)', sp.simplify((2/((D - 1)*D)*boxpow(D - 1) - (4/yy)**D)/(4/yy)**D))
# (140): (4/y)^(D-1) = 2/(D-2)^2 (Box/H^2)(4/y)^(D-2) - 2/(D-2) (4/y)^(D-2)
report('(140)', sp.simplify((2/(D - 2)**2*boxpow(D - 2) - 2/(D - 2)*(4/yy)**(D - 2) - (4/yy)**(D - 1))/(4/yy)**(D - 2)))
# (141): (4/y)^(D-2) = 2/((D-4)(D-3)) (Box/H^2)(4/y)^(D-3) - 4/(D-4) (4/y)^(D-3)
report('(141)', sp.simplify((2/((D - 4)*(D - 3))*boxpow(D - 3) - 4/(D - 4)*(4/yy)**(D - 3) - (4/yy)**(D - 2))/(4/yy)**(D - 3)))
# (142) nonlocal part: (Box/H^2)(4/y)^(D/2-1) = (D/2)(D/2-1)(4/y)^(D/2-1) for x != x'
report('(142) nonlocal part', sp.simplify((boxpow(D/2 - 1) - (D/2)*(D/2 - 1)*(4/yy)**(D/2 - 1))/(4/yy)**(D/2 - 1)))

# ---------------------------------------------------------------------------- (C)
print('(C) local coefficients (142)-(146)')
# residue rule of (138): Box f > Res[y^(D/2-2) f] 4 pi^(D/2) H^(2-D)/Gamma(D/2-1) * i delta/a^D
res142 = sp.simplify(yy**(D/2 - 2)*(4/yy)**(D/2 - 1)*yy)      # coefficient of 1/y in y^(D/2-2) f
coef142 = res142*4*sp.pi**(D/2)*H**(2 - D)/sp.gamma(D/2 - 1)/H**2  # divide by H^2 for Box/H^2
report('(142) delta coefficient = (4pi)^(D/2) H^-D/Gamma(D/2-1)',
       sp.simplify(sp.powsimp(coef142 - (4*sp.pi)**(D/2)*H**(-D)/sp.gamma(D/2 - 1), force=True)))
# (143): adding 2/((D-4)(D-3)) x [(142) = 0] to (141): local coefficient of (4/y)^(D-2)
loc143 = 2/((D - 4)*(D - 3))*(4*sp.pi)**(D/2)*H**(-D)/sp.gamma(D/2 - 1)
loc144 = sp.I*H**(-D)*(4*sp.pi)**(D/2)*(D - 2)/((D - 4)*(D - 3)*sp.gamma(D/2))
report('(143) -> (144): local coefficient', sp.simplify(sp.gammasimp(sp.I*loc143 - loc144)))
# (145): (1/y)^(D-2) = 4^(2-D) (4/y)^(D-2)
Nloc = sp.I*H**(-D)*sp.pi**(D/2)/((D - 4)*(D - 3)*sp.gamma(D/2)*4**(D/2))
report('(145): local coefficient = 16 (D-2) N', sp.simplify(sp.powsimp(sp.expand_power_base(
    4**(2 - D)*loc144 - 16*(D - 2)*Nloc, force=True), force=True)))
# (146): (1/y)^(D-1) = (1/4)[2/(D-2)^2 Box/H^2 - 2/(D-2)] (1/y)^(D-2)  -> local N[8/(D-2) Box/H^2 - 8]
Bx = sp.symbols('BoxOverH2')
loc146 = sp.Rational(1, 4)*(2/(D - 2)**2*Bx - 2/(D - 2))*16*(D - 2)
report('(146): local part = N[8/(D-2) Box/H^2 - 8]', sp.expand(loc146 - (8/(D - 2)*Bx - 8)))
# check the 1/4 used above: (1/y)^(D-1) = 4^(1-D)(4/y)^(D-1), (4/y)^(D-2) = 4^(D-2)(1/y)^(D-2)
report('(146): factor 4^(1-D) 4^(D-2) = 1/4', sp.simplify(sp.Integer(4)**(1 - D)*sp.Integer(4)**(D - 2) - sp.Rational(1, 4)))
# flat-limit residue: in flat space (1/dx^2)^(D-2) > [i 4 pi^(D/2)/Gamma(D/2-1)]/(2(D-3)(D-4)) mu^(D-4) delta
flatloc = sp.I*4*sp.pi**(D/2)/sp.gamma(D/2 - 1)/(2*(D - 3)*(D - 4))
dsloc_flat = H**(2*D - 4)*16*(D - 2)*Nloc        # (1/y)^(D-2) = H^(4-2D) (1/dx^2)^(D-2) at a = a' = 1
report('flat limit: residue at D=4 of (145) local coefficient vs flat dim reg',
       sp.limit((D - 4)*(dsloc_flat - flatloc), D, 4))
print('    (the finite parts differ by the subtraction scale: ratio = %s)' %
      sp.simplify(sp.gammasimp(dsloc_flat/flatloc)))

# ---------------------------------------------------------------------------- (D)
print('(D) (148)-(150) as operator identities on phi = g(a) exp(ik.x)')
g = sp.Function('g')(a_sym)


def d0(e): return H*a_sym**2*sp.diff(e, a_sym)
def lap(e): return -k2*e
def box_(e): return -a_sym**-2*d0(d0(e)) - (D - 2)*H/a_sym*d0(e) + a_sym**-2*lap(e)


lhs148 = box_(a_sym**n*g)
rhs148 = a_sym**n*box_(g) - (n**2 + n*(D - 1))*H**2*a_sym**n*g - 2*n*H*a_sym**(n - 1)*d0(g)
report('(148)', sp.simplify(sp.expand(lhs148 - rhs148)))
lhs149 = box_(box_(a_sym**n*g))
rhs149 = (a_sym**n*box_(box_(g)) - 2*n*(3*n + D - 1)*H**2*a_sym**n*box_(g) - 4*n*H*a_sym**(n - 1)*d0(box_(g))
          + 4*n**3*H**3*a_sym**(n - 1)*d0(g) + 4*n*(n - 1)*H**2*a_sym**(n - 2)*lap(g)
          + n**2*(n + D - 1)**2*H**4*a_sym**n*g)
report('(149)', sp.simplify(sp.expand(lhs149 - rhs149)))
lhs150 = box_(a_sym**n*d0(g))
rhs150 = a_sym**n*(box_(d0(g)) - n*(n + D - 1)*H**2*d0(g) - 2*n*H/a_sym*d0(d0(g)))
report('(150)', sp.simplify(sp.expand(lhs150 - rhs150)))

# ---------------------------------------------------------------------------- (E)
print('(E) (147) local part and the (1/y)^(D+1) rule used for the corrected Totals')
# (139) in 1/y form: (1/y)^D = (Box/H^2)(1/y)^(D-1)/(2D(D-1))  ->  local N[4/((D-2)(D-1)D) B^2 - 4/((D-1)D) B]
loc147 = sp.expand(Bx * (8/(D - 2)*Bx - 8)/(2*D*(D - 1)))
report('(147): local part = N[4/((D-2)(D-1)D) B^2 - 4/((D-1)D) B]',
       sp.simplify(loc147 - (4/((D - 2)*(D - 1)*D)*Bx**2 - 4/((D - 1)*D)*Bx)))
# Bop y^-D = 2D(D+2) y^(-D-1) - D y^-D  (pointwise; no propagator power, so also as a dim-reg distribution)
def bop(gf):
    return (4*yy - yy**2)*sp.diff(gf, yy, 2) + D*(2 - yy)*sp.diff(gf, yy)
report('Bop y^-D = 2D(D+2) y^(-D-1) - D y^-D',
       sp.simplify(sp.powsimp(sp.expand((bop(yy**(-D)) - 2*D*(D + 2)*yy**(-D - 1) + D*yy**(-D))*yy**(D + 1)), force=True)))
report('Bop y^(1-D) = 2D(D-1) y^-D  (= (139))',
       sp.simplify(sp.powsimp(sp.expand((bop(yy**(1 - D)) - 2*D*(D - 1)*yy**(-D))*yy**D), force=True)))
# general: Bop y^-n = 2n(2n+2-D) y^(-n-1) + n(D-n-1) y^-n
nn = sp.Symbol('nn')
report('Bop y^-n = 2n(2n+2-D) y^(-n-1) + n(D-n-1) y^-n (general n)',
       sp.simplify(sp.powsimp(sp.expand((bop(yy**(-nn)) - 2*nn*(2*nn + 2 - D)*yy**(-nn - 1) - nn*(D - nn - 1)*yy**(-nn))
                                        * yy**(nn + 1)), force=True)))

print('ALL CHECKS PASSED' if ok_all else 'SOME CHECKS FAILED')
