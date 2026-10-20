"""check_identities.py -- T21: every identity used in the derivation, checked independently.

Purpose / equations checked
  (a) The (a, a', y) representation of t21lib (d0, d0p, lap, box) against explicit coordinates
      (eta, eta', r = |x - x'|, radial Laplacian in D-1 dimensions), and the AB engine against both.
  (b) i Delta_cf = (aa')^(D/2-1) y^(1-D/2) is flat:  d0 G + d0' G = 0     [B (58)].
  (c) boxhat (Box on functions of y) = box of (B 55);  Box' g(y) = Box g(y).
  (d) Conformal identity  d0^2[a^m phi] = a^m [-a^2 Box phi + Lap phi + m(m+1) a^2 phi],  m = D/2-1.
  (e) (B 73), (B 74), (B 83) (at H = 1), (B 86), (B 87), (B 121) in the two contractions used.
  (f) Quartic absorption  (aa')^m (a^2+a'^2)^2 h = 1/4 eps2 I^2[h] - gamma2[(y-2) h + (D-1)/2 I[h]].
  (g) The split  T5 = T3 - a'^2 d0[d0 G Box X] - (D-2) a' d0[d0 G d0' X]   (and mirror).
  (h) Bookkeeping: the 3rd-6th terms of (B 104) from the printed contractions (B 113)-(B 120).
  (i) The principal block d0^2 d0'^2[(aa')^m J] in terms of the eleven operators.
Method
  sympy; (a) at sample points with 30 digits; (b)-(g) numerically at several sample points with
  generic rational powers and D in {4, 5, 9/2}; (h) exact rational-function algebra.
Expected result: every line ends with OK.   Runtime: about 20 s.
"""
import sympy as sp
from t21lib import a, b, y, D, d0, d0p, lap, box, boxhat, OPS, AB, PS, brute_T34_T56, gen_FX
import printed_inputs as PI

R = sp.Rational
eta, etap, r = sp.symbols('eta etap r', negative=False)
PTS = [{a: R(3, 2), b: R(5, 7), y: R(13, 10)}, {a: R(2, 3), b: R(11, 5), y: R(7, 3)},
       {a: R(1, 3), b: R(1, 2), y: R(1, 5)}]
OKALL = []


def report(name, ok):
    OKALL.append(ok)
    print('%-80s %s' % (name, 'OK' if ok else 'FAIL'))


def close(e1, e2, pts=PTS, tol=1e-22):
    for pt in pts:
        v1, v2 = sp.N(sp.sympify(e1).subs(pt), 40), sp.N(sp.sympify(e2).subs(pt), 40)
        if abs(v1 - v2) > tol * (1 + abs(v1)):
            return False
    return True


p0, q0 = R(-7, 5), R(3, 7)

# (a) representation versus explicit coordinates --------------------------------------------
for DD in (sp.Integer(4), sp.Integer(5), R(9, 2)):
    ac, bc = -1 / eta, -1 / etap
    yc = ac * bc * (r**2 - (eta - etap)**2)
    to_c = {a: ac, b: bc, y: yc}
    g = a**2 * b * y**q0 + b**3 * y**p0 + a * b**2 * y**(p0 + q0)
    gc = g.subs(to_c)
    lapc = lambda h: sp.diff(h, r, 2) + (DD - 2) / r * sp.diff(h, r)
    cpt = [{eta: R(-1, 3), etap: R(-2, 5), r: R(7, 4)}, {eta: R(-3, 2), etap: R(-1, 4), r: R(5, 2)}]
    ok = True
    for lhs_c, rhs in ((sp.diff(gc, eta), d0(g)), (sp.diff(gc, etap), d0p(g)), (lapc(gc), lap(g, DD)),
                       (-sp.diff(gc, eta, 2) * eta**2 + (DD - 2) * sp.diff(gc, eta) * eta + eta**2 * lapc(gc),
                        box(g, DD))):    # a = -1/eta: a^-2 = eta^2, a^-1 = -eta
        ok &= close(lhs_c, rhs.subs(to_c), cpt)
    report('(a) d0, d0p, Lap, Box (B 55) of t21lib vs explicit coordinates, D=%s' % DD, ok)
    # AB engine vs sympy representation (T34, T56 structure functions)
    F, X = gen_FX(p0, q0)
    m = DD / 2 - 1
    G = (a * b)**m * F.expr()
    T34 = d0(d0(G) * lap(X.expr(), DD)) + d0p(d0p(G) * lap(X.expr(), DD))
    T56 = d0(d0(G) * d0p(d0p(X.expr()))) + d0p(d0p(G) * d0(d0(X.expr())))
    (P3, Q3, R3), (P5, Q5, R5) = brute_T34_T56(F, X, DD)
    s = lambda P, Q, Rr: (a * b)**m * ((a * b)**2 * P.expr() + a * b * (a**2 + b**2) * Q.expr()
                                      + (a**2 + b**2)**2 * Rr.expr())
    report('(a) AB engine structure functions reproduce T34, T56, D=%s' % DD,
           close(T34, s(P3, Q3, R3)) and close(T56, s(P5, Q5, R5)))

# (b) flatness of i Delta_cf ------------------------------------------------------------------
for DD in (sp.Integer(4), R(9, 2)):
    G = (a * b)**(DD / 2 - 1) * y**(1 - DD / 2)
    report('(b) d0 G + d0p G = 0 for G = (aa\')^(D/2-1) y^(1-D/2), D=%s' % DD, close(d0(G) + d0p(G), 0))

# (c) boxhat = box on y-functions; Box' = Box ----------------------------------------------
for DD in (sp.Integer(4), R(9, 2)):
    f = y**q0 + 3 * y**p0
    boxp = (-d0p(d0p(f)) - (DD - 2) * b * d0p(f) + lap(f, DD)) / b**2
    report('(c) Box f(y) = (4y-y^2) f\'\' + D(2-y) f\' and Box\' f(y) = Box f(y), D=%s' % DD,
           close(box(f, DD), boxhat(f, DD)) and close(boxp, boxhat(f, DD)))

# (d) conformal identity ----------------------------------------------------------------------
for DD in (sp.Integer(4), sp.Integer(5), R(9, 2)):
    m = DD / 2 - 1
    phi = b**2 * y**q0 + a * b * y**p0 + a**3 / b * y**(q0 - 1)
    lhs = d0(d0(a**m * phi))
    rhs = a**m * (-a**2 * box(phi, DD) + lap(phi, DD) + m * (m + 1) * a**2 * phi)
    report('(d) d0^2[a^m phi] = a^m[-a^2 Box + Lap + m(m+1) a^2] phi, D=%s' % DD, close(lhs, rhs))

# (e) printed identities ------------------------------------------------------------------------
def _I(e, n=1):
    return PS({k: c for k, c in _ps(e).t.items()}).I(n).expr()


def _ps(e):
    e = sp.expand(e)
    out = PS()
    for t in sp.Add.make_args(e):
        c, rr = t.as_independent(y)
        k = 0 if rr == 1 else sp.powsimp(rr, force=True).as_base_exp()[1]
        out = out + PS({k: c})
    return out


for DD in (sp.Integer(4), R(9, 2)):
    m = DD / 2 - 1
    f = y**q0
    c73, c74 = PI.INPUTS['id73']['expr'], PI.INPUTS['id74']['expr']
    lhs73 = b * d0(f) + a * d0p(f)
    rhs73 = c73['faa'].subs(D, DD) * a * b * f + c73['lapI'] * lap(_I(f), DD)
    lhs74 = a * d0(f) + b * d0p(f)
    rhs74 = (a + b)**2 * y * sp.diff(f, y) + c74['faa'].subs(D, DD) * a * b * f + c74['lapI'] * lap(_I(f), DD)
    report('(e) (B 73) and (B 74), D=%s' % DD, close(lhs73, rhs73) and close(lhs74, rhs74))
    n = R(5, 3)
    lhs83 = d0(d0p((a * b)**n * f))
    rhs83 = (a * b)**n * (R(1, 2) * (a + b)**2 * ((DD - 1) * y * sp.diff(f, y) + y**2 * sp.diff(f, y, 2))
                          + R(1, 2) * (a**2 + b**2) * (boxhat(f, DD) + y * sp.diff(f, y))
                          + (n**2 - (DD - 1) * (n - m)) * a * b * f + R(1, 2) * (n - m) * lap(_I(f), DD)
                          - lap(f, DD))
    report('(e) (B 83) at H = 1 (generic n), D=%s' % DD, close(lhs83, rhs83))
    F, X = y**p0, y**q0
    K1, K2, L = _I(sp.diff(F, y) * sp.diff(X, y)), _I(sp.diff(F, y) * sp.diff(X, y, 2), 2), _I(sp.diff(F, y) * sp.diff(X, y, 2))
    J2, J3 = _I(F * sp.diff(X, y, 2), 2), _I(F * sp.diff(X, y, 3), 3)
    Qf = a * b * (y - 2) + a**2 + b**2
    y0, y0p = a * (y - 2) + 2 * b, b * (y - 2) + 2 * a
    ok86 = close(F * lap(X, DD), lap(J2, DD) + PI.INPUTS['id86']['expr']['c'].subs(D, DD) * a * b * K1)
    ok87 = close(F * d0p(d0p(X)), d0p(d0p(J2)) + d0p(d0p(y)) * K1)
    ok121a = close(F * d0(lap(X, DD)),
                   d0(lap(J3, DD)) + d0(lap(y, DD)) * (K1 + K2) + (d0(y) * lap(y, DD) + 2 * a * 4 * Qf) * L)
    ok121b = close(F * d0(d0p(d0p(X))),
                   d0(d0p(d0p(J3))) + d0(d0p(d0p(y))) * (K1 + K2) + (y0 * d0p(d0p(y)) + 2 * y0p * d0(d0p(y))) * L)
    # the y-derivatives entering (121a): d0 Lap' y = 2(D-1) a^2 a', d'_j y d'_j d0 y = 4 a Q
    oky = close(d0(lap(y, DD)), 2 * (DD - 1) * a**2 * b)
    report('(e) (B 86), (B 87), (B 121) for (0;jj) and (0;00), y-derivatives, D=%s' % DD,
           ok86 and ok87 and ok121a and ok121b and oky)

# (f) quartic absorption ------------------------------------------------------------------------
for DD in (sp.Integer(4), R(9, 2)):
    m = DD / 2 - 1
    O = OPS(DD)
    h = y**q0 + y**(p0 - 2)
    lhs = (a * b)**m * (a**2 + b**2)**2 * h
    rhs = R(1, 4) * O['eps2'](_I(h, 2)) - O['gamma2']((y - 2) * h + R(1, 2) * (DD - 1) * _I(h))
    report('(f) (aa\')^m (a^2+a\'^2)^2 h = eps2 I^2[h]/4 - gamma2[(y-2)h + (D-1)I[h]/2], D=%s' % DD,
           close(lhs, rhs))

# (g) the split of T5 --------------------------------------------------------------------------
for DD in (sp.Integer(4), R(9, 2)):
    m = DD / 2 - 1
    G = (a * b)**m * y**p0
    X = y**q0
    T5 = d0(d0(G) * d0p(d0p(X)))
    T3 = d0(d0(G) * lap(X, DD))
    rhs = T3 - b**2 * d0(d0(G) * boxhat(X, DD)) - 2 * m * b * d0(d0(G) * d0p(X))
    report('(g) T5 = T3 - a\'^2 d0[d0 G Box X] - (D-2) a\' d0[d0 G d0\' X], D=%s' % DD, close(T5, rhs))

# (i) principal 4-derivative block (used only for the remark on f_alpha(4A)) ------------------
for DD in (sp.Integer(4), R(9, 2)):
    m = DD / 2 - 1
    O = OPS(DD)
    J = y**(p0 + q0) + y**(q0 - 2)
    lhs = d0(d0(d0p(d0p((a * b)**m * J))))
    mm = m * (m + 1)
    rhs = (O['alpha'](J) - O['delta'](J) + O['zeta'](J) - 2 * mm * O['beta1'](J) + mm * O['eps2'](J)
           + mm**2 * O['gamma1'](J))
    report('(i) d0^2 d0\'^2[(aa\')^m J] = (alpha - delta + zeta - 2m(m+1) beta1 + m(m+1) eps2 + m^2(m+1)^2 gamma1) J, D=%s' % DD,
           close(lhs, rhs))

# (h) bookkeeping (104) from (113)-(120) -------------------------------------------------------
c = PI.INPUTS['c113_120']['expr']
c104 = PI.INPUTS['c104']['expr']
C = PI.INPUTS['C105']['expr']
sub = {sp.Symbol('C2'): C['C2'], sp.Symbol('C3'): C['C3'], sp.Symbol('C4'): C['C4']}
ok = True
for T, lab in (('T3', '3'), ('T4', '3'), ('T5', '4'), ('T6', '4')):
    for prop in ('A', 'C'):
        s = sum(v for (eq, TT, pp), v in c.items() if TT == T and pp == prop)
        target = c104[lab + prop].subs(sub)
        good = sp.simplify(s - target) == 0
        ok &= good
        print('    %s, i Delta_%s: Sum (113)-(120) = %s ; (104) gives %s' % (T, prop, sp.factor(s), sp.factor(target)))
report('(h) 3rd-6th terms of (B 104) = sum of (B 113)-(B 120)', ok)

print('\nALL OK' if all(OKALL) else '\nSOME CHECKS FAILED')
