"""check_K2e_dilatation.py -- K2 parts (b), (c): the local ln(aa') terms are the partners of non-covariant logs.

Post-audit comparison, written after the audit at the author's request. GMPW was not used during the audit;
see README.md in this folder and ../README.md for the provenance and the timeline.

Purpose
    The gauge of GMPW and of Papers A-C preserves the de Sitter dilatation (eta, x) -> lambda (eta, x), under which
    a -> a/lambda and ln(aa') -> ln(aa') - 2 ln(lambda).  A local term ln(aa') x (structure) is therefore not
    dilatation covariant, and neither is a nonlocal term written with a logarithm of a fixed comoving scale,
    ln(mu^2 Dx^2) or ln(H^2 Dx^2/4).  This script shows:
      A. In GMPW (115) the inhomogeneous dilatation shifts of the nonlocal logs and of the local ln(aa') terms
         cancel exactly, structure by structure: (115) as a whole is dilatation covariant.
      B. Equivalently: rewriting GMPW's nonlocal logs in the de Sitter variable y = aa' H^2 Dx^2,
         ln(mu^2 Dx^2) = ln y - ln(aa') + ln(mu^2/H^2),  ln(H^2 Dx^2/4) = ln(y/4) - ln(aa'),
         generates local ln(aa') terms that cancel those of (115) exactly (ln-content bookkeeping).
      C. Explicit Leibniz check (leading term) that the extra pieces of this rewriting are covariant.
      D. The audit's representation (Table VI' + Table X'/12 of T27 plus the Delta c family) is manifestly
         covariant: every row and every counterterm structure scales as lambda^-6, and the row functions depend on
         y only.

Conventions
    GMPW normalization: i Delta = 1/(4 pi^2 Dx^2), d^2 i Delta = i delta^4, hence d^2 (1/Dx^2) = 4 pi^2 i delta^4.
    Constant-coefficient local structures: Q1 = d^2 d'^2 [i delta^4/(aa')], Q2 = H^2 d^2 i delta^4,
    Q3 = H^2 Lap i delta^4;  d.d' delta = -d^2 delta, grad.grad' delta = -Lap delta (constant coefficients).

Expected result
    A: shifts (units kappa^2 ln(lambda)/(48 pi^2)): nonlocal (+1, -19, +18 + 12) and local (-1, +19, -30) on
       (Q1, Q2, Q3); sums zero.  B: ln-content zero in the covariant representation.  C: identity holds; extra
       pieces homogeneous of degree -2.  D: all 15 rows and S1..S6 have degree -6; ln(aa') S_j is not homogeneous.
    Ends with 'K2e: ALL CHECKS PASSED'.  Runtime ~5 s.
"""
import sympy as sp

ok_all = True


def check(label, cond):
    global ok_all
    print(('  [ok]   ' if cond else '  [FAIL] ') + label)
    ok_all = ok_all and bool(cond)


R = sp.Rational
pi = sp.pi
lnl = sp.Symbol('ln_lambda')
unit = sp.Symbol('kappa2')/(48*pi**2)

print('K2e. Dilatation covariance and the ln-content of GMPW (115)')
print()
print('A. Inhomogeneous dilatation shifts in (115) (coefficients of kappa^2 ln(lambda)/(48 pi^2))')
# Nonlocal terms: coefficient x O_out o d^2 [h],  h -> h + c/Dx^2 under dilatation, d^2 (1/Dx^2) = 4 pi^2 i delta^4.
# O_out[i delta^4] in terms of Q1, Q2, Q3:  d^2 d'^2 (1/aa') -> Q1;  d^2 -> Q2/H^2;  Lap -> Q3/H^2.
H = sp.Symbol('H', positive=True)
k2 = sp.Symbol('kappa2')
nonlocal_terms = [
    # (label, coefficient, shift c of h, {Q: factor of O_out[i delta^4]})
    ('T1  kappa^2/(384 pi^4) d^2 d\'^2 {(1/aa\') d^2 [ln(mu^2 Dx^2)/Dx^2]}', k2/(384*pi**4), 2*lnl, {'Q1': 1}),
    ('T2a -19 kappa^2 H^2/(384 pi^4) d^2 d^2 [ln(mu^2 Dx^2)/Dx^2]', -19*k2*H**2/(384*pi**4), 2*lnl, {'Q2': 1/H**2}),
    ('T2b +18 kappa^2 H^2/(384 pi^4) Lap d^2 [ln(mu^2 Dx^2)/Dx^2]', 18*k2*H**2/(384*pi**4), 2*lnl, {'Q3': 1/H**2}),
    ('T3  kappa^2 H^2/(16 pi^4) Lap d^2 [(ln(H^2 Dx^2/4)/2 + 1)/Dx^2]', k2*H**2/(16*pi**4), lnl, {'Q3': 1/H**2}),
]
shift_nl = {'Q1': 0, 'Q2': 0, 'Q3': 0}
for lab, coef, c, qs in nonlocal_terms:
    contrib = {q: sp.simplify(coef*c*4*pi**2*f/(unit*lnl)) for q, f in qs.items()}
    for q, v in contrib.items():
        shift_nl[q] += v
    print('   %-64s -> %s' % (lab, contrib))
# Local ln(aa') terms of (115): ln(aa') -> ln(aa') - 2 ln(lambda)
local_terms = [
    ('L_alpha  kappa^2 d^2 d\'^2 {[ln(aa\')/(96 pi^2)] i delta/(aa\')}', k2/(96*pi**2), {'Q1': 1}),
    ('L_beta   kappa^2 H^2 d.d\' {[19 ln(aa\')/(96 pi^2)] i delta}', 19*k2*H**2/(96*pi**2), {'Q2': -1/H**2}),
    ('L_gamma -kappa^2 H^2 grad.grad\' {[5 ln(aa\')/(16 pi^2)] i delta}', -5*k2*H**2/(16*pi**2), {'Q3': -1/H**2}),
]
shift_loc = {'Q1': 0, 'Q2': 0, 'Q3': 0}
for lab, coef, qs in local_terms:
    contrib = {q: sp.simplify(coef*(-2*lnl)*f/(unit*lnl)) for q, f in qs.items()}
    for q, v in contrib.items():
        shift_loc[q] += v
    print('   %-64s -> %s' % (lab, contrib))
print('   nonlocal total: %s' % shift_nl)
print('   local total   : %s' % shift_loc)
check('all inhomogeneous shifts cancel: GMPW (115) is dilatation covariant as a whole',
      all(sp.simplify(shift_nl[q] + shift_loc[q]) == 0 for q in shift_nl))
print('   Remark: the Q3 balance is 18 (mu-log) + 12 (H-log) = 30 (local).  The H-log of T3 contains the')
print('   de Sitter-breaking k ln(aa\') of the A-type graviton propagator; it is compensated by the A0 part')
print('   (-2/(16 pi^2) of -5/(16 pi^2)) of the local grad.grad\' term (check_K2c part B).')
print()

print('B. ln-content after rewriting the nonlocal logs in the de Sitter variable y')
# The rewriting replaces h by h_cov - ln(aa')/Dx^2 (mu-logs) or h_cov - ln(aa')/(2 Dx^2) (T3);
# the ln-content (coefficient of a constant shift ln(aa') -> ln(aa') + c, per unit c) of O_out d^2[-w/Dx^2] is
# -O_out[4 pi^2 i delta^4] per unit w-weight.
lncont_conv = {'Q1': 0, 'Q2': 0, 'Q3': 0}
for lab, coef, c, qs in nonlocal_terms:
    wt = -1 if c == 2*lnl else -R(1, 2)
    for q, f in qs.items():
        lncont_conv[q] += sp.simplify(coef*wt*4*pi**2*f/unit)
lncont_loc = {'Q1': 0, 'Q2': 0, 'Q3': 0}
for lab, coef, qs in local_terms:
    for q, f in qs.items():
        lncont_loc[q] += sp.simplify(coef*f/unit)
print('   ln-content of the local terms of (115)          : %s' % lncont_loc)
print('   ln-content generated by the rewriting ln -> ln y  : %s' % lncont_conv)
check('in the covariant (y) representation no local ln(aa\') term remains',
      all(sp.simplify(lncont_loc[q] + lncont_conv[q]) == 0 for q in lncont_loc))
print()

print('C. Leibniz check for the leading term:  (1/aa\') d^2 [ln(aa\')/Dx^2]')
eta, etap = sp.symbols('eta etap', negative=True)
r = sp.Symbol('r', positive=True)
lam = sp.Symbol('lambda', positive=True)
s = r**2 - (eta - etap)**2
a = -1/(H*eta)
ap = -1/(H*etap)
lap_r = lambda F: sp.diff(F, r, 2) + 2/r*sp.diff(F, r)
d2x = lambda F: -sp.diff(F, eta, 2) + lap_r(F)
w = sp.log(a*ap)
lhs = d2x(w/s)/(a*ap)
extra = -(2*H/ap)*sp.diff(1/s, eta) - H**2*(a/ap)/s          # the two pieces with derivatives on ln(aa')
rhs = w/(a*ap)*d2x(1/s) + extra                              # d2x(1/s) = 0 pointwise, = 4 pi^2 i delta^4 as a distribution
check('pointwise: (1/aa\') d^2[ln(aa\')/Dx^2] = ln(aa\')/(aa\') d^2(1/Dx^2) - (2H/a\') d_0(1/Dx^2) - H^2 (a/a\')/Dx^2',
      sp.simplify(lhs - rhs) == 0)
scaled = {eta: lam*eta, etap: lam*etap, r: lam*r}
for nm, piece in (('-(2H/a\') d_0(1/Dx^2)', -(2*H/ap)*sp.diff(1/s, eta)), ('-H^2 (a/a\')/Dx^2', -H**2*(a/ap)/s)):
    ratio = sp.simplify(piece.subs(scaled, simultaneous=True)/piece)
    print('   %-24s scales as %s' % (nm, ratio))
    check('%s is homogeneous of degree -2 (covariant, same as (1/aa\') d^2[1/Dx^2])' % nm, sp.simplify(ratio - lam**-2) == 0)
print('   So the only non-covariant piece is ln(aa\')/(aa\') x 4 pi^2 i delta^4, which cancels L_alpha (part B).')
print()

print('D. The audit representation is manifestly covariant')
# rows of T27's combined table: (aa')^p s^q H^{2m} Box^N Lap^n acting on lambda(y), omega(y) or ln x(y)
rows = [('(aa\')^3 Box^3/H^2', 3, 0, 0), ('(aa\')^3 Box^2', 3, 0, 0), ('(aa\')^3 H^2 Box', 3, 0, 0),
        ('(aa\')^3 H^4', 3, 0, 0), ('(aa\')^2 s Box^3/H^2', 2, 1, 0), ('(aa\')^2 s Box^2', 2, 1, 0),
        ('(aa\')^2 s H^2 Box', 2, 1, 0), ('(aa\')^2 s H^4', 2, 1, 0), ('(aa\')^2 H^2 Lap', 2, 0, 1),
        ('(aa\')^2 Lap Box', 2, 0, 1), ('(aa\')^2 Lap Box^2/H^2', 2, 0, 1), ('(aa\') s H^2 Lap', 1, 1, 1),
        ('(aa\') s Lap Box', 1, 1, 1), ('(aa\') s Lap Box^2/H^2', 1, 1, 1), ('(aa\') Lap^2', 1, 0, 2)]
degs = [(-2*p - 2*q - 2*n) for _, p, q, n in rows]
print('   scaling degrees of the 15 rows (Box and H have degree 0, (aa\'), s = a^2 + a\'^2, Lap degree -2):', degs)
check('every row of Table VI\' + Table X\'/12 scales as lambda^-6', all(d == -6 for d in degs))
# Box is dilatation invariant (D = 4): Box = H^2 eta^2 d^2 + 2 H^2 eta d_0
x1 = sp.Symbol('x1', real=True)
Fg = sp.Function('F')
box4 = lambda G, e: -(H*e)**2*(sp.diff(G, e, 2) - sp.diff(G, x1, 2)) + 2*H**2*e*sp.diff(G, e)
G = Fg(lam*eta, lam*x1)
lhsb = box4(G, eta)
u_, v_ = sp.symbols('u v')
rhsb = (-(H*u_)**2*(sp.diff(Fg(u_, v_), u_, 2) - sp.diff(Fg(u_, v_), v_, 2)) + 2*H**2*u_*sp.diff(Fg(u_, v_), u_))
rhsb = rhsb.subs({u_: lam*eta, v_: lam*x1})
check('the de Sitter Box commutes with the dilatation (degree 0)', sp.simplify(sp.expand(lhsb.doit() - rhsb.doit())) == 0)
yv = (r**2 - (eta - etap)**2)/(eta*etap)
check('y = aa\' H^2 Dx^2 = Dx^2/(eta eta\') is dilatation invariant',
      sp.simplify(yv.subs(scaled, simultaneous=True) - yv) == 0)
loc_degs = {'S1 = a^2 Box^2': -2, 'S2 = H^2 a^2 Box': -2, 'S3 = H^4 a^2': -2, 'S4 = H^2 Lap': -2,
            'S5 = H a d_0 Box': -2, 'S6 = H^3 a d_0': -2}
print('   local structures S_j delta^4: degree(S_j) + degree(delta^4) =', {k_: v + (-4) for k_, v in loc_degs.items()})
check('the Delta c family (and every S_j delta^4) scales as lambda^-6', all(v - 4 == -6 for v in loc_degs.values()))
# flat limit of the H^0 rows (coefficients of lambda = ln x/x in T27's combined table; a, a' -> 1, s -> 2)
h0 = {'(aa\')^3 Box^3/H^2': (R(1, 2), 1, 'Box3'), '(aa\')^2 s Box^3/H^2': (R(-1, 6), 2, 'Box3'),
      '(aa\')^2 Lap Box^2/H^2': (R(1, 3), 1, 'LapBox2'), '(aa\') s Lap Box^2/H^2': (R(-1, 6), 2, 'LapBox2')}
flat = {'Box3': 0, 'LapBox2': 0}
for lab, (c, sfac, op) in h0.items():
    flat[op] += c*sfac
print('   flat limit of the H^0 rows: %s Box^3[lambda] + %s Lap Box^2[lambda]' % (flat['Box3'], flat['LapBox2']))
check('the H^0 rows have a Poincare-invariant flat limit (the Lap Box^2 rows cancel; (1/6) Box^3 remains)',
      flat['LapBox2'] == 0 and flat['Box3'] == R(1, 6))
print('   ((1/6) (Box^3/H^2) lambda in units kappa^2 H^4/(4 pi)^4 is kappa^2/(384 pi^4) d^6[ln(H^2 Dx^2/4)/Dx^2] in the flat')
print('    limit, the flat kernel of GMPW (101) with mu = H/2.)')
wt = sp.log(a*ap)
check('a ln(aa\')-weighted structure is not homogeneous (shift -2 ln(lambda))',
      sp.simplify(sp.expand_log(wt.subs(scaled, simultaneous=True) - wt, force=True) + 2*sp.log(lam)) == 0)
print()
print('Conclusion: GMPW (115) and the audit\'s (B.174\') are both dilatation covariant and coincide at x != x\'')
print('(check_K2d).  Their difference is therefore a covariant, symmetric local kernel; check_K2f shows that such a')
print('kernel lies in the four-dimensional counterterm span.  The local ln(aa\') terms of (115) are not a difference.')
print()
print('K2e: ALL CHECKS PASSED' if ok_all else 'K2e: SOME CHECKS FAILED')
