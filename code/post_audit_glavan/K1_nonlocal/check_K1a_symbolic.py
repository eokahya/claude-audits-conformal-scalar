#!/usr/bin/env python3
"""K1a: exact comparison of the nonlocal part of Glavan et al. (2020), Eq. (115), with the audit's corrected
nonlocal kernel (T27 corrected output (5)), at x != x' in D = 4.

Post-audit comparison, made after the audit at the author's request. Glavan, Miao, Prokopec and Woodard,
Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549, was not used during the audit.

Method
  The printed operators of (115) are applied literally, in explicit conformal coordinates (eta, eta' and
  X = x - x', with d/dx_i = d/dX_i and d/dx'_i = -d/dX_i), to ln(mu^2 Dx^2)/Dx^2 and to
  [ln(H^2 Dx^2/4)/2 + 1]/Dx^2. The logarithm is kept as a formal symbol ell = ln Dx^2 with
  d(ell) = d(Dx^2)/Dx^2, and ln mu^2 and ln(H^2/4) are kept as constants Lmu2, LH. These constants also
  absorb the +-i pi of ln Dx^2 at timelike separation (Feynman i eps), so a result free of ell, Lmu2 and LH is
  valid at every x != x' off the light cone. Every expression is rational and is reduced with cancel().
  The weight 1/(aa') = H^2 eta eta' sits where the parentheses of (115) put it: inside the outer d^2 d'^2.

Checks
  (0) transcription: the nonlocal terms of (99) and (115) are the same; (60) + (81) + (98) = (115) at x != x';
      (81) = (78) + its x <-> x' image; audit_kernel.py transcribes the stored output of code/T27 (read only).
  (1) each nonlocal term of (115) in closed form, its independence of ln mu^2 and ln(H^2/4), and its
      coefficients on the basis H^2/Dx^6, 1/(aa' Dx^8), H^2 Deta^2/Dx^8 (units kappa^2/pi^4);
  (2) total of (115) minus the audit's kernel: exactly zero;
  (3) diagram by diagram: aa (60) vs kinetic share, ab+ba (81) vs cross share, bb (98) vs CC-CC share (0);
  (4) canonical form (Phi_pp, Phi_ps, Phi_ss) vs code/T27;
  (5) flat limit vs (101); the intermediate identities used in the README's hand derivation;
  (6) sensitivity: 1/(aa') read outside the derivatives, and each term dropped in turn, give nonzero differences;
  (7) exact values at the six sample points (compare with check_K1b_numeric.py).

Expected result: every check prints True and the script ends with ALL CHECKS PASSED.
Runtime: about 30 s on an Apple-silicon laptop (one process). Timing lines go to stderr.
"""
import sys
import time

import sympy as sp

import audit_kernel as A
import glavan_printed as G
from sample_points import POINTS

T0 = time.time()
kappa, H, pi = G.kappa, G.H, sp.pi
eta, etap, X, Y, Z = sp.symbols('eta etap X Y Z')
ell, Lmu2, LH = sp.symbols('ell Lmu2 LH')
S = X**2 + Y**2 + Z**2 - (eta - etap)**2          # Dx^2 at x != x'
DETA = eta - etap
FAIL = []


def report(name, ok):
    print('    %-86s %s' % (name, ok))
    if not ok:
        FAIL.append(name)


def D(f, v):
    """Total derivative in the ring Q(coordinates)[ell, Lmu2, LH] with d(ell) = dS/S."""
    return sp.cancel(sp.diff(f, v) + sp.diff(f, ell) * sp.diff(S, v) / S)


def D2(f, v):
    return D(D(f, v), v)


def box(f):      # d^2 on x
    return sp.cancel(-D2(f, eta) + D2(f, X) + D2(f, Y) + D2(f, Z))


def boxp(f):     # d'^2 on x'
    return sp.cancel(-D2(f, etap) + D2(f, X) + D2(f, Y) + D2(f, Z))


def lap(f):      # nabla^2 on x
    return sp.cancel(D2(f, X) + D2(f, Y) + D2(f, Z))


OPS = {'box': box, 'boxp': boxp, 'lap': lap}
FUNCS = {'LMU': (Lmu2 + ell) / S, 'LH1': (sp.Rational(1, 2) * (LH + ell) + 1) / S}
WEIGHTS = {None: sp.Integer(1), 'inv_aap': H**2 * eta * etap}
_CACHE = {}


def evaluate(term, weight_outside=False):
    """coef * OUTER[weight * INNER[func]] at x != x' (weight_outside=True: weight * OUTER[INNER[func]])."""
    key = (term.outer, term.weight, term.inner, term.func, weight_outside)
    if key not in _CACHE:
        f = FUNCS[term.func]
        for op in term.inner:
            f = OPS[op](f)
        if weight_outside:
            for op in term.outer:
                f = OPS[op](f)
            f = sp.cancel(WEIGHTS[term.weight] * f)
        else:
            f = sp.cancel(WEIGHTS[term.weight] * f)
            for op in term.outer:
                f = OPS[op](f)
        _CACHE[key] = f
    return sp.cancel(term.coef * _CACHE[key])


def total_of(terms, **kw):
    return sp.cancel(sum((evaluate(t, **kw) for t in terms), sp.Integer(0)))


BASIS = (H**2 / S**3, H**2 * eta * etap / S**4, H**2 * DETA**2 / S**4)
BASIS_NAMES = ('H^2/Dx^6', "1/(aa' Dx^8)", 'H^2 Deta^2/Dx^8')


def basis_coeffs(expr):
    """Write expr = (kappa^2/pi^4) sum_i c_i BASIS_i exactly; return (c1, c2, c3)."""
    if expr == 0:
        return (sp.Integer(0),) * 3
    P = sp.expand(sp.cancel(expr * pi**4 / (kappa**2 * H**2) * S**4))
    c = sp.symbols('c1:4')
    resid = sp.expand(P - (c[0] * S + c[1] * eta * etap + c[2] * DETA**2))
    sol = sp.solve(sp.Poly(resid, X, Y, Z, eta, etap).coeffs(), c, dict=True)
    if len(sol) != 1:
        raise ValueError('not in the span of the basis: %s' % expr)
    return tuple(sol[0][ci] for ci in c)


def fmt(cs):
    return '(%s)' % ', '.join('%7s' % sp.sstr(ci) for ci in cs)


def ours(kind='total'):
    if kind == 'total':
        return sp.cancel(A.total(kappa, H, eta, etap, S, pi))
    return sp.cancel(A.SECTOR[kind](kappa, H, eta, etap, S, pi))


def swap(expr):
    """x <-> x' : eta <-> eta', X -> -X."""
    return expr.subs({eta: etap, etap: eta, X: -X, Y: -Y, Z: -Z}, simultaneous=True)


def isotropic(expr):
    r = sp.Symbol('r', positive=True)
    e1 = expr.subs({X: r, Y: 0, Z: 0})
    e2 = expr.subs({X: r / sp.sqrt(3), Y: r / sp.sqrt(3), Z: -r / sp.sqrt(3)})
    return sp.cancel(e1 - e2) == 0


def canonical(expr):
    """(Phi_pp, Phi_ps, Phi_ss): expr = (kappa^2 H^8/(4pi)^4) aa' [p^2 Phi_pp + p s Phi_ps + s^2 Phi_ss]."""
    a, ap, y = sp.symbols('a ap y', positive=True)
    R2 = sp.Symbol('R2', positive=True)
    e = sp.cancel(expr.subs({Y: 0, Z: 0}).subs(X, sp.sqrt(R2)))
    deta = -1 / (H * a) + 1 / (H * ap)
    e = e.subs(R2, y / (a * ap * H**2) + deta**2)
    e = e.subs({eta: -1 / (H * a), etap: -1 / (H * ap)}, simultaneous=True)
    q = sp.cancel(e / (kappa**2 * H**8 / (4 * pi)**4 * a * ap))
    num, den = sp.fraction(sp.together(q))
    if den.has(a) or den.has(ap):
        raise ValueError('denominator depends on a, a\'')
    poly = sp.Poly(sp.expand(num), a, ap)
    cf = {m: poly.coeff_monomial(a**m[0] * ap**m[1]) for m in poly.monoms()}
    if any(sum(m) != 4 for m in cf):
        raise ValueError('not homogeneous of degree 4 in (a, a\')')
    g = lambda i, j: cf.get((i, j), sp.Integer(0))
    if sp.simplify(g(4, 0) - g(0, 4)) != 0 or sp.simplify(g(3, 1) - g(1, 3)) != 0:
        raise ValueError('not symmetric in a <-> a\'')
    phi_ss = sp.factor(g(4, 0) / den)
    phi_ps = sp.factor(g(3, 1) / den)
    phi_pp = sp.factor((g(2, 2) - 2 * g(4, 0)) / den)
    p, s_ = a * ap, a**2 + ap**2
    if sp.cancel(q - (p**2 * phi_pp + p * s_ * phi_ps + s_**2 * phi_ss)) != 0:
        raise ValueError('canonical reconstruction failed')
    yy = A.y_sym
    return tuple(sp.factor(f.subs(y, yy)) for f in (phi_pp, phi_ps, phi_ss))


print('K1a: nonlocal part of Glavan et al. (2020) Eq. (115) vs the audit kernel (T27 (5)); D = 4, x != x\'')
print('     post-audit comparison; Glavan et al. was not used during the audit')
print()

# ---------------------------------------------------------------------------------------------------------
print('(0) transcription checks')
same = all((t.coef, t.outer, t.weight, t.inner, t.func) == (u.coef, u.outer, u.weight, u.inner, u.func)
           for t, u in zip(G.EQ99_NONLOCAL, G.EQ115_NONLOCAL)) and len(G.EQ99_NONLOCAL) == len(G.EQ115_NONLOCAL)
report('(99) and (115) carry the same nonlocal terms (as printed)', same)
for t in G.EQ115_NONLOCAL:
    print('      %-7s %s' % (t.label, G.describe(t)))
N115 = total_of(G.EQ115_NONLOCAL)
N60, N81 = total_of(G.EQ60_NONLOCAL), total_of(G.EQ81_NONLOCAL)
N98 = total_of(G.EQ98_NONLOCAL)
report('nonlocal parts: (60) + (81) + (98) - (115) = 0 at x != x\'', sp.cancel(N60 + N81 + N98 - N115) == 0)
N78 = total_of(G.EQ78_NONLOCAL)
report('nonlocal parts: (81) - [(78) + (78) with x <-> x\'] = 0', sp.cancel(N81 - N78 - swap(N78)) == 0)
report('(115) nonlocal part is x <-> x\' symmetric', sp.cancel(N115 - swap(N115)) == 0)
report('(115) nonlocal part depends on x - x\' only through |x - x\'| (isotropy)', isotropic(N115))
found, ok, msgs = A.check_stored_T27()
for m in msgs:
    print('    ' + m)
if found:
    report('audit_kernel.py = stored output of code/T27/check_10_nonlocal_total.py', ok)
report('audit_kernel.py: kinetic + cross + CC-CC shares = total', sp.cancel(
    ours('kinetic') + ours('cross') + ours('cccc') - ours('total')) == 0)
print('    [%.1f s]' % (time.time() - T0), file=sys.stderr)
print()

# ---------------------------------------------------------------------------------------------------------
print('(1) the nonlocal terms of (115) at x != x\' (closed forms; units kappa^2/pi^4 on the basis)')
print('    basis: B1 = %s, B2 = %s, B3 = %s;  Deta = eta - eta\', 1/(aa\') = H^2 eta eta\'' % BASIS_NAMES)
groups = (('115.1  kappa^2 d^2 d\'^2 ( (1/aa\') d^2 [ln(mu^2 Dx^2)/Dx^2] )/(384 pi^4)', ('115.1',)),
          ('115.2  -kappa^2 H^2 (19 d^4 - 18 nabla^2 d^2) [ln(mu^2 Dx^2)/Dx^2]/(384 pi^4)', ('115.2a', '115.2b')),
          ('115.3  kappa^2 H^2 d^2 nabla^2 [(ln(H^2 Dx^2/4)/2 + 1)/Dx^2]/(16 pi^4)', ('115.3',)))
table = []
for name, labels in groups:
    val = total_of([t for t in G.EQ115_NONLOCAL if t.label in labels])
    free = not (val.has(ell) or val.has(Lmu2) or val.has(LH))
    cs = basis_coeffs(val)
    table.append((name, cs))
    print('    %s' % name)
    print('        = %s' % sp.factor(val))
    report('        free of ln Dx^2, ln mu^2 and ln(H^2/4) (logs and mu enter only at x = x\')', free)
    print('        basis coefficients (B1, B2, B3) = %s' % fmt(cs))
sum_cs = tuple(sum(c[i] for _, c in table) for i in range(3))
print()

# ---------------------------------------------------------------------------------------------------------
print('(2) total nonlocal part of (115) vs the audit kernel')
O = ours('total')
cs_ours = basis_coeffs(O)
print('    (115), sum of the three terms      : %s' % fmt(sum_cs))
print('    audit, T27 corrected output (5)    : %s   [= -2 (1, 1, 15/4)]' % fmt(cs_ours))
report('term-by-term coefficient vectors agree', sum_cs == cs_ours)
diff = sp.cancel(N115 - O)
print('    (115) - audit = %s' % diff)
report('the two nonlocal parts are identical at every x != x\' (exact)', diff == 0)
print('    [%.1f s]' % (time.time() - T0), file=sys.stderr)
print()

# ---------------------------------------------------------------------------------------------------------
print('(3) diagram by diagram (Glavan et al. diagram vs audit sector)')
for name, sector, terms in G.DIAGRAMS:
    val = total_of(terms)
    cs_g, cs_a = basis_coeffs(val), basis_coeffs(ours(sector))
    print('    %-50s Glavan %s   audit %-8s %s' % (name, fmt(cs_g), sector, fmt(cs_a)))
    report('        %s: difference = 0' % name.split(':')[0], sp.cancel(val - ours(sector)) == 0)
print()

# ---------------------------------------------------------------------------------------------------------
print('(4) canonical form, units (kappa^2 H^8/(4pi)^4) aa\' [p^2 Phi_pp + p s Phi_ps + s^2 Phi_ss], y = aa\'H^2Dx^2')
for name, val, ref in (('(115) total', N115, A.CANON_TOTAL), ('(60) aa', N60, A.CANON_KINETIC),
                       ('(81) ab+ba', N81, A.CANON_CROSS)):
    phis = canonical(val)
    print('    %-12s Phi_pp = %-28s Phi_ps = %-14s Phi_ss = %s' % (name, *[sp.sstr(f) for f in phis]))
    report('        = code/T27 (%s)' % name, all(sp.cancel(f - r) == 0 for f, r in zip(phis, ref)))
print('    [%.1f s]' % (time.time() - T0), file=sys.stderr)
print()

# ---------------------------------------------------------------------------------------------------------
print('(5) flat limit and the identities of the hand derivation (README)')
N101 = total_of(G.EQ101_NONLOCAL)
print('    (101) nonlocal term at x != x\': %s' % sp.factor(N101))
report('(101): kappa^2 d^6[ln(mu^2 Dx^2)/Dx^2]/(384 pi^4) = -2 kappa^2/(pi^4 Dx^8)',
       sp.cancel(N101 + 2 * kappa**2 / (pi**4 * S**4)) == 0)
for name, val in (('(115)', N115), ('(81)', N81), ('(60)', N60), ('audit', O)):
    c2 = basis_coeffs(val)[1]   # only B2 = 1/(aa'Dx^8) survives H -> 0 (a, a' -> 1); B1, B3 carry H^2
    print('    H -> 0 of %-6s: %s kappa^2/(pi^4 Dx^8)' % (name, c2))
report('H -> 0 of (115) and of (81) equals (101); (60) has no flat part',
       basis_coeffs(N115)[1] == -2 and basis_coeffs(N81)[1] == -2 and basis_coeffs(N60)[1] == 0)
L = FUNCS['LMU']
ident = (
    ('d^2 [ln(mu^2 Dx^2)/Dx^2] = -4/Dx^4', box(L), -4 / S**2),
    ('d^2 [1/Dx^2] = 0', box(1 / S), 0),
    ('d^2 nabla^2 [1/Dx^2] = 0  (the "+1" of the last term)', box(lap(1 / S)), 0),
    ("d^2 d'^2 [eta eta' (-4/Dx^4)] = -768 eta eta'/Dx^8 + 64/Dx^6", box(boxp(eta * etap * (-4 / S**2))),
     -768 * eta * etap / S**4 + 64 / S**3),
    ('d^4 [ln(mu^2 Dx^2)/Dx^2] = -32/Dx^6', box(box(L)), -32 / S**3),
    ('nabla^2 d^2 [ln(mu^2 Dx^2)/Dx^2] = -48/Dx^6 - 96 Deta^2/Dx^8', lap(box(L)), -48 / S**3 - 96 * DETA**2 / S**4),
    ('d^2 nabla^2 [(ln(H^2Dx^2/4)/2 + 1)/Dx^2] = -24/Dx^6 - 48 Deta^2/Dx^8', box(lap(FUNCS['LH1'])),
     -24 / S**3 - 48 * DETA**2 / S**4),
    ('d^6 [ln(mu^2 Dx^2)/Dx^2] = -768/Dx^8', box(box(box(L))), -768 / S**4),
)
for name, lhs, rhs in ident:
    report(name, sp.cancel(lhs - rhs) == 0)
print('    [%.1f s]' % (time.time() - T0), file=sys.stderr)
print()

# ---------------------------------------------------------------------------------------------------------
print('(6) sensitivity of the comparison (each line must be nonzero)')
t1 = G.EQ115_NONLOCAL[0]
alt = sp.cancel(evaluate(t1, weight_outside=True) + total_of(G.EQ115_NONLOCAL[1:]))
cs_alt = basis_coeffs(sp.cancel(alt - O))
print('    1/(aa\') read OUTSIDE d^2 d\'^2 in term 115.1:  (115)alt - audit = %s  i.e. -kappa^2 H^2/(6 pi^4 Dx^6)'
      % fmt(cs_alt))
report('the misreading changes the result (the printed parentheses are needed for agreement)',
       cs_alt == (sp.Rational(-1, 6), 0, 0))
for t in G.EQ115_NONLOCAL:
    rest = [u for u in G.EQ115_NONLOCAL if u.label != t.label]
    cs_d = basis_coeffs(sp.cancel(total_of(rest) - O))
    print('    term %-7s dropped:  difference = %s' % (t.label, fmt(cs_d)))
    report('        term %s is necessary' % t.label, any(c != 0 for c in cs_d))
print()

# ---------------------------------------------------------------------------------------------------------
print('(7) exact values at the sample points, in units kappa^2/pi^4 (compare check_K1b_numeric.py)')
for (lab, e, x, ep, xp, h, mu) in POINTS:
    R = sp.Rational
    sub = {eta: R(e), etap: R(ep), X: R(x[0]) - R(xp[0]), Y: R(x[1]) - R(xp[1]), Z: R(x[2]) - R(xp[2]), H: R(h)}
    s_val = S.subs(sub)
    g_val = sp.cancel(N115.subs(sub) * pi**4 / kappa**2)
    o_val = sp.cancel(O.subs(sub) * pi**4 / kappa**2)
    kind = 'spacelike' if s_val > 0 else 'timelike '
    print('    %s  Dx^2 = %-11s %s  (115): %-28s audit: %-28s difference: %s'
          % (lab, sp.sstr(s_val), kind, sp.N(g_val, 22), sp.N(o_val, 22), g_val - o_val))
    report('        %s exact difference = 0' % lab, g_val - o_val == 0)
print()

print('runtime %.1f s' % (time.time() - T0), file=sys.stderr)
if FAIL:
    print('FAILED CHECKS: %d' % len(FAIL))
    for f in FAIL:
        print('  - ' + f)
    sys.exit(1)
print('ALL CHECKS PASSED')
