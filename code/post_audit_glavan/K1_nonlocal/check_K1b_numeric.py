#!/usr/bin/env python3
"""K1b: brute-force numerical evaluation of the printed nonlocal part of Glavan et al. (2020), Eq. (115),
compared with the audit's corrected nonlocal kernel (T27 corrected output (5)), at x != x' in D = 4.

Post-audit comparison, made after the audit at the author's request. Glavan, Miao, Prokopec and Woodard,
Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549, was not used during the audit.

Method (independent of check_K1a_symbolic.py: no symbolic differentiation, no chain rule, no closed forms of the
printed terms)
  - Eight separate coordinates (eta, x1, x2, x3, eta', x1', x2', x3'); d^2 = -d_eta^2 + sum_i d_{x_i}^2 acts on x,
    d'^2 on x', nabla^2 on the x_i.
  - The printed functions are evaluated literally with complex logarithms and the Feynman prescription of
    Glavan et al. (20): Dx^2 = |x - x'|^2 - (|eta - eta'| - i eps)^2, i.e. Im Dx^2 > 0 (ln Dx^2 = ln|Dx^2| + i pi
    at timelike separation).
  - Every second derivative is a 5-point central difference (step 1e-9, 90 significant digits); the operators
    are nested exactly in the printed order, with 1/(aa') = H^2 eta eta' inside the outer d^2 d'^2 as printed.
Checks, at six points (three spacelike, three timelike; different H and mu):
  (a) the four printed nonlocal terms of (115), and their total, against the audit kernel
      -(2 kappa^2/pi^4)[H^2/Dx^6 + 1/(aa' Dx^8) + (15/4) H^2 Deta^2/Dx^8];
  (b) the imaginary part of the total (the i pi of timelike logarithms must drop out at x != x');
  (c) independence of mu, of the H inside ln(H^2 Dx^2/4) and of the "+1" (they are local, x = x' only);
  (d) diagram by diagram: (60) vs the audit's kinetic share, (81) vs the cross share;
  (e) sensitivity: 1/(aa') read outside d^2 d'^2 gives a visibly different value.
Expected result: relative differences below 1e-20 for (a)-(d), an O(1e-2..1) difference for (e), and the
final line ALL CHECKS PASSED. Runtime: a few seconds (one process). Timing lines go to stderr.
"""
import sys
import time

import mpmath as mp
import sympy as sp

import audit_kernel as A
import glavan_printed as G
from sample_points import POINTS

T0 = time.time()
mp.mp.dps = 90
STEP = mp.mpf('1e-9')
IM_EPS = mp.mpf('1e-70')
TOL = mp.mpf('1e-20')
FAIL = []


def report(name, ok):
    print('    %-80s %s' % (name, ok))
    if not ok:
        FAIL.append(name)


def dx2(c):
    """Feynman interval of Glavan et al. (20): Im Dx^2 = +0 (2 eps |Delta eta|)."""
    r2 = (c[1] - c[5])**2 + (c[2] - c[6])**2 + (c[3] - c[7])**2
    return mp.mpc(r2 - (c[0] - c[4])**2, IM_EPS)


def f_LMU(c, par):
    s = dx2(c)
    return mp.log(par['mu']**2 * s) / s


def f_LH1(c, par):
    s = dx2(c)
    return (mp.log(par['Hlog']**2 * s / 4) / 2 + par['one']) / s


FUNCS = {'LMU': f_LMU, 'LH1': f_LH1}


def make_op(dirs):
    """Sum of sign * d^2/dc_k^2 over (k, sign) in dirs, 5-point stencil, sharing the centre value."""
    def op(f):
        def g(c, par):
            f0 = f(c, par)
            acc = 0
            for k, sign in dirs:
                vals = []
                for t in (2, 1, -1, -2):
                    cc = list(c)
                    cc[k] = c[k] + t * STEP
                    vals.append(f(tuple(cc), par))
                acc += sign * (-vals[0] + 16 * vals[1] + 16 * vals[2] - vals[3] - 30 * f0)
            return acc / (12 * STEP**2)
        return g
    return op


OPS = {'box': make_op(((0, -1), (1, 1), (2, 1), (3, 1))),
       'boxp': make_op(((4, -1), (5, 1), (6, 1), (7, 1))),
       'lap': make_op(((1, 1), (2, 1), (3, 1)))}


def term_value(term, c, par, weight_outside=False):
    """coef * OUTER[weight * INNER[func]] at the point c, in units kappa^2/pi^4 (kappa = 1)."""
    f = FUNCS[term.func]
    for op in term.inner:
        f = OPS[op](f)
    if term.weight == 'inv_aap' and not weight_outside:
        inner_f = f
        f = lambda cc, pp, inner_f=inner_f: pp['H']**2 * cc[0] * cc[4] * inner_f(cc, pp)
    for op in term.outer:
        f = OPS[op](f)
    val = f(c, par)
    if term.weight == 'inv_aap' and weight_outside:
        val = par['H']**2 * c[0] * c[4] * val
    coef = sp.lambdify((G.kappa, G.H), term.coef * sp.pi**4, modules='mpmath')(1, par['H'])
    return coef * val


def sum_terms(terms, c, par, **kw):
    return sum((term_value(t, c, par, **kw) for t in terms), mp.mpc(0))


def audit(kind, c, par):
    s = (c[1] - c[5])**2 + (c[2] - c[6])**2 + (c[3] - c[7])**2 - (c[0] - c[4])**2
    fn = A.total if kind == 'total' else A.SECTOR[kind]
    return fn(1, par['H'], c[0], c[4], s, mp.pi) * mp.pi**4


def basis(c, par):
    s = (c[1] - c[5])**2 + (c[2] - c[6])**2 + (c[3] - c[7])**2 - (c[0] - c[4])**2
    h2 = par['H']**2
    return (h2 / s**3, h2 * c[0] * c[4] / s**4, h2 * (c[0] - c[4])**2 / s**4)


def rel(a, b):
    return abs(a - b) / abs(b)


# Hand-derived closed forms of the printed terms (README), on the basis (H^2/Dx^6, 1/(aa'Dx^8), H^2 Deta^2/Dx^8):
HAND = {'115.1': (mp.mpf(1) / 6, -2, 0), '115.2': (-mp.mpf(2) / 3, 0, -mp.mpf(9) / 2), '115.3': (-mp.mpf(3) / 2, 0, -3)}

print('K1b: brute-force numerical evaluation of the printed nonlocal part of Glavan et al. (115), D = 4, x != x\'')
print('     post-audit comparison; values in units kappa^2/pi^4; 5-point stencil, step %s, %d digits'
      % (mp.nstr(STEP, 2), mp.mp.dps))
print()
worst = {'a': 0, 'b': 0, 'c': 0, 'd': 0}
for (lab, e, x, ep, xp, h, mu) in POINTS:
    c = tuple(mp.mpf(sp.Rational(v).p) / mp.mpf(sp.Rational(v).q) for v in (e, *x, ep, *xp))
    q = lambda v: mp.mpf(sp.Rational(v).p) / mp.mpf(sp.Rational(v).q)
    par = {'H': q(h), 'mu': q(mu), 'Hlog': q(h), 'one': mp.mpf(1)}
    s_val = mp.re(dx2(c))
    print('%s  eta = %s, eta\' = %s, x - x\' = (%s), H = %s, mu = %s, Dx^2 = %s (%s)'
          % (lab, e, ep, ', '.join(mp.nstr(c[i] - c[i + 4], 6) for i in (1, 2, 3)), h, mu, mp.nstr(s_val, 8),
             'spacelike' if s_val > 0 else 'timelike'))
    vals = {t.label: term_value(t, c, par) for t in G.EQ115_NONLOCAL}
    b = basis(c, par)
    for name, labels in (('115.1', ('115.1',)), ('115.2', ('115.2a', '115.2b')), ('115.3', ('115.3',))):
        v = sum(vals[l] for l in labels)
        hand = sum(HAND[name][i] * b[i] for i in range(3))
        r = rel(mp.re(v), hand)
        worst['a'] = max(worst['a'], r)
        print('    term %-6s numerical %-30s hand-derived closed form %-30s rel. diff %s'
              % (name, mp.nstr(mp.re(v), 22), mp.nstr(hand, 22), mp.nstr(r, 3)))
        report('        term %s: rel. diff < 1e-20' % name, r < TOL)
    tot = sum(vals.values())
    ours = audit('total', c, par)
    r = rel(mp.re(tot), ours)
    ri = abs(mp.im(tot)) / abs(tot)
    worst['a'], worst['b'] = max(worst['a'], r), max(worst['b'], ri)
    print('    (115) total    %-32s audit kernel %-32s rel. diff %s' % (mp.nstr(mp.re(tot), 22), mp.nstr(ours, 22),
                                                                       mp.nstr(r, 3)))
    report('        (a) (115) nonlocal part = audit kernel (rel. diff < 1e-20)', r < TOL)
    print('    imaginary part / |total| = %s' % mp.nstr(ri, 3))
    report('        (b) the i pi of ln Dx^2 drops out (|Im|/|total| < 1e-20)', ri < TOL)
    par2 = dict(par, mu=par['mu'] * mp.mpf('7.3'), Hlog=par['Hlog'] * 3, one=mp.mpf(0))
    tot2 = sum_terms(G.EQ115_NONLOCAL, c, par2)
    r2 = rel(tot2, tot)
    worst['c'] = max(worst['c'], r2)
    print('    with mu -> 7.3 mu, H -> 3H inside ln(H^2Dx^2/4), "+1" -> 0:  rel. change %s' % mp.nstr(r2, 3))
    report('        (c) mu, ln(H^2/4) and "+1" invisible at x != x\'', r2 < TOL)
    for dname, sector, terms in G.DIAGRAMS[:2]:
        v = sum_terms(terms, c, par)
        o = audit(sector, c, par)
        r = rel(mp.re(v), o)
        worst['d'] = max(worst['d'], r)
        print('    %-12s %-32s audit %-8s %-32s rel. diff %s' % (dname.split(':')[0], mp.nstr(mp.re(v), 22), sector,
                                                                 mp.nstr(o, 22), mp.nstr(r, 3)))
        report('        (d) %s = audit %s share' % (dname.split(':')[0], sector), r < TOL)
    alt = term_value(G.EQ115_NONLOCAL[0], c, par, weight_outside=True) + sum(
        vals[t.label] for t in G.EQ115_NONLOCAL[1:])
    ra = rel(mp.re(alt), ours)
    print('    (e) 1/(aa\') outside d^2 d\'^2: %s  rel. diff from audit %s (expected -(1/6)B1/audit = %s)'
          % (mp.nstr(mp.re(alt), 15), mp.nstr(ra, 6), mp.nstr(abs(b[0] / 6 / ours), 6)))
    report('        (e) the misreading is clearly distinguishable (rel. diff > 1e-6)', ra > mp.mpf('1e-6'))
    print('    [%.1f s]' % (time.time() - T0), file=sys.stderr)
    print()

print('worst relative differences: (a) %s  (b) %s  (c) %s  (d) %s'
      % tuple(mp.nstr(worst[k], 3) for k in 'abcd'))
print('runtime %.1f s' % (time.time() - T0), file=sys.stderr)
if FAIL:
    print('FAILED CHECKS: %d' % len(FAIL))
    for f in FAIL:
        print('  - ' + f)
    sys.exit(1)
print('ALL CHECKS PASSED')
