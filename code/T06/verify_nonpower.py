"""
verify_nonpower.py -- T06 (verifier): numerical test of Table VI with NON-POWER test
functions, non-integer D, random points.

Equations checked
    Paper A Table VI (derived table of the notes; printed table as printed, with
    one correction, and with both corrections) against F(y) d0^2 d0'^2 A(y), with
    the operators of Paper A (80)-(90), for non-power F and A.

Purpose
    The other tests use F = y^p, A = y^q.  Here F = y^p exp(-y/3) and
    A = y^q (1 + y/5)^(-1/2) with p = 17/10, q = 49/20 (p + q > 3), and
    I^n[h](y) = int_0^y (y-s)^(n-1)/(n-1)! h(s) ds (Cauchy formula).  For these
    functions every integration-by-parts boundary term at s = 0 vanishes, so this is
    the zero-constant convention of the notes extended beyond powers.

Method
    Operator coefficients from verify_algebraic.py (coordinate-free engine from
    Paper A (33), (62)): X[f] = sum_k C^X_k(a, a', y) f^(k)(y).  The table entries are
    built with an unevaluated n-fold integral In(h, n) whose y-derivative is
    In(h, n-1); f_X^(k)(y0) is obtained symbolically and each In is evaluated by
    mpmath quadrature (nested integrals reduced to one integral with a polynomial
    kernel).  40-digit working precision.

Expected result
    derived table and corrected printed table: relative residual < 1e-25 at every
    point; printed table as printed and with only one correction: relative
    residuals 0.05-0.5.
    A power-function control (F = y^p, A = y^q) agrees with the exact power formula.
    Runtime ~1-3 min.
"""
import sympy as sp
import mpmath as mp
from verify_algebraic import OPC, LHC, OPS, a, b, y, D, H

mp.mp.dps = 40
R = sp.Rational
s_, t_ = sp.symbols('s_ t_')


class In(sp.Function):
    """In(h, n): n-fold integral int_0^y of h (n >= 1)."""

    @classmethod
    def eval(cls, h, n):
        if n == 0:
            return h
        if h == 0:
            return sp.S.Zero

    def _eval_derivative(self, x):
        h, n = self.args
        if x != y:
            return sp.S.Zero
        return In(h, n - 1) if n > 1 else h


def build(Fy, Ay, which, primes=False, swap=False):
    dA = lambda k: sp.diff(Ay, y, k)
    Fp = sp.diff(Fy, y)
    FA4 = Fy * dA(4)
    Iv = lambda k: In(FA4, k)
    a1, a2, a3 = Fp * dA(1), Fp * dA(2), Fp * dA(3)
    J1 = In(a1, 1) + In(a2, 2) + In(a3, 3)
    J2 = In(a2, 1) + In(a3, 2)
    J3 = In(a3, 1)
    T = {}
    if which == 'derived':
        T['alpha'] = Iv(4)
        T['beta1'] = -(D - 2) * (D - 1) * Iv(4)
        T['beta2'] = R(1, 2) * (D - 2)**2 * Iv(4)
        T['gamma1'] = (R(1, 2) * (D - 2)**3 * (D - 1) * Iv(4) + 4 * (y - 2) * J1
                       + (14 * y**2 - 56 * y + 44) * J2 + 8 * (y - 2) * (y**2 - 4 * y + 6) * J3)
        T['gamma2'] = (R(1, 2) * (D - 2)**2 * y * Iv(3) + 4 * J1 + (8 * y - 16) * J2 + (2 * y**2 - 8 * y + 48) * J3
                       - 12 * (D - 1) * (In(a2, 2) + In(a3, 3)) + (D - 1) * (24 * In(a3, 2) - 12 * In(y * In(a3, 1), 1)))
        T['eps1'] = ((D - 2) * D * Iv(4) + 2 * (D - 2) * In(y * Iv(2), 1) - R(1, 2) * (D - 2) * In(y**2 * Iv(2), 1)
                     - R(1, 2) * (D - 2) * D * In(y * Iv(3), 1) - R(1, 4) * (D - 2)**3 * Iv(5)
                     - (D - 2)**2 * Iv(4) - (D - 2) * (D - 1) * Iv(4))
    else:
        X3 = Fp * dA(3) if primes else Fy * dA(3)
        T['alpha'] = Iv(4)
        T['beta1'] = R(1, 2) * (D - 2)**2 * Iv(4)
        T['beta2'] = -(D - 2) * (D - 1) * Iv(4)
        T['gamma1'] = (R(1, 2) * (D - 2)**3 * (D - 1) * Iv(4) - 2 * (D - 1) * (In(a1, 2) + In(a2, 3) + In(a3, 4))
                       + (12 + 40 * y - 26 * y**2) * (In(a2, 1) + In(a3, 2)) + 8 * (D - 1) * (In(a2, 2) + In(a3, 3))
                       + (-48 * y + 64 * y**2 - 20 * y**3) * In(a3, 1)
                       + (D - 1) * (-24 * In(a3, 2) + 28 * In(y * In(a3, 1), 1) - 14 * In(y**2 * In(a3, 1), 1))
                       - 20 * (D - 1) * In(y * In(a2, 1) + y * In(X3, 2), 1))
        T['gamma2'] = (R(1, 2) * (D - 2)**2 * y * Iv(3) - 32 * y * (In(a2, 1) + In(X3, 2))
                       - 12 * (D - 1) * (In(a2, 2) + In(a3, 3))
                       + (D - 1) * (24 * In(a3, 2) - 12 * In(y * In(a3, 1), 1)) + (48 * y - 26 * y**2) * In(a3, 1))
        T['eps1'] = ((D - 2) * D * Iv(4) + 2 * (D - 2) * In(y * Iv(2), 1) - R(1, 2) * (D - 2) * In(y**2 * Iv(2), 1)
                     - R(1, 2) * (D - 2) * D * In(y * Iv(3), 1) - R(1, 4) * (D - 2)**3 * Iv(5)
                     - (D - 2)**2 * Iv(4) - (D - 2) * (D - 1) * Iv(4)
                     + (In(a1, 3) + In(a2, 4) + In(a3, 5)) + 10 * In(y * In(a2, 1) + y * In(a3, 2), 2)
                     - 4 * (In(a2, 3) + In(a3, 4)) + 7 * In(y**2 * In(a3, 1), 2) - 14 * In(y * In(a3, 1), 2)
                     + 12 * In(a3, 3))
        if swap:
            T['beta1'], T['beta2'] = T['beta2'], T['beta1']
    T['gamma3'] = R(1, 2) * (D - 2)**2 * (y**2 * Iv(2) + y * Iv(3)) + R(1, 2) * (D - 2)**3 * y * Iv(3)
    T['delta'] = -Iv(4)
    T['eps2'] = 6 * (In(a2, 3) + In(a3, 4)) + 6 * In(y * In(a3, 1), 2) - 12 * In(a3, 3)
    T['eps3'] = -(D - 2) * y * Iv(3)
    T['zeta'] = Iv(4) + R(1, 2) * (D - 2) * Iv(5)
    return T


_cache = {}


def num_In(atom, y0):
    """Numerical value of In(h, n) at y = y0 (h may contain In of depth 1)."""
    key = (atom, y0)
    if key in _cache:
        return _cache[key]
    h, n = atom.args
    n = int(n)
    h = sp.expand(h)
    plain, val = 0, mp.mpf(0)
    for term in sp.Add.make_args(h):
        ins = sorted(term.atoms(In), key=str)
        if not ins:
            plain += term
            continue
        assert len(ins) == 1
        inner = ins[0]
        c = sp.cancel(term / inner)
        assert (not c.has(In)) and c.is_polynomial(y)
        h2, mm = inner.args
        mm = int(mm)
        # K(y0, t) = int_t^y0 (y0-s)^(n-1)/(n-1)! c(s) (s-t)^(mm-1)/(mm-1)! ds
        K = sp.integrate((sp.Symbol('Y0') - s_)**(n - 1) / sp.factorial(n - 1) * c.subs(y, s_)
                         * (s_ - t_)**(mm - 1) / sp.factorial(mm - 1), (s_, t_, sp.Symbol('Y0')))
        K = sp.lambdify(t_, sp.expand(K.subs(sp.Symbol('Y0'), y0)), 'mpmath')
        assert not h2.has(In)
        h2f = sp.lambdify(y, h2, 'mpmath')
        val += mp.quad(lambda tt: K(tt) * h2f(tt), [0, y0])
    if plain != 0:
        pf = sp.lambdify(y, plain, 'mpmath')
        val += mp.quad(lambda ss: (y0 - ss)**(n - 1) / mp.factorial(n - 1) * pf(ss), [0, y0])
    _cache[key] = val
    return val


def num_expr(e, y0):
    e = sp.expand(e)
    ins = sorted(e.atoms(In), key=lambda z: (len(str(z)), str(z)))   # deterministic order
    syms = sp.symbols('w0:%d' % max(1, len(ins)))
    rep = dict(zip(ins, syms))
    e2 = e.xreplace(rep)
    vals = {syms[i]: num_In(ins[i], y0) for i in range(len(ins))}
    f = sp.lambdify([y] + list(syms[:len(ins)]), e2, 'mpmath')
    return f(mp.mpf(y0), *[vals[syms[i]] for i in range(len(ins))])


def test(T, Fy, Ay, pt):
    av, bv, y0, Dv, Hv = pt
    sub = {a: av, b: bv, D: Dv, H: Hv}
    rhs = mp.mpf(0)
    for o in OPS:
        f = T[o].subs(D, Dv)
        for k, Ck in OPC[o].items():
            fk = sp.diff(f, y, k) if k else f
            ck = sp.lambdify(y, Ck.subs(sub), 'mpmath')(mp.mpf(y0))
            rhs += ck * num_expr(fk, y0)
    lhs = mp.mpf(0)
    for k, Ck in LHC.items():
        ck = sp.lambdify(y, Ck.subs(sub), 'mpmath')(mp.mpf(y0))
        lhs += ck * sp.lambdify(y, Fy * sp.diff(Ay, y, k), 'mpmath')(mp.mpf(y0))
    return lhs, rhs, abs(lhs - rhs) / abs(lhs)


if __name__ == '__main__':
    p, q = R(17, 10), R(49, 20)
    Fy = y**p * sp.exp(-y / 3)
    Ay = y**q * (1 + y / 5)**R(-1, 2)
    pts = [(R(137, 100), R(61, 100), R(83, 100), R(33, 10), R(11, 10)),
           (R(9, 10), R(22, 10), R(27, 10), R(67, 10), R(7, 10)),
           (R(5, 2), R(3, 4), R(31, 20), R(4), R(1))]
    # power-function control of the quadrature pipeline (exact result known)
    Pp, Pq = y**p, y**q
    e = In(y * In(Pp * sp.diff(Pq, y, 3), 2), 1)
    yy = R(83, 100)
    exact = sp.integrate(sp.Symbol('t') * sp.integrate(sp.integrate((Pp * sp.diff(Pq, y, 3)).subs(y, sp.Symbol('u')),
                         (sp.Symbol('u'), 0, sp.Symbol('v'))), (sp.Symbol('v'), 0, sp.Symbol('t'))), (sp.Symbol('t'), 0, yy))
    print('quadrature control I[y I^2[F\'A\'\'\']] for powers: rel.err =',
          mp.nstr(abs(num_expr(e, yy) - mp.mpf(sp.N(exact, 45))) / abs(mp.mpf(sp.N(exact, 45))), 3))
    cases = [('derived table', build(Fy, Ay, 'derived')),
             ('printed, both corrections', build(Fy, Ay, 'printed', True, True)),
             ('printed as printed', build(Fy, Ay, 'printed', False, False)),
             ('printed, primes only', build(Fy, Ay, 'printed', True, False)),
             ('printed, beta swap only', build(Fy, Ay, 'printed', False, True))]
    for lab, T in cases:
        for pt in pts:
            lhs, rhs, rel = test(T, Fy, Ay, pt)
            verdict = 'PASS' if rel < mp.mpf('1e-30') else 'FAIL'
            print(f'{lab:26s} a={pt[0]}, a\'={pt[1]}, y={pt[2]}, D={pt[3]}:  lhs={mp.nstr(lhs, 15)}  '
                  f'rel.diff={mp.nstr(rel, 2)}  {verdict}')
