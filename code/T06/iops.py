"""
iops.py -- helper for task T06 (Paper A, Table VI).

Purpose
    Represents the indefinite integral I^n[h](y) of Paper A Eq. (68) as an
    unevaluated SymPy function ``Iy(h, n)`` and evaluates it on sums of powers of y
    with ZERO integration constants (the "generic-power convention": for generic
    exponents I[y^s] = y^(s+1)/(s+1), so no constant can be generated; this is the
    convention under which the integration-by-parts steps behind Eq. (74) hold
    exactly).

Contents
    Y            : the symbol y (positive)
    Iy(h, n)     : unevaluated n-fold indefinite integral
    powint(e, n) : termwise n-fold integral of a sum of c*y**s (generic s)
    evalI(e)     : replace every Iy(...) (innermost first) by powint

No paper equation is checked here; this is infrastructure.
"""
import sympy as sp

Y = sp.Symbol('y', positive=True)


class Iy(sp.Function):
    """Iy(h, n): n-fold indefinite integral of h(y) in y (Paper A Eq. (68))."""
    nargs = 2

    def _latex(self, printer):
        h, n = self.args
        nn = '' if n == 1 else '^{%s}' % printer._print(n)
        return r'I%s\left[%s\right]' % (nn, printer._print(h))


def _terms(e):
    """Split e into [(c, s)] with e = sum c*y**s, c independent of y."""
    e = sp.expand(e)
    out = {}
    for t in sp.Add.make_args(e):
        c, rest = t.as_independent(Y, as_Add=False)
        if rest == 1:
            s = sp.Integer(0)
        else:
            s = sp.simplify(Y * sp.diff(rest, Y) / rest)
            c2 = sp.simplify(sp.powsimp(rest / Y**s, force=True))
            if c2.has(Y):
                raise ValueError('not a power of y: %s' % rest)
            c = c * c2
        out[s] = out.get(s, 0) + c
    return [(sp.factor(c), s) for s, c in out.items() if sp.simplify(c) != 0]


def powint(e, n=1):
    """n-fold indefinite integral of a sum of powers of y, zero constants."""
    for _ in range(n):
        acc = 0
        for c, s in _terms(e):
            if s == -1:
                raise ValueError('y^-1 met: log would appear; use generic exponents')
            acc += c * Y**(s + 1) / (s + 1)
        e = acc
    return e


def evalI(e):
    """Evaluate all Iy(h, n) in e (innermost first) with powint."""
    if not e.has(Iy):
        return e
    # innermost-first replacement
    while e.has(Iy):
        found = None
        for sub in sp.preorder_traversal(e):
            if isinstance(sub, Iy) and not sub.args[0].has(Iy):
                found = sub
                break
        e = e.xreplace({found: powint(found.args[0], int(found.args[1]))})
    return e
