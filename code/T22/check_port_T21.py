"""check_port_T21.py -- the T21 derived rows used by T22 equal T21's own code (port check, T22 seq. pass).

Purpose
    corrected_rows.rows_T21 re-types T21's rows_closed (T21:R34, T21:R56) in the engine DSL.  This
    script feeds the same truncated propagator series (A, C to n <= 3; F of (32)) to
    (i) the unmodified T21 code (t21ref/derived.py rows_closed, power sums with sympy coefficients) and
    (ii) the T22 port (engine.py, field arithmetic), and compares every coefficient of every row.
Equations: T21:R34, T21:R56 (ledger T21-1, T21-2); propagators (32), (46), (48).
Expected: PORT OK: True.   Runtime: about 1 min.
"""
import os
import sys
import sympy as sp
from engine import Fn, F_fn, prop, evaluate, D, P, to_expr, A_fn, C_fn
import corrected_rows as cr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "t21ref"))
import t21lib  # noqa: E402
import derived as t21d  # noqa: E402  (t21ref/derived.py)

Dt = t21lib.D   # T21's D symbol (positive=True)


def to_ps(f):
    return t21lib.PS({sp.Integer(j) + sp.Integer(m) * Dt / 2: to_expr(c).subs(D, Dt) for (m, j), c in f.t.items()})


def from_ps(ps):
    out = {}
    for k, c in ps.t.items():
        k = sp.expand(k)
        m = int(2 * k.coeff(Dt, 1))
        j = int(k - m * Dt / 2)
        out[(m, j)] = sp.sympify(c).subs(Dt, D)
    return out


ok_all = True
Fs = F_fn()
for Xname, Xfn in (("A", A_fn(3)), ("C", C_fn(3))):
    f34, f56 = t21d.rows_closed(to_ps(Fs), to_ps(Xfn), Dt)
    my3, my4 = cr.rows_T21(cr.X)
    for lab, ref, mine in (("3", f34, my3), ("4", f56, my4)):
        for op in t21lib.OPNAMES:
            r = ref.get(op)
            refd = {} if r is None or r.is_zero() else from_ps(r.simplify())
            e = mine.get(op, 0)
            myf = Fn() if e == 0 else evaluate(e, Xfn, Fs, {})
            keys = set(refd) | set(myf.t)
            bad = [k for k in keys if sp.simplify(refd.get(k, 0) - to_expr(myf.coeff(*k))) != 0]
            ok = not bad
            ok_all &= ok
            print("X=%s label %s %-6s terms %3d  agree: %s" % (Xname, lab, op, len(keys), ok))
print("PORT OK:", ok_all)
