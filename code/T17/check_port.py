"""check_port.py -- verify that corrected_rows.py reproduces the T16 derived rows exactly (T17 seq. pass).

Purpose   corrected_rows.py re-types the T16 unit brackets on the T17 series engine.  This script feeds the
          SAME truncated propagator series (n <= 3 in (46)-(48)) to
            (i)  the original T16 code (unmodified copy in t16ref/, power sums with symbolic exponents), and
            (ii) the port (engine.Fn, exact in QQ(D, P)),
          and compares every coefficient of every row group (A_CA, A_unit, B, C) of every operator.
Method    exact sympy simplification of the differences.
Expected  'PORT OK: True'.
Runtime   about 1-2 min.
"""
import sys
import os
import importlib.util
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "t16ref"))
spec = importlib.util.spec_from_file_location("t16_derived", os.path.join(HERE, "t16ref", "derived.py"))
t16 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t16)
from powcalc import PS  # noqa: E402  (t16ref copy)

sys.path.insert(0, HERE)
import engine  # noqa: E402
import corrected_rows as cr  # noqa: E402

D, P = engine.D, engine.P
NM = 3


def fn_to_ps(fn):
    return PS({j + sp.Rational(m, 2) * D: engine.to_expr(v) for (m, j), v in fn.t.items()})


def ps_to_dict(ps):
    out = {}
    for s, c in ps.d.items():
        s = sp.expand(s)
        m2 = s.coeff(D, 1) * 2
        j = s - m2 * D / 2
        key = (int(m2), int(sp.simplify(j)))
        out[key] = out.get(key, 0) + c
    return out


A = engine.A_fn(NM); B = engine.B_fn(NM); C = engine.C_fn(NM); F = engine.F_fn()
ref = t16.assemble(None, A=fn_to_ps(A), B=fn_to_ps(B), C=fn_to_ps(C), F=fn_to_ps(F))['rows']
mine = cr.derived_parts(cr.S(A), cr.S(B), cr.S(C), cr.S(F))

ok_all = True
for op in cr.OPS:
    for grp, sign in [('A_CA', 1), ('A_unit', 1), ('B', 1), ('C', -1)]:
        # T16 stores C as U9 * (c9/C_C) = -U9; the port stores +U9.
        r = ps_to_dict(ref[op][grp]) if op in ref else {}
        m = {k: engine.to_expr(v) for k, v in mine[op][grp].f.t.items()}
        keys = set(r) | set(m)
        bad = [k for k in keys if sp.simplify(sp.together(r.get(k, 0) - sign * m.get(k, 0))) != 0]
        ok_all &= not bad
        print("%-7s %-7s terms %3d  %s" % (op, grp, len(keys), "ok" if not bad else "MISMATCH %s" % bad[:4]))
print("PORT OK:", ok_all)
