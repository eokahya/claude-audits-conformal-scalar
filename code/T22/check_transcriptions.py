"""check_transcriptions.py -- three independent transcriptions of the printed rows agree (T22 seq. pass).

Purpose
    The printed rows of Tables XXI-XXXI were transcribed independently three times: by T22
    (printed_inputs.py, all rows), by T20 (t20ref/printed_inputs.py: rows (1A), (2A), (7A), (B)) and by
    T21 (t21ref/printed_targets.py: rows (3A), (4A); C rows = A rows with A -> C, the literal A'' of
    Table XXVIII f(4C) kept).  Each transcription is evaluated on the same truncated propagator series
    (n <= 4) with the engine, and every coefficient is compared, row by row (literal readings).
Expected: every row agrees; ALL TRANSCRIPTIONS AGREE: True.   Runtime: about 1 min.
"""
import os
import sys
import sympy as sp
from engine import Fn, F_fn, evaluate, D, y, Xf, Ff, Af, Iop, A_fn, B_fn, C_fn, to_expr
import printed_inputs as pi_

HERE = os.path.dirname(os.path.abspath(__file__))
X, F = Xf(y), Ff(y)


def d(g, n=1):
    return sp.Derivative(g, (y, n)) if n else g


def I(g, n=1):
    return Iop(g, n) if n else g


def load(name, sub):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, sub, name.split("_", 1)[1] + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


t20pi = load("t20_printed_inputs", "t20ref")
t21pt = load("t21_printed_targets", "t21ref")

SER = {"A": A_fn(4), "B": B_fn(4), "C": C_fn(4)}
Fs = F_fn()


def val(expr, Xn):
    return evaluate(expr, SER[Xn], Fs, {})


def t21_expr(s):
    env = {"F": F, "F1": d(F), "F2": d(F, 2), "A": X, "A1": d(X), "A2": d(X, 2), "A3": d(X, 3),
           "AA2": d(Af(y), 2), "I": lambda e, n=1: I(e, n), "d": lambda e, n=1: d(e, n),
           "R": sp.Rational, "D": D, "y": y}
    return sp.sympify(eval(s, {"__builtins__": {}}, env))


def t20_expr(lst):
    return sum(sp.sympify(c) * y**l * I(y**j * d(F, k) * d(X, m), n) for (c, l, n, j, k, m, Xn) in lst)


def same(f, g):
    keys = set(f.t) | set(g.t)
    return all(sp.simplify(to_expr(f.coeff(*k)) - to_expr(g.coeff(*k))) == 0 for k in keys)


mine = pi_.rows(pi_.VARIANT_DEFAULTS)
ok_all = True
print("T22 vs T20 transcription (rows 1A, 2A, 7A, B)")
for (op, lab), lst in t20pi.P.items():
    Xn = "B" if lab == "B" else "A"
    a, b = val(mine[op][lab], Xn), val(t20_expr(lst), Xn)
    ok = same(a, b)
    ok_all &= ok
    print("   f_%s(%s): %s" % (op, lab, ok))
print("T22 vs T21 transcription (rows 3A, 4A, 3C, 4C)")
for op, rows in t21pt.ROWS_A.items():
    for lab, s in rows.items():
        for XX, labX in (("A", lab), ("C", lab.replace("A", "C"))):
            s2 = t21pt.ROWS_C[op][labX] if XX == "C" else s
            a, b = val(mine[op][labX], XX), val(t21_expr(s2), XX)
            ok = same(a, b)
            ok_all &= ok
            print("   f_%s(%s): %s" % (op, labX, ok))
print("ALL TRANSCRIPTIONS AGREE:", ok_all)
