"""g04sym.py -- the symbols in which the printed and ledger rows of Tables XXI-XXXI are written (G04).

X(y): the propagator function of a row (A for an (nA) row, B for (B), C for (nC)); Af(y): an A that appears literally
inside a C row; F(y): the CC scalar function; Iop(g, n) = I^n[g] of B (84) (no integration constant); D, y symbols.
The names and meanings are those of code/T22/engine.py, so that the T22 transcription can be used unchanged.
"""
import sympy as sp

D = sp.Symbol("D")
y = sp.Symbol("y", positive=True)
Xf = sp.Function("X")
Ff = sp.Function("F")
Af = sp.Function("Af")


class Iop(sp.Function):
    """unevaluated iterated integral I^n[expr]"""
    nargs = 2
