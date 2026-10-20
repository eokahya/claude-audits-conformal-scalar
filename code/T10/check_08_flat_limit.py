"""check_08_flat_limit.py -- flat-space limit H -> 0 at fixed comoving time (A text after (101); B after (135)).

Purpose
    Express the structures S1..S9 in comoving time tau (a = e^{H tau}, d_eta = a d_tau) and take H -> 0.
    A kernel sum_j k_j S_j (k_j pure numbers, by dimension counting) tends to a^2 [k1 (d^2)^2 + k7 Lap d^2 + k8 Lap^2];
    it is Poincare invariant iff k7 = k8 = 0 (plane-wave symbol depends on k^2 = -w^2 + |k|^2 only).
    Applied to the vertices of the printed Lagrangians P1..P4, of the invariant images I1, I2, I3 and of the
    noninvariant N1, N2, N3: P1 and I1 tend to (d^2)^2 (Poincare invariant; so the A remark after (119) that a
    nonzero a^2 Box^2 coefficient "would not be zero in flat space and break Poincare invariance" is not a valid
    reason), N1 and N2 break Poincare invariance (excluded), N3 vanishes (allowed).

Expected result
    S1/a^2 -> (d^2)^2, S7/a^2 -> Lap d^2, S8/a^2 -> Lap^2, all others -> 0; Poincare invariant limits for
    P1..P4, I1..I3, N3; not for N1, N2.  Runtime: about 5 s.
"""
import sympy as sp
import time
from common import STRUCT_NAMES, fmt_vec
from derived import assemble

T0 = time.time()
D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
tau = sp.Symbol('tau', real=True)
xs = sp.symbols('x1:4', real=True)
w = sp.Symbol('omega', real=True)
kv = sp.symbols('q1:4', real=True)
a = sp.exp(H*tau)
F = sp.Function('F')(tau, *xs)
lap = lambda G: sum(sp.diff(G, x, 2) for x in xs)
deta = lambda G: a*sp.diff(G, tau)                           # d/d eta = a d/d tau
box = lambda G: -deta(deta(G))/a**2 - (D - 2)*H/a*deta(G) + lap(G)/a**2   # A (62) in comoving time
print('  Box in comoving time = -d_tau^2 - (D-1) H d_tau + a^-2 Lap:',
      sp.simplify(box(F) - (-sp.diff(F, tau, 2) - (D - 1)*H*sp.diff(F, tau) + lap(F)/a**2)) == 0)
S = [a**2*box(box(F)), H**2*a**2*box(F), H**4*a**2*F, H**2*lap(F), H*a*deta(box(F)), H**3*a*deta(F),
     lap(box(F)), lap(lap(F))/a**2, H/a*deta(lap(F))]
pw = sp.exp(sp.I*(sum(q*x for q, x in zip(kv, xs)) - w*tau))
k2 = -w**2 + sum(q**2 for q in kv)
kk = sum(q**2 for q in kv)
symbols_flat = []
for name, Sj in zip(STRUCT_NAMES, S):
    lim = sp.simplify((Sj/a**2).subs(H, 0))
    sym = sp.simplify(sp.expand((lim.subs(F, pw).doit())/pw))
    symbols_flat.append(sym)
    print('  %-14s / a^2 at H = 0: plane-wave symbol %s' % (name, sp.factor(sym)))

R = assemble()
vecs = dict(('V(%s)' % k, v) for k, v in R['printed_vertices'].items())
vecs.update(('V(%s)' % k, v) for k, v in R['inv_vertices'].items())
print()
for name, v in vecs.items():
    sym = sp.expand(sum(c*s for c, s in zip(v, symbols_flat)))
    # Poincare invariance: symbol must be a function of k^2 only -> substitute w^2 = |k|^2 - k2s and check |k| drops out
    k2s = sp.Symbol('K2')
    sym2 = sp.simplify(sym.subs(w**2, kk - k2s).subs(w**4, (kk - k2s)**2))
    inv = all(sp.diff(sym2, q) == 0 for q in kv)
    print('  %-8s flat-space symbol = %-40s Poincare invariant: %s' % (name, sp.factor(sym), inv))
print('runtime %.1f s' % (time.time() - T0))
