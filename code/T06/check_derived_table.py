"""
check_derived_table.py -- T06: pointwise test of the DERIVED Table VI.

Purpose
    Test   F d0^2 d0'^2 A  ==  sum_X X[f_X]   with f_X from derived.assemble()
    (printed inputs), by brute-force differentiation in explicit coordinates
    (checklib.py; independent of the analytic reduction).

Equations checked
    The derived decomposition (notes, section T06, result box "derived Table VI"),
    which replaces Paper A Table VI.

Method
    F = y^p, A = y^q with generic rational p, q (two pairs); integration constants
    zero.  Cartesian coordinates at D = 4 and D = 5, and radial coordinates at the
    non-integer D = 437/100 and 59/10; 30 significant digits; three random points
    for D=4 and one for each other case.

Expected result
    |lhs - rhs| / |lhs| < 1e-25 in every case ("PASS"); two negative controls
    (deliberately wrong tables) give O(1) relative differences.  Runtime ~1 min.
"""
import sympy as sp
from iops import Y
from derived import assemble
from checklib import make_frame, residual
from printed_inputs import default_inputs, D

R = sp.Rational
cases = [(4, 'cart', 0), (4, 'cart', 1), (4, 'cart', 2), (5, 'cart', 3),
         (R(437, 100), 'radial', 4), (R(59, 10), 'radial', 5)]
pq = [(-R(83, 100), R(29, 100)), (R(31, 17), -R(45, 23))]
allok = True
for (p, q) in pq:
    for Dv, mode, seed in cases:
        Fy, Ay = Y**p, Y**q
        inp = {k: (v.subs(D, Dv) if isinstance(v, sp.Basic) else
                   (tuple(sp.sympify(x).subs(D, Dv) for x in v) if isinstance(v, tuple) else v))
               for k, v in default_inputs().items()}
        T, _ = assemble(inp, Fy, Ay)
        fr = make_frame(Dv, mode, seed)
        lhs, rhs, vals = residual(T, Fy, Ay, fr)
        rel = abs(lhs - rhs)/abs(lhs)
        ok = rel < 1e-25
        allok &= ok
        print(f'p={p}, q={q}, D={Dv} ({mode}, seed {seed}):  lhs={sp.N(lhs, 20)}  rel.diff={sp.N(rel, 3)}  {"PASS" if ok else "FAIL"}')
print('ALL PASS' if allok else 'SOME FAIL')

# negative controls: the test must detect a wrong table (drop delta; double zeta's I^5 coefficient)
Fy, Ay = Y**pq[0][0], Y**pq[0][1]
inp = {k: (v.subs(D, 5) if isinstance(v, sp.Basic) else
           (tuple(sp.sympify(x).subs(D, 5) for x in v) if isinstance(v, tuple) else v))
       for k, v in default_inputs().items()}
T, _ = assemble(inp, Fy, Ay)
fr = make_frame(5, 'cart', 3)
for lab, mod in [('delta dropped', {'delta': 0}),
                 ('zeta I^5 coefficient doubled', {'zeta': T['zeta'] + sp.Rational(3, 2)*__import__('iops').Iy(Fy*sp.diff(Ay, Y, 4), 5)})]:
    T2 = dict(T); T2.update(mod)
    lhs, rhs, _ = residual(T2, Fy, Ay, fr)
    print(f'negative control ({lab}): rel.diff = {sp.N(abs(lhs-rhs)/abs(lhs), 4)}  (must be O(1))')
