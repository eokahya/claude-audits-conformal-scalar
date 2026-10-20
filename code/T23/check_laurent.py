"""check_laurent.py -- numerical check of the Laurent expansions of the d_i (T23).

Purpose
    The symbolic Laurent coefficients (pole residue r and finite part f, including Euler's gamma) of the
    curly brackets of d1-d5 (and of the H^3 a d0 coefficient d6) are checked numerically:
      * for the derived d_i with the printed inputs (step check, derived.assemble(PRINTED_INPUTS));
      * for the corrected d_i (sequential pass, derived.assemble(CORRECTED_INPUTS));
      * for the printed first forms of (154)-(156) (exact Gamma functions);
      * for the printed second forms of (154)-(156).
Method: mpmath at 50 digits; for h = 10^-6 and 2*10^-6: r(h) = h [b(4+h) - b(4-h)]/2, f(h) = [b(4+h) + b(4-h)]/2,
    Richardson-extrapolated in h^2; compared with the sympy values.  Also: pi cot(pi D/2) and
    Gamma(D-1)/Gamma(D/2) expansions to O(D-4), symbolically and numerically.
Expected result: every |difference| < 1e-15; "ALL OK: True".   Runtime: about 30 s.
(The corrected d3 has residue 0 and no gamma term: shift symmetry, see check_shift.py.)
"""
import mpmath as mp
import sympy as sp
from printed_inputs import D
import printed_targets as PT
from derived import assemble, laurent, PRINTED_INPUTS, CORRECTED_INPUTS

mp.mp.dps = 50
eps = sp.Symbol('epsilon')

def numeric_laurent(expr):
    f = sp.lambdify(D, expr, modules='mpmath')
    est = []
    for h in (mp.mpf('1e-6'), mp.mpf('2e-6')):
        bp, bm = f(4 + h), f(4 - h)
        est.append((h*(bp - bm)/2, (bp + bm)/2))
    # Richardson in h^2 (errors are O(h^2))
    r = (4*est[0][0] - est[1][0])/3
    fin = (4*est[0][1] - est[1][1])/3
    return r, fin

def sym_num(x):
    return mp.mpf(sp.N(sp.sympify(x).subs(sp.EulerGamma, sp.EulerGamma.evalf(60)), 50))

ok = True
print('== basic expansions ==')
pc = sp.series((sp.pi*sp.cot(sp.pi*D/2)).subs(D, 4 + eps), eps, 0, 2).removeO()
gg = sp.series((sp.gamma(D - 1)/sp.gamma(D/2)).subs(D, 4 + eps), eps, 0, 2).removeO()
gpc = sp.series((sp.gamma(D - 1)/sp.gamma(D/2)*sp.pi*sp.cot(sp.pi*D/2)).subs(D, 4 + eps), eps, 0, 1).removeO()
ga = sp.series((sp.gamma(D/2)/(D - 3)).subs(D, 4 + eps), eps, 0, 2).removeO()
print('  pi cot(pi D/2)          =', sp.expand(pc), '+ O(eps^2)')
print('  Gamma(D-1)/Gamma(D/2)   =', sp.expand(gg), '+ O(eps^2)')
print('  Gamma(D-1)/Gamma(D/2) pi cot =', sp.expand(gpc), '+ O(eps)')
print('  Gamma(D/2)/(D-3)        =', sp.expand(ga), '+ O(eps^2)')

R = assemble(PRINTED_INPUTS)
Rc = assemble(CORRECTED_INPUTS)
cases = []
names = {'B2': 'd1', 'HB': 'd2', 'H4': 'd3', 'L': 'd4', 'dB': 'd5', 'H3d': 'd6(H3d)', 'LB': 'LapBox', 'Ld': 'HLapd0'}
for k in ['HB', 'H4', 'L', 'H3d', 'LB', 'Ld']:
    cases.append(('step ' + names[k], R['brace'][k], R['laurent'][k]))
for k in ['HB', 'H4', 'L', 'H3d']:
    cases.append(('corrected ' + names[k], Rc['brace'][k], Rc['laurent'][k]))
for k in ['HB', 'H4', 'L']:
    cases.append(('printed 1st ' + names[k], PT.first_form(k), laurent(PT.first_form(k))))
    cases.append(('printed 2nd ' + names[k], PT.D_SECOND[k], laurent(PT.D_SECOND[k])))
for lab, expr, (r, f) in cases:
    rn, fn = numeric_laurent(expr)
    dr, df = abs(rn - sym_num(r)), abs(fn - sym_num(f))
    good = dr < mp.mpf('1e-15') and df < mp.mpf('1e-15')
    ok &= good
    print(f'  {lab:24s} symbolic r = {str(r):8s} f = {str(f):34s} | numeric r = {mp.nstr(rn, 18):22s} f = {mp.nstr(fn, 18):22s} | ok {good}')
print('ALL OK:', ok)
