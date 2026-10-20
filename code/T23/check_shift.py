"""check_shift.py -- shift-symmetry test of the kinetic local terms (T23).

Purpose
    In the rescaled frame the kinetic sector of Paper B (3-point kinetic-kinetic part, B (21)-(22), and the
    4-point kinetic part, B (14)) is built only from vertices with derivatives on both scalar legs
    (-1/2 sqrt(-g~) g~^{mu nu} d phi~ d phi~ expanded in kappa h).  It is invariant under phi~ -> phi~ + const,
    and dimensional regularization preserves this.  Hence the regulated kernel annihilates constants, and
    its divergent local part must be built from shift-symmetric counterterms (P1, P2, P4 of B (131),
    (135)); the c3 structure H^4 a^2 phi~^2 is excluded:   pole of d3 = 0  (kinetic sector).
    Checked here:
      (a) the T13 4-point kernel (exact in D) annihilates constants, including its ln(aa') and H^2 a^2 terms;
      (b) the T15 local log kernel (exact in D) annihilates constants;
      (c) the corrected T23 assembly has pole(d3) = 0 (from derived.py), the printed one does not;
      (d) the hybrid reading (delta terms of Box acting on c*F kept, those of the y^(3-D) part dropped)
          would give pole(d3) = -48 (from check_slot.py numbers), i.e. it violates the symmetry.
Method
    Explicit conformal coordinates a = -1/(H eta), Box of B (55) with one spatial coordinate standing for
    Lap; kernel convention: ln(aa') S delta acts on g as L S g + S(L g), L = ln a (T13, T15).
Expected: (a), (b) zero remainder for g = 1 (and the symbolic S_j(ln a) values); (c) corrected pole 0,
          printed pole -74/3; (d) -48.  Runtime: about 15 s.
"""
import sympy as sp
from printed_inputs import D
import corrected_inputs as CI

H = sp.Symbol('H', positive=True)
eta = sp.Symbol('eta', negative=True)
x = sp.Symbol('x', real=True)
a = -1/(H*eta)
L = sp.log(a)


def box(f):
    return -sp.diff(f, eta, 2)/a**2 - (D - 2)*H/a*sp.diff(f, eta) + sp.diff(f, x, 2)/a**2


S = {'B2': lambda f: a**2*box(box(f)), 'HB': lambda f: H**2*a**2*box(f), 'H4': lambda f: H**4*a**2*f,
     'L': lambda f: H**2*sp.diff(f, x, 2), 'dB': lambda f: H*a*sp.diff(box(f), eta),
     'H3d': lambda f: H**3*a*sp.diff(f, eta)}


def kernel_on(g, nonlog, ln):
    """sum_j [s_j S_j g + l_j (L S_j g + S_j (L g))], structures of corrected_inputs.SHARES."""
    tot = 0
    for k, v in nonlog.items():
        tot += v*S[k](g)
    for k, v in ln.items():
        tot += v*(L*S[k](g) + S[k](L*g))
    return sp.simplify(sp.expand(tot))


print('S_j(ln a): ', {k: sp.simplify(S[k](L)/(H**4*a**2)) for k in ('HB', 'H3d', 'L')}, ' (units H^4 a^2)')
ok = True
for name in ('4pt', 'log3pt'):
    sh = CI.SHARES[name]
    r = kernel_on(sp.Integer(1), sh['nonlog'], sh['ln'])
    print(f'({"a" if name == "4pt" else "b"}) {name:6s} kernel acting on g = 1: {r}')
    ok &= (r == 0)
# the two ln kernels together are O(D-4) (T15 (5)); acting on a generic g they leave only O(D-4)
g = sp.Function('g')(eta, x)
both_nl = {k: CI.SHARES['4pt']['nonlog'].get(k, 0) + CI.SHARES['log3pt']['nonlog'].get(k, 0) for k in ('H4',)}
both_ln = {k: CI.SHARES['4pt']['ln'].get(k, 0) + CI.SHARES['log3pt']['ln'].get(k, 0) for k in ('HB', 'H3d', 'L')}
rg = kernel_on(g, both_nl, both_ln)
print('    4pt ln/H^2a^2 part + log3pt, acting on generic g, divided by (D-4):', sp.simplify(rg/(D - 4)) != 0,
      '(nonzero but finite: the combination is exactly O(D-4))')
print('    combined ln coefficients:', {k: sp.factor(v) for k, v in both_ln.items()}, ' H^4 a^2:', sp.factor(both_nl['H4']))

from derived import assemble, PRINTED_INPUTS, CORRECTED_INPUTS
Rc = assemble(CORRECTED_INPUTS)
Rp = assemble(PRINTED_INPUTS)
print('(c) pole of d3 (units H^{D-4}/(4pi)^{D/2}): corrected', Rc['shift_d3_pole'], '| printed inputs', Rp['shift_d3_pole'],
      '| printed (155) first form:', sp.Rational(-148, 3) + 24)
T4 = sp.limit(Rc['parts']['H4'][0], D, 4)
print('    corrected: Tables T_H4(4) =', T4, '; T16-14 addition 4*[2 m C_A](4) =', sp.limit(4*2*CI.m*CI.CA, D, 4))
print('(d) hybrid reading (b-part delta terms of the 1/y slot kept, a-part dropped): pole(d3) =',
      Rc['shift_d3_pole'] + (-48), '(alpha b-part pole -48 from check_slot.py)')
ok &= (Rc['shift_d3_pole'] == 0)
print('SHIFT SYMMETRY CHECKS PASS (a), (b), (c-corrected):', ok)

# (e) the printed (57), (67), local (72) on constants (a^{D/2} -> a^2; units i kappa^2 k'): observation only
import printed_inputs as PI
Pcs = sp.Symbol('Pc')
for name, eq in (('(57)', PI.EQ57), ('(67)', PI.EQ67)):
    nl = {k: v[0]*Pcs + v[1] for k, v in eq.items()}
    lnp = {k: v[2] for k, v in eq.items() if v[2] != 0}
    r = kernel_on(sp.Integer(1), nl, lnp)
    print(f'(e) printed {name} acting on g = 1: {sp.factor(sp.simplify(r/(H**4*a**2)))} H^4 a^2  (D=4: {sp.simplify((r/(H**4*a**2)).subs(D, 4))})')
lnp72 = {k: v[1] for k, v in PI.EQ72_LOC.items()}
r72 = kernel_on(sp.Integer(1), {}, lnp72)
print(f'(e) printed local (72) acting on g = 1: {sp.factor(sp.simplify(r72/(H**4*a**2)))} H^4 a^2  (D=4: {sp.simplify((r72/(H**4*a**2)).subs(D, 4))})')
print('    (nonzero: consistent with T13-7 for (57), T14-1 for the H^4 term of (67), T15-3 for (72))')
