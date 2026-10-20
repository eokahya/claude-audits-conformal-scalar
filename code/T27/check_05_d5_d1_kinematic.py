"""
check_05_d5_d1_kinematic.py -- T27 check 5: is d5 = 2(D-2) d1 (B (173)) a nontrivial check?

The localized divergent parts in Paper B are produced by the eleven external operators (90)-(100), each of the
form f(a,a') * Op_x with f symmetric under a<->a', acting on the local parts of (145)-(147), i.e. on
    L0 = delta^D/a^D,   L1 = (Box/H^2)(delta^D/a^D),   L2 = (Box/H^2)^2 (delta^D/a^D).
Kernel rule: a'^t in front is moved to the right of the x-derivatives, next to the delta (a'^t L delta = L a^t delta).
For every operator x local part that lands in the four-derivative space, the image is computed on test
functions and decomposed in E1..E6 plus E7 = Lap Box, E8 = H a^-1 Lap d0, E9 = a^-2 Lap^2.  We test
  (i)  E5/E1 = 2(D-2)  (the (173) ratio) whenever E1 != 0,
  (ii) the x<->x' symmetry relations of check_04: E5 = 2(D-2)E1, E6 = (D-2)[E2-(D-2)E1], E8 = D E7
       (the E7/E8 adjoint rules are re-derived here on test functions),
  (iii) the printed rows of Tables IV/V (alpha, beta2), VIII/IX (beta2) for the ratio (173), and the delta,
       eps1 rows of Table V for the ratio E8/E7.
Expected: (i) and (ii) hold for every image identically in D, independent of any coefficient function;
(iii) Tables IV/V/VIII/IX satisfy (173) row by row; the delta, eps1 rows of Table V have E8/E7 = -D instead of +D.
Runtime: about 5 s.   Output: expected_output/check_05_d5_d1_kinematic.txt
"""
import sympy as sp
from common import D, a, H, PHI, d0, lap, box, decompose, apply_adjoint, apply_basis
import printed_inputs as PI

NAMES = ['E1_a2Box2', 'E2_H2a2Box', 'E3_H4a2', 'E4_H2Lap', 'E5_Had0Box', 'E6_H3ad0', 'E7_LapBox',
         'E8_Hainv_Lapd0', 'E9_ainv2Lap2']


def apply_E9(f):
    return lap(lap(f)) / a**2


def decompose9(expr):
    """common.decompose extended by E9 = a^-2 Lap^2 (same coefficient-matching method)."""
    import common
    cs = sp.symbols('q0:9')
    combo = sum(c * (apply_basis(nm, PHI) if nm != 'E9_ainv2Lap2' else apply_E9(PHI)) for c, nm in zip(cs, NAMES))
    diff = common._to_poly(expr - combo)
    eqs = []
    dd = sp.collect(diff, common._G + [common.k], evaluate=False)
    for val in dd.values():
        v = sp.expand(sp.powsimp(val, force=True))
        groups = {}
        for t in sp.Add.make_args(v):
            c, rest = t.as_independent(a, H)
            groups[rest] = groups.get(rest, 0) + c
        eqs += list(groups.values())
    sol = sp.solve(eqs, cs, dict=True)[0]
    return {nm: sp.factor(sol.get(c, 0)) for nm, c in zip(NAMES, cs)}


half = D / 2
# f(a,a') as list of (coefficient, s, t) with f = sum coeff a^s a'^t ;  Op_x as a function
OPERATORS = {
    'alpha':  ([(1, half + 1, half + 1)], lambda f: box(box(f))),
    'beta1':  ([(1, half + 1, half + 1)], lambda f: H**2 * box(f)),
    'beta2':  ([(1, half + 2, half), (1, half, half + 2)], lambda f: H**2 * box(f)),
    'gamma1': ([(1, half + 1, half + 1)], lambda f: H**4 * f),
    'gamma2': ([(1, half + 2, half), (1, half, half + 2)], lambda f: H**4 * f),
    'gamma3': ([(1, half + 2, half), (2, half + 1, half + 1), (1, half, half + 2)], lambda f: H**4 * f),
    'delta':  ([(1, half + 1, half - 1), (1, half - 1, half + 1)], lambda f: lap(box(f))),
    'eps1':   ([(1, half, half)], lambda f: H**2 * lap(f)),
    'eps2':   ([(1, half + 1, half - 1), (1, half - 1, half + 1)], lambda f: H**2 * lap(f)),
    'eps3':   ([(1, half + 1, half - 1), (2, half, half), (1, half - 1, half + 1)], lambda f: H**2 * lap(f)),
    'zeta':   ([(1, half - 1, half - 1)], lambda f: lap(lap(f))),
}
# derivative order of Op (Box ~ 2, Lap ~ 2); local part L_k adds 2k; keep total <= 4
ORDER = {'alpha': 4, 'beta1': 2, 'beta2': 2, 'gamma1': 0, 'gamma2': 0, 'gamma3': 0, 'delta': 4, 'eps1': 2,
         'eps2': 2, 'eps3': 2, 'zeta': 4}


def image(opname, kloc):
    fl, op = OPERATORS[opname]
    tot = 0
    for c, s, t in fl:
        inner = a**(t - D) * PHI
        for _ in range(kloc):
            inner = box(inner) / H**2
        tot += c * a**s * op(inner)
    return sp.expand(tot)


print('Check 5(ii-a): adjoint rules for E7, E8 on test functions')
for nm in ('E7_LapBox', 'E8_Hainv_Lapd0'):
    print('  adj(%s) =' % nm, {k: v for k, v in decompose9(apply_adjoint(nm, PHI)).items() if v != 0})

print('Check 5(i)-(ii): images of the external operators on the local parts L0, L1, L2')
allok = True
for opname in OPERATORS:
    for kloc in range(3):
        if ORDER[opname] + 2 * kloc > 4:
            continue
        dec = decompose9(image(opname, kloc))
        e = [dec[n] for n in NAMES]
        r173 = sp.simplify(e[4] - 2 * (D - 2) * e[0])
        r6 = sp.simplify(e[5] - (D - 2) * (e[1] - (D - 2) * e[0]))
        r8 = sp.simplify(e[7] - D * e[6])
        ok = (r173 == 0 and r6 == 0 and r8 == 0)
        allok &= ok
        nz = {n.split('_')[0]: v for n, v in dec.items() if v != 0}
        print('  %-6s on L%d: %s' % (opname, kloc, nz))
        print('           E5-2(D-2)E1=%s  E6-(D-2)[E2-(D-2)E1]=%s  E8-D*E7=%s  -> %s' % (r173, r6, r8, 'symmetric' if ok else 'NOT symmetric'))
print('  all images symmetric and obey (173) identically:', allok)

print('Check 5(iii): printed rows')
T = PI.TABLES_LOCAL
for lab_a, lab_b, rows in (('IV_a2Box2', 'V_Had0Box', ['alpha', 'beta2']), ('VIII_a2Box2', 'IX_Had0Box', ['beta2'])):
    for r in rows:
        ea = T[lab_a]['rows'][T[lab_a]['labels'].index(r)]
        eb = T[lab_b]['rows'][T[lab_b]['labels'].index(r)]
        print('  %s / %s row %s: Had0Box / a2Box2 = %s ; 2(D-2) -> %s' % (lab_b, lab_a, r, sp.factor(eb / ea),
                                                                      sp.simplify(eb / ea - 2 * (D - 2)) == 0))
for r in ('delta', 'eps1'):
    e7 = T['V_LapBox']['rows'][T['V_LapBox']['labels'].index(r)]
    e8 = T['V_Hainv_Lapd0']['rows'][T['V_Hainv_Lapd0']['labels'].index(r)]
    print('  Table V row %s: (H a^-1 Lap d0)/(Lap Box) = %s ; required by symmetry: D' % (r, sp.factor(e8 / e7)))
