"""check_corrected.py -- T32 sequential pass: (56), (58), (59) and the claims with OUR corrected inputs.

Purpose
    1. Recompute, independently of T31's engine, the complete late-time source of the corrected nonlocal
       tables (C Table II' = T24's Table VI', C Table III' = T26's Table X') under C (54), from T30's key
       integrals S_K and the entry rule (55') = nu c a^(p-2) D^N S_K[f], D = -(a^2 d_a^2 + 4 a d_a).
       Expected (T31 (3)): no a ln a, a, ln^2 a, ln a term in any Total; constants -265/6 (kinetic rep. R),
       5/2 (kinetic canonical), 0 (cross canonical and R3), 797/72 (cross R2), nu included.
    2. Pairing with the local d3 (T23, T25, T11), Paper A's hidden h3 (T12/T31) and the 4-point term (T03):
       booking-independent regulated constant source 2/3 (units u~0 H^4/(4 pi)^2) for c3 = 0.
    3. Corrected (56'), (44')+(56'), (58') with the derived operator (T29-1): pure ln a with coefficient
       kappa^2 H^2 [c3 + 2/(3 (4 pi)^2)] in u~/u~0, i.e. a de Sitter-invariant mass shift; decomposition of the
       printed (56) into the new sign error (T32-1) and inherited parts.
    4. Numerical ODE check (mpmath) of u~1 for the corrected late-time source, operator d_t^2 + H d_t.
    5. The paper's claims evaluated with the corrected result.

Inputs: corrected_inputs.py (ledger: T24, T26, T28, T29, T30, T31, T03, T11, T12, T23, T25); printed targets only
for comparison (printed_inputs.PRINTED_TARGETS).  derived.py is used only in part 3; parts 1-2 are separate code.

Expected result: as stated above; ODE: u(N) - S0 N tends to a constant (no a ln a, no a).  Runtime ~10 s.
"""
import mpmath as mp
import sympy as sp

from corrected_inputs import CORRECTED, a, L, pi
from printed_inputs import PRINTED_TARGETS

R = sp.Rational
S = CORRECTED['S_K']['S']
pair = CORRECTED['W2_pair']['rule']


def Dop(f):
    return sp.expand(-(a**2*sp.diff(f, a, 2) + 4*a*sp.diff(f, a)))


def DopN(f, N):
    for _ in range(N):
        f = Dop(f)
    return f


def entry(struct, N, cL, cW):
    """Entry of one row (units u~0 H^4/(4 pi)^2, without nu): (55') = c a^(p-2) D^N S_K[f]."""
    if struct == 'p3':                                   # (aa')^3: (p, K) = (3, 3)
        return sp.expand(a*DopN(cL*S[3]['Lx'] + cW*S[3]['W'], N))
    return sp.expand(a**2*DopN(cL*S[2]['Lx'] + cW*S[2]['W'], N)    # (aa')^2 (a^2 + a'^2): (4,2) + (2,4)
                     + DopN(cL*S[4]['Lx'] + cW*S[4]['W'], N))


def terms(expr):
    """{(power of a, power of ln a): coefficient} of a Laurent polynomial in a and ln a."""
    lt = sp.Symbol('lt')
    e2 = sp.expand(sp.expand(expr).subs(L, lt)*a**12)
    poly = sp.Poly(e2, a, lt)
    return {(pa - 12, pl): sp.nsimplify(co) for (pa, pl), co in zip(poly.monoms(), poly.coeffs())}


def nonfalling(expr):
    return {k: v for k, v in terms(expr).items() if k[0] >= 0}


# ------------------------------------------------------------------------------------------- part 1
print('1. Late-time source of the corrected nonlocal tables under (54) (units u~0 H^4/(4 pi)^2, nu included)')
print('   [O(a^0) is exact with T30\'s S_K through a^-2; O(1/a) and lower are not complete here]')
consts = {}
for name, tab in CORRECTED['tables'].items():
    if name == 'src':
        continue
    tot = sum(entry(*r) for r in tab['rows']) + pair(tab['W2'])
    tot = sp.expand(tab['nu']*tot)
    nf = nonfalling(tot)
    consts[name] = nf.get((0, 0), 0)
    growing = {k: v for k, v in nf.items() if k != (0, 0)}
    expected = CORRECTED['latetime_constants_T31'][name]
    print(f'   {name:10s}: non-falling part = {nf}   growing terms: {growing if growing else "none"}'
          f'   T31: {expected}   agree: {consts[name] == expected}')
    rows5_8 = [(r, nonfalling(sp.expand(tab['nu']*entry(*r)))) for r in tab['rows'] if r[0] == 's']
    for r, nfr in rows5_8:
        print(f'        row {r}: a ln a coef {nfr.get((1, 1), 0)}, a coef {nfr.get((1, 0), 0)}')

# ------------------------------------------------------------------------------------------- part 2
print()
print('2. Pairing with the local d3 (B/C sign; source +d3), units u~0 H^4/(4 pi)^2')
p = CORRECTED['pairing']
sums = {}
for sector in ('kinetic', 'cross_R2', 'cross_R3', 'A_V5', 'A_V5b'):
    sums[sector] = p[sector]['d3'] + p[sector]['table']
    print(f'   {sector:9s}: d3 = {str(p[sector]["d3"]):>9s}  table constant = {str(p[sector]["table"]):>9s}'
          f'  sum = {sums[sector]}')
# the kinetic table constant used in the pairing is the rep-R value recomputed in part 1:
print('   kinetic table constant (rep R) recomputed in part 1 =', consts['kin_R'],
      ' equals pairing input:', consts['kin_R'] == p['kinetic']['table'])
print('   cross table constants recomputed in part 1: R2 =', consts['cross_R2'], ' R3 =', consts['cross_R3'],
      ' canonical =', consts['cross_can'])
print('   booking independence: cross R2 = R3:', sums['cross_R2'] == sums['cross_R3'],
      ';  Paper A V5 = V5b:', sums['A_V5'] == sums['A_V5b'])
reg = sums['kinetic'] + sums['cross_R3'] + sums['A_V5'] + p['four_point']
print(f'   regulated constant source (c3 = 0) = kinetic {sums["kinetic"]} + cross {sums["cross_R3"]} '
      f'+ A {sums["A_V5"]} + 4-point {p["four_point"]} = {reg}')
d3T28 = CORRECTED['d3_total_T28']['finite']
print('   consistency with T28: d3 = 265/6 - 5/3 - 47/20 =', R(265, 6) - R(5, 3) - R(47, 20), ' (T28:', d3T28, ')')
print('   renormalized source with c3 = -d3 + Dc3: (4pi)^2 Dc3 + reg - d3 =', reg - d3T28,
      '(T31 (5): -2369/60)')

# ------------------------------------------------------------------------------------------- part 3
print()
print('3. Corrected late-time mode functions (derived operator, c = 1: constant S -> S ln a/H^2)')
from derived import corrected_outputs, decomposition, assemble_corrected, c3   # noqa: E402
co = corrected_outputs()
for kk, v in co.items():
    print(f'   {kk}: {v}')
print('   decomposition of the printed (56) bracket [kappa^2 u~1 = s (kappa^2H^2/pi^2)(b1 a ln a + b2 a) u~0]:')
for lab, s, b1, b2 in decomposition():
    print(f'      {lab:42s} s = {s:+d}  b1 = {str(b1):>12s}  b2 = {str(b2):>14s}')
P56 = PRINTED_TARGETS['C56']
print('   -> printed vs step from printed inputs: same bracket, opposite outer sign (new error T32-1)')
print('   -> step vs T31 step Totals: inherited (T31-2..T31-6 new parts of the Totals of IX, X)')
print('   -> T31 vs T29: inherited (T29-1 operator, T29-2 rule (31));  T29 vs fully corrected: inherited input-table')
print('      errors (VIII: T09-2 artifact / T08-1, T12; IX: T24-1..6 and inputs; X: T26-1, T26-2 and inputs)')
# representation dependence of the split local/nonlocal
for lab, ckin, ccr in [('T28 pairing (kin rep R, cross canonical)', consts['kin_R'], consts['cross_can']),
                       ('kin canonical, cross canonical', consts['kin_can'], consts['cross_can']),
                       ('kin rep R, cross R2', consts['kin_R'], consts['cross_R2'])]:
    print(f'   nonlocal-only constant source (56\') [{lab}]: {ckin + ccr}  -> representation dependent')

# ------------------------------------------------------------------------------------------- part 4
print()
print('4. Numerical ODE check: u\'\' + u\' + khat^2 e^{-2N} u = S0 + s2 e^{-2N},  u(0) = u\'(0) = 0  (H = 1, u~0 = 1)')
mp.mp.dps = 20
S0 = mp.mpf(2)/3/(16*mp.pi**2)                 # c3 = 0: regulated constant 2/3
s2 = mp.mpf(-9 + 2)/(16*mp.pi**2)              # falling terms of the corrected tables (kinetic -9, cross +2)
for khat in (0, 1):
    f = lambda N, y, kh=khat: [y[1], S0 + s2*mp.e**(-2*N) - y[1] - kh**2*mp.e**(-2*N)*y[0]]
    sol = mp.odefun(f, 0, [mp.mpf(0), mp.mpf(0)])
    line = f'   khat = {khat}: '
    for N in (4, 8, 12):
        u = sol(N)[0]
        line += f' N={N}: (u - S0 N) = {mp.nstr(u - S0*N, 10)};'
    print(line)
print('   S0 =', mp.nstr(S0, 10), ' -> u~1 = S0 ln a + const + falling: no a ln a, no a term')

# ------------------------------------------------------------------------------------------- part 5
print()
print('5. Claims of Paper C evaluated with the corrected result (within (54))')
G = sp.Symbol('G', positive=True)
res0 = assemble_corrected(dict(S_tot=R(2, 3)))      # c3 = 0 scheme
print('   (a) nonlocal a ln a, a coefficients of u~1:', res0['q'], ' -> the a ln a term of (56) does not exist')
ratio = sp.simplify(sp.expand(res0['u_CC_bracket']*a - 1))
print('   (b) u_CC one-loop/tree (c3 = 0):', ratio, ' -> logarithmic, no power growth; u_CC one loop ~ ln(a)/a falls')
for GH2 in (mp.mpf('1e-10'), mp.mpf('1e-12')):
    coef = 2*GH2/(3*mp.pi)
    print(f'   (c) G H^2 = {mp.nstr(GH2, 2)}: relative correction (2GH^2/3pi) ln a reaches 1 at ln a = {mp.nstr(1/coef, 4)};'
          f'  exact resummation a^(2GH^2/3pi) (mass shift), so no breakdown needing stochastic methods')
print('   (d) the coefficient depends on the finite counterterm c3; it vanishes for c3 =',
      sp.solve(co['S_tot(c3)'], c3)[0], '(no induced mass)')
