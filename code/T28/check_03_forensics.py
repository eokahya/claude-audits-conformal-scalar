"""
check_03_forensics.py  --  T28: how were the printed C (36)-(38) (= Erratum (2)-(4)) put together?

Purpose
    The printed d2, d3, d4 of Paper C are not reproduced by any combination rule (check_02).  This script
    decomposes each printed value into its three printed pieces -- rational function R_C(D), constant,
    gamma coefficient -- and identifies, by EXACT identities, which printed inputs of Papers A and B they
    were built from, and where they deviate.

Identities tested (R = rational part of an expansion, i.e. the printed fraction; c = printed constant)
    constants:  c_C = c_K - c_A                         (d2: -327/80 = -4 - 7/80, d3: -33421/3600 = -9 - 1021/3600,
                                                          d4: 2759/540 = 5 + 59/540)  => s_A = -1
    d2:  R_C2 = R_K2 + 4(D-1) R_X2                      (expected R_K2 + w8 R_X2, w8 = 8(D-1)/(D-2))
         gamma_C2 = -gamma_K2 + 12 gamma_X2              (expected +gamma_K2 + 12 gamma_X2)
    d3:  2 R_C3 = -R_A3 + R_K3' + w8 R_X3,  R_K3' = R_K3 with -1376 -> +1376
         gamma_C3 = -gamma_A3 + gamma_K3 + 12 * (-17/36)   (-17/36 = gamma coefficient of B (162)'s closed form)
    d4:  R_C4 = -R_A4 + R_K4 + Y4,  Y4 = -(D-2)^2 (9D^4-71D^3-256D^2-400D+184)/(8(D-4)(D-3)(D-1)^2)
         (expected w8 R_X4 = -(D-2)^3 (9D^4-71D^3+256D^2-400D+184)/(32(D-4)(D-3)(D-1)))
         gamma_C4 = -2327/9: search over +-gamma_A + gamma_K(closed/expansion) + w gamma_X(closed/expansion).

Expected result  all identities hold exactly (sympy residual 0), except that no rule reproduces gamma_C4.
Runtime  ~ 4 s.
"""
import itertools
import sympy as sp
import printed_inputs as P
from derived import laurent, D, default_inputs, assemble

R_ = sp.Rational
EG = sp.EulerGamma
w8 = 8 * (D - 1) / (D - 2)


def split(expr):
    """Split a printed expansion 'rational(D) + const + g*EulerGamma' into (rational, const, g)."""
    e = sp.expand(sp.sympify(expr))
    g = e.coeff(EG)
    rest = sp.expand(e - g * EG)
    terms = sp.Add.make_args(rest)
    const = sum((t for t in terms if t.free_symbols == set()), sp.Integer(0))
    rat = sp.together(rest - const)
    return rat, const, g


A = {i: split(P.A_d[i]['second']) for i in (2, 3, 4)}
K = {i: split(P.B_K[i]['second']) for i in (2, 3, 4)}
X = {i: split(P.B_X[i]['second']) for i in (2, 3, 4)}
C = {i: split(P.TARGETS_C_d[i]) for i in (2, 3, 4)}
gXclosed = {i: laurent(P.B_X[i]['first'])[2] for i in (2, 3, 4)}
gKclosed = {i: laurent(P.B_K[i]['first'])[2] for i in (2, 3, 4)}

print('--- constants: c_C - (c_K - c_A) ---')
for i in (2, 3, 4):
    print('  d%d: c_C = %s, c_K = %s, c_A = %s, residual c_C - (c_K - c_A) = %s' % (
        i, C[i][1], K[i][1], A[i][1], sp.simplify(C[i][1] - (K[i][1] - A[i][1]))))

print('--- d2 ---')
r = sp.factor(sp.together(C[2][0] - K[2][0] - 4 * (D - 1) * X[2][0]))
print('  R_C2 - R_K2 - 4(D-1) R_X2 =', r)
r8 = sp.factor(sp.together(C[2][0] - K[2][0] - w8 * X[2][0]))
print('  R_C2 - R_K2 - w8 R_X2 =', r8, ';  value at D=4 (finite-part shift):', r8.subs(D, 4))
print('  gamma: C2 = %s ; -gamma_K2 + 12 gamma_X2 = %s ; +gamma_K2 + 12 gamma_X2 = %s (expansion) / %s (closed K)' % (
    C[2][2], -K[2][2] + 12 * X[2][2], K[2][2] + 12 * X[2][2], gKclosed[2] + 12 * gXclosed[2]))

print('--- d3 ---')
RK3p = (9*D**6 - 150*D**5 + 914*D**4 - 2774*D**3 + 4596*D**2 - 3960*D + 1376) / (2**4*(D-4)*(D-3)*(D-1))
r = sp.factor(sp.together(2 * C[3][0] - (-A[3][0] + RK3p + w8 * X[3][0])))
print('  2 R_C3 - (-R_A3 + R_K3\' + w8 R_X3) =', r)
r1 = sp.factor(sp.together(C[3][0] - (-A[3][0] + RK3p + w8 * X[3][0])))
print('  R_C3 - (-R_A3 + R_K3\' + w8 R_X3)   =', r1)
print('  gamma: C3 = %s ; -gamma_A3 + gamma_K3 + 12*(-17/36) = %s ; with printed -17/9: %s' % (
    C[3][2], -A[3][2] + K[3][2] + 12 * gXclosed[3], -A[3][2] + K[3][2] + 12 * X[3][2]))
cl = assemble(default_inputs('C_like'))['d'][3]
half = (cl[0] / 2, None, cl[2])
LC3 = laurent(P.TARGETS_C_d[3])
Rint = -A[3][0] + RK3p + w8 * X[3][0]
recon = Rint / 2 + (K[3][1] - A[3][1]) + (-A[3][2] + K[3][2] + 12 * gXclosed[3]) * EG
print('  C-like variant (B (155) with +1376, B (162) gamma -17/36):', cl)
print('  reconstruction  R/2 + (c_K - c_A) + gamma_CL * EG  minus printed C3  =', sp.simplify(recon - P.TARGETS_C_d[3]))
print('  printed C3 Laurent:', LC3, ' -> with the factor 1/2 removed (denominator 2^4*5):', laurent(Rint + (K[3][1] - A[3][1]) + cl[2]*EG))

print('--- d4 ---')
P4 = 9*D**4 - 71*D**3 + 256*D**2 - 400*D + 184
P4p = 9*D**4 - 71*D**3 - 256*D**2 - 400*D + 184
Y4 = -(D - 2)**2 * P4p / (8 * (D - 4) * (D - 3) * (D - 1)**2)
r = sp.factor(sp.together(C[4][0] - (-A[4][0] + K[4][0] + Y4)))
print('  R_C4 - (-R_A4 + R_K4 + Y4) =', r)
print('  w8 R_X4 =', sp.factor(w8 * X[4][0]))
print('  poles at D=4:  Y4 -> %s ; w8 R_X4 -> %s ; R_C4 -> %s ; -R_A4 + R_K4 + w8 R_X4 -> %s' % (
    laurent(Y4)[0], laurent(w8 * X[4][0])[0], laurent(C[4][0])[0], laurent(-A[4][0] + K[4][0] + w8 * X[4][0])[0]))
target = C[4][2]
found = []
grid = {'A': [A[4][2], -A[4][2], 0], 'K': [K[4][2], gKclosed[4], -K[4][2], -gKclosed[4]],
        'X': [X[4][2], gXclosed[4]], 'w': [1, 12, 144, sp.Rational(1, 12), 8, -12]}
for a, k, xx, w in itertools.product(grid['A'], grid['K'], grid['X'], grid['w']):
    if sp.simplify(a + k + w * xx - target) == 0:
        found.append((a, k, xx, w))
print('  gamma: C4 = %s ; candidates of the form (+-gA) + (+-gK) + w gX found: %s' % (target, found))
print('  (for reference: -gA + gK + 12 gX = %s (expansions), %s (closed forms))' % (
    -A[4][2] + K[4][2] + 12 * X[4][2], -A[4][2] + gKclosed[4] + 12 * gXclosed[4]))
