"""check_10_sequential.py -- sequential-pass re-check of T10 with an independent method (1D conformal-time algebra).

Purpose
    Re-derive the T10 results that later tasks use, by a route that shares no code with common.py / derived.py:
    every operator is written in the spatial plane-wave representation (Lap -> -k^2), so it becomes an ordinary
    differential operator in conformal time eta acting on u(eta); a(eta) is an undefined function with
    a' = H a^2 (Paper A after (4)); the flat-measure adjoint is the 1D formal adjoint sum_n (-d0)^n c_n.
    Inputs are the CORRECTED inputs of the sequential pass (identical in value to the printed ones, see
    printed_inputs.LEDGER_STATUS):
      Box = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 Lap  (A (62) = B (55), confirmed by T02),
      phi~ = a^(D/2-1) varphi (A (7), (16)), the rescaled-frame definition of -iM~^2 (A (13)-(14); T01-2c).

Equations checked
    (a) power rule a^-n Box a^n = Box - 2nH a^-1 d0 - n(n+D-1)H^2 (symbolic n, D); conformal identity
        a^s Box a^-s = Box + (D-2)H a^-1 d0 + D(D-2)H^2/4; Box^dagger = a^D Box a^-D.
    (b) literal vertices of the printed Lagrangians A (93), (102) = B (131), (135) = C (10) (c4 restored):
        V[P1] = B (132); V[P2] = H^2 a^2 Box + (D-2) H^3 a d0 (A (95) = B (133) lack the second term); V[P3], V[P4].
    (c) rescaled images a^(D/2+1) Box^n (a^(1-D/2) .), n = 0, 1, 2 (vertices of the invariants written for varphi,
        mapped with the frame map of T01: M~^2 = (aa')^(1-D/2) M^2), and agreement with T09's (116) at n = 1-D/2.
    (d) basis change V[I1] = V[P1] - (D-2)^2/2 V[P2] + D^2(D-2)^2/16 V[P3] + D(D-2) V[P4]; V[I2] = V[P2] + D(D-2)/4 V[P3];
        the printed P1 is not in span{invariant vertices}: its H^2 Lap component is -D(D-2) (so P1 is not dS invariant).
    (e) symmetric (x <-> x') kernels in span(S1..S9): dimension 6, k5 = 2(D-2)k1, k6 = (D-2)(k2-(D-2)k1), k9 = D k7;
        symmetry of each printed and literal vertex; KW07 (I.130) a^D Box^2 is symmetric.
    (f) consequence numbers handed to later tasks, from PRINTED values only (not established here):
        residues of d2 - (D-2) d1 for C (35)-(36) and B (166)-(167), and A's c2-independent combination
        X6 - (D-2) X2 of the finite H^3 a d0 and H^2 a^2 Box coefficients (A (123), (125)).

Method
    SymPy, exact.  a is the function A(eta); after every derivative A' -> H A^2.  Decompositions solve linear
    equations for the coefficients of (u^(n), k^2m, a^p) and are back-substituted into every equation.

Expected result
    All checks print True; the symmetric space has dimension 6 with the stated relations; residues -64/9 (C),
    -245/36 (B, first form of (167) with the pi cot pole) and 331/36 (B, second printed form, which drops that pole);
    A: X6 - 2 X2 = 1/20 with the sign of A's tables, 2/5 with the signs printed in (123).

Runtime: about 10 s.
"""
import time
import sympy as sp

T0 = time.time()
D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
k2 = sp.Symbol('k2', positive=True)            # k^2 (spatial plane wave, Lap -> -k^2)
eta = sp.Symbol('eta', negative=True)
A = sp.Function('A')(eta)                      # scale factor a(eta), a' = H a^2
u = sp.Function('u')(eta)
g = sp.Function('g')(eta)
asym = sp.Symbol('a', positive=True)
U = sp.symbols('U0:7')
s = D/2 - 1


def d0(F):
    return sp.expand(sp.diff(F, eta).subs(sp.Derivative(A, eta), H*A**2))


def dn(F, n):
    for _ in range(n):
        F = d0(F)
    return F


def box(F):                                    # A (62) = B (55), Lap -> -k^2
    return sp.expand(-A**-2*dn(F, 2) - (D - 2)*H/A*d0(F) - A**-2*k2*F)


def to_symbols(E, F):
    E = sp.expand(E)
    rep = {sp.Derivative(F, (eta, n)): U[n] for n in range(6, 1, -1)}
    rep[sp.Derivative(F, eta)] = U[1]
    E = E.xreplace(rep).xreplace({F: U[0]})
    return E


def canon(E, F=u):
    E = to_symbols(E, F).subs(A, asym)
    return sp.expand(sp.powsimp(sp.expand(E), force=True))


def table(E, F=u):
    out = {}
    for term in sp.Add.make_args(canon(E, F)):
        if term == 0:
            continue
        pd = term.as_powers_dict()
        n = [i for i in range(7) if U[i] in pd]
        assert len(n) == 1, term
        ea = sp.simplify(pd.get(asym, 0))
        ek = pd.get(k2, 0)
        c = sp.simplify(term/(asym**ea*k2**ek*U[n[0]]))
        key = (n[0], ek, ea)
        out[key] = out.get(key, 0) + c
    return {k: sp.factor(v) for k, v in out.items() if sp.simplify(v) != 0}


def is_zero(E, F=u):
    return table(E, F) == {}


def adjoint(Ku, G, F=u):
    """1D flat-measure adjoint: K = sum_n c_n d0^n  ->  K^dagger G = sum_n (-d0)^n (c_n G)."""
    E = to_symbols(Ku, F)
    res = 0
    for n in range(7):
        c = E.coeff(U[n])
        if c != 0:
            res += (-1)**n*dn(sp.expand(c*G), n)
    return sp.expand(res)


def structures(F):
    bF = box(F)
    return [A**2*box(bF), H**2*A**2*bF, H**4*A**2*F, -H**2*k2*F, H*A*d0(bF), H**3*A*d0(F),
            -k2*bF, k2**2*F/A**2, -k2*H/A*d0(F)]


NAMES = ['a^2 Box^2', 'H^2 a^2 Box', 'H^4 a^2', 'H^2 Lap', 'H a d0 Box', 'H^3 a d0', 'Lap Box', 'a^-2 Lap^2',
         'H a^-1 d0 Lap']
S_u = structures(u)


def decompose(E, basis=S_u, F=u):
    cs = sp.symbols('q0:%d' % len(basis))
    eqs = list(table(E - sum(c*b for c, b in zip(cs, basis)), F).values())
    sol = sp.solve(eqs, cs, dict=True)
    if not sol:
        return None
    sol = {c: sol[0].get(c, 0) for c in cs}
    sol = {c: sp.sympify(v).subs({cc: 0 for cc in cs}) for c, v in sol.items()}
    if any(sp.simplify(sp.sympify(e).subs(sol)) != 0 for e in eqs):
        return None
    return [sp.factor(sol[c]) for c in cs]


def show(v, names=NAMES):
    return ', '.join('%s: %s' % (n, c) for n, c in zip(names, v) if c != 0) or '0'


def symmetric(Ku):
    """kernel K(x,x') = K_x delta symmetric <=> K^dagger = K (1D, Lap self-adjoint)."""
    return is_zero(adjoint(Ku, g) - Ku.replace(u.func, g.func), g)


print('== (a) operator identities (symbolic D) ==')
n = sp.Symbol('n')
lhs = A**-n*box(A**n*u)
rhs = box(u) - 2*n*H/A*d0(u) - n*(n + D - 1)*H**2*u
print('  power rule a^-n Box a^n = Box - 2nH a^-1 d0 - n(n+D-1)H^2 (symbolic n):', is_zero(lhs - rhs))
O_u = A**s*box(A**-s*u)
print('  a^s Box a^-s = Box + (D-2)H a^-1 d0 + D(D-2)H^2/4:',
      is_zero(O_u - (box(u) + (D - 2)*H/A*d0(u) + D*(D - 2)/4*H**2*u)))
xiR = sp.factor((D - 2)/(4*(D - 1))*D*(D - 1)*H**2)
flat = -dn(u, 2) - k2*u
print('  a^s (Box - xi R) a^-s = a^-2 d^2, xi R =', xiR, ':', is_zero(O_u - xiR*u - flat/A**2))
print('  Box^dagger = a^D Box a^-D:', is_zero(adjoint(box(u), g) - A**D*box(A**-D*g), g))

print('\n== (b) literal vertices of the printed Lagrangians (flat measure) ==')
VP = {'P1': adjoint(box(u), A**2*box(u)),            # 1/2 a^2 (Box pt)^2      -> Box^dagger a^2 Box
      'P2': H**2*(-dn(u, 2) - k2*u),                   # -1/2 H^2 d pt . d pt     -> H^2 d^2
      'P3': H**4*A**2*u,                               # 1/2 H^4 a^2 pt^2
      'P4': -H**2*k2*u}                                # -1/2 H^2 grad pt.grad pt -> H^2 Lap
VPv = {k: decompose(v) for k, v in VP.items()}
for k, v in VPv.items():
    print('  V[%s] = %s   | symmetric kernel: %s' % (k, show(v), symmetric(VP[k])))
B132 = [1, D - 2, 0, 0, 2*(D - 2), 0, 0, 0, 0]
print('  V[P1] == B (132):', [sp.simplify(x - y) for x, y in zip(VPv['P1'], B132)] == [0]*9)
print('  V[P1] == A (94) (a^2 Box^2 only):', VPv['P1'] == [1, 0, 0, 0, 0, 0, 0, 0, 0])
print('  V[P2] == A (95) = B (133) (H^2 a^2 Box only):', VPv['P2'] == [0, 1, 0, 0, 0, 0, 0, 0, 0])
print('  V[P2] - H^2 a^2 Box =', show([x - y for x, y in zip(VPv['P2'], [0, 1, 0, 0, 0, 0, 0, 0, 0])]))
print('  printed A (94) symmetric:', symmetric(S_u[0]), '| printed A (95) = B (133) symmetric:', symmetric(S_u[1]))

print('\n== (c) rescaled images a^(D/2+1) Box^n (a^(1-D/2) .) = vertices of the varphi-invariants for phi~ ==')
img = {}
for m in range(3):
    G = A**-s*u
    for _ in range(m):
        G = box(G)
    img[m] = decompose(sp.expand(A**(s + 2)*G))
    print('  n=%d: %s   | symmetric: %s' % (m, show([sp.factor(H**(4 - 2*m)*x) for x in img[m]]), symmetric(A**(s + 2)*G)))
# T09 (116) at n = 1 - D/2, multiplied by a^(2-n) = a^(D/2+1):
nn = 1 - D/2
T09_116 = [1, -2*nn*(3*nn + D - 1), nn**2*(nn + D - 1)**2, 4*nn*(nn - 1), -4*nn, 4*nn**3, 0, 0, 0]
print('  n=2 image == T09 (116) at n = 1-D/2 (times a^(D/2+1)):',
      all(sp.simplify(x - y) == 0 for x, y in zip(img[2], [sp.expand(c) for c in T09_116])))
# KW07 (I.130): vertex of 1/2 sqrt(-g)(Box varphi)^2 is a^D Box^2 (symmetric); its phi~ image is img[2]
print('  KW07 (I.130) a^D Box^2 symmetric:', symmetric(A**D*box(box(u))))
print('  frame map: a^(-s) [a^D Box^2] a^(-s) == a^(s+2) Box^2 a^(-s) (T01 M~^2 = (aa\')^(-s) M^2):',
      is_zero(A**-s*A**D*box(box(A**-s*u)) - A**(s + 2)*box(box(A**-s*u))))

print('\n== (d) basis change and non-invariance of the printed P1 ==')
VI1 = [x for x in img[2]]
VI2 = [sp.expand(H**2*x) for x in img[1]]
VI3 = [sp.expand(H**4*x) for x in img[0]]
lhs1 = [VPv['P1'][j] - (D - 2)**2/2*VPv['P2'][j] + D**2*(D - 2)**2/16*VPv['P3'][j] + D*(D - 2)*VPv['P4'][j] for j in range(9)]
print('  V[I1] = V[P1] - (D-2)^2/2 V[P2] + D^2(D-2)^2/16 V[P3] + D(D-2) V[P4]:',
      all(sp.simplify(x - y) == 0 for x, y in zip(lhs1, VI1)))
lhs2 = [VPv['P2'][j] + D*(D - 2)/4*VPv['P3'][j] for j in range(9)]
print('  V[I2] = V[P2] + D(D-2)/4 V[P3]:', all(sp.simplify(x - y) == 0 for x, y in zip(lhs2, VI2)))
cP1 = decompose(VP['P1'], basis=[A**(s + 2)*box(box(A**-s*u)), H**2*A**(s + 2)*box(A**-s*u), H**4*A**2*u, -H**2*k2*u])
print('  V[P1] on {V[I1], V[I2], V[I3], H^2 Lap}:', cP1, '-> H^2 Lap component -D(D-2):',
      sp.simplify(cP1[3] + D*(D - 2)) == 0)
c1, c2, c3, c4 = sp.symbols('c1:5')
# sum c_i V[P_i] = y1 V[I1] + y2 V[I2] + y3 V[I3] + y4 V[N3]
ys = sp.symbols('y1:5')
eqs = [c1*VPv['P1'][j] + c2*VPv['P2'][j] + c3*VPv['P3'][j] + c4*VPv['P4'][j]
       - (ys[0]*VI1[j] + ys[1]*VI2[j] + ys[2]*VI3[j] + ys[3]*(1 if j == 3 else 0)) for j in range(9)]
sol = sp.solve(eqs, ys, dict=True)[0]
print('  coefficient map: ' + ', '.join('%s = %s' % (('I1', 'I2', 'I3', 'N3')[i], sp.factor(sol[ys[i]])) for i in range(4)))

print('\n== (e) symmetric kernels in span(S1..S9) ==')
ks = sp.symbols('k1:10')
K = sum(k*Sj for k, Sj in zip(ks, S_u))
eqs = list(table(adjoint(K, g) - K.replace(u.func, g.func), g).values())
solk = sp.solve(eqs, ks, dict=True)[0]
free = [k for k in ks if k not in solk]
print('  dimension:', len(free), ' free:', free)
for k, v in solk.items():
    print('   %s = %s' % (k, sp.factor(v)))
k1_, k2_, k5_, k6_, k7_, k9_ = ks[0], ks[1], ks[4], ks[5], ks[6], ks[8]
rels = [k5_ - 2*(D - 2)*k1_, k6_ - (D - 2)*(k2_ - (D - 2)*k1_), k9_ - D*k7_]
ok = all(sp.simplify(r.subs(solk)) == 0 for r in rels)
print('  k5 = 2(D-2)k1, k6 = (D-2)(k2-(D-2)k1), k9 = D k7 hold on the solution space:', ok)
# converse: the three relations alone imply symmetry (dimension count 9 - 3 = 6 equals the solution dimension)
print('  the three relations are independent and the symmetric space has 9 - 3 = 6 dimensions:', len(free) == 6)
print('  numerical D = 4, 5, 6: dimension',
      [len([k for k in ks if k not in sp.solve([sp.sympify(e).subs(D, Dv) for e in eqs], ks, dict=True)[0]]) for Dv in (4, 5, 6)])

print('\n== (f) consequence numbers from PRINTED values (hand-offs; not established by T10) ==')
gE = sp.Symbol('gamma_E')
Cd1 = -(D - 2)/(2*(D - 4)*(D - 3)*(D - 1)) + gE/6                              # C (35)
Cd2 = ((8*D**8 - 127*D**7 + 782*D**6 - 2465*D**5 + 4386*D**4 - 4536*D**3 + 2848*D**2 - 1016*D + 192)
       /(2**4*(D - 4)*(D - 3)*(D - 1)**3) - sp.Rational(327, 80) - sp.Rational(98, 9)*gE)   # C (36)
resC = sp.residue(sp.together(Cd2 - (D - 2)*Cd1), D, 4)
print('  C (35)-(36): Res_{D=4}[d2 - (D-2) d1] =', resC, '-> required residue of the H^3 a d0 coefficient d6 = 2 x =', 2*resC)
Bd1 = sp.gamma(D/2)/((D - 4)*(D - 3))*(-(D - 2)/(8*(D - 1)**2))                # B (166), first form
Bd2a = sp.gamma(D/2)/((D - 4)*(D - 3))*(D**6 - D**5 + 28*D**4 + 56*D**3 + 60*D**2 + 288*D - 144)/(32*(D - 2)*(D - 1)**3)
Bd2b = sp.gamma(D - 1)/sp.gamma(D/2)*(-2 + (D*(D - 5)/4 - (D - 1)/(D - 3))*sp.pi*sp.cot(sp.pi*D/2))   # B (167) 2nd line
res_first = sp.limit((D - 4)*(Bd2a + Bd2b - (D - 2)*Bd1), D, 4)
Bd2_second = (D**6 - D**5 + 28*D**4 + 56*D**3 + 60*D**2 + 288*D - 144)/(2**6*(D - 4)*(D - 3)*(D - 1)**3)  # (167) 2nd form, pole part
Bd1_second = -(D - 2)**2/(2**4*(D - 4)*(D - 3)*(D - 1)**2)
res_second = sp.limit((D - 4)*(Bd2_second - (D - 2)*Bd1_second), D, 4)
print('  B (166)-(167) first form (incl. pi cot pole): Res[d2 - (D-2) d1] =', res_first, '-> d6 residue', 2*res_first)
print('  B (166)-(167) second printed form (no pi cot pole):  Res[d2 - (D-2) d1] =', res_second, '-> d6 residue', 2*res_second)
X6 = sp.Rational(9, 40)                       # A (123): +(9 i k^2/40)(H^3 a/16 pi^2) d0 delta^4
d2A = sp.Rational(7, 80)                      # A (125), units H^(D-4)/(4 pi)^(D/2) -> 1/16 pi^2 at D = 4
print('  A: c2-independent combination X6 - 2 X2 (units i k^2/16 pi^2):  X2 = +d2 (sign of A\'s tables):', X6 - 2*d2A,
      '| X2 = -d2 (sign printed in A (123)):', X6 + 2*d2A)
print('\nruntime %.1f s' % (time.time() - T0))
