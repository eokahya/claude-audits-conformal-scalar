"""
check_G05_basis.py -- G05 part (a): the counterterm span, derived independently.

Purpose
  Derive, without using T10's code or results, (i) the rescaled-frame vertices of the counterterms,
  (ii) the subspace of x<->x' symmetric local kernels in span{S1..S9}, (iii) the flat-limit condition,
  (iv) the allowed space and the five linear functionals that vanish on it (the 'consistency
  conditions' for pole parts), and (v) what the PRINTED vertex sets of A (94)-(96),(103) and
  B (132)-(134),(136) would declare 'non-permitted'.

Equations used (inputs, printed): A (62) = B (55) [Box]; A (93)/B (131)/C (10) [Delta L1..L3 for phi~];
  A (102)/B (135) [Delta L4, with c4: T10-8]; the definition A (14)/B (13) [vertex = delta^2 S/delta phi~ delta phi~'];
  the de Sitter invariants sqrt(-g)(Box varphi)^2, H^2 sqrt(-g) g^{mu nu} d varphi d varphi, H^4 sqrt(-g) varphi^2
  of A (92) reduced on de Sitter (T10-1), with phi~ = a^{D/2-1} varphi (A (16)).

Method
  Route 1 (exact in D): vertex = P^T P for L = 1/2 (P phi)^2, flat-measure adjoints in the operator algebra
          of g05lib.py, decomposed in S1..S9.
  Route 2 (independent): sympy.calculus.euler.euler_equations in explicit conformal coordinates
          (eta, x1..x_{D-1}) with a = -1/(H eta), at D = 4, 5, 6, applied to phi = f(eta) exp(i k x1);
          compared with Route 1 applied to the same function.
  Symmetry: K(x,x') = O_x delta(x-x') is symmetric iff O = O^T; solved for in span{S1..S9}.
  Flat limit (H -> 0): the H^0 part must be Lorentz invariant, i.e. proportional to d^4 (S1 only).

Expected result
  V[P1] = S1+(D-2)S2+2(D-2)S5; V[P2] = S2+(D-2)S6; V[I1] = S1-(D-2)(D-4)/2 S2+D^2(D-2)^2/16 S3+D(D-2)S4
  +2(D-2)S5-(D-2)^3/2 S6; V[I2] = S2+D(D-2)/4 S3+(D-2)S6; symmetric subspace 6-dim (S5=2(D-2)S1,
  S6=(D-2)(S2-(D-2)S1), S9=D S7); allowed 4-dim = span{V[I1],V[I2],S3,S4} = span{V[P1],V[P2],S3,S4};
  annihilator {Phi5, Phi6, Phi7, Phi8, Phi9}.  Printed A (94), A (95)=B (133) kernels are not symmetric.

Runtime: about 1 min.
"""
import time
import sympy as sp
from sympy.calculus.euler import euler_equations
from g05lib import (D, H, a, Op, mono, BOX, S_NAMES, S_OPS, to_S, from_S, Phi, Phi_sym, fmt, opzero)
import g05lib

t0 = time.time()
print('=' * 100)
print('G05 part (a): counterterm vertices, symmetric kernels, allowed span (exact in D)')
print('=' * 100)

# ------------------------------------------------------------------------------- Route 1: P^T P, exact in D
d2 = Op({(2, 0): -1, (0, 1): 1})                      # flat d^2 = -d0^2 + Lap
aP = mono(a) @ BOX                                    # P for 1/2 a^2 (Box phi~)^2
VERT = {
    'P1 [1/2 a^2 (Box phi~)^2, A(93)]': aP.adjoint() @ aP,
    'P2 [-1/2 H^2 d phi~.d phi~, A(93)]': d2.scale(H**2),
    'P3 [1/2 H^4 a^2 phi~^2, A(93)]': mono(H**4 * a**2),
    'P4 [-1/2 c4 H^2 grad phi~.grad phi~, A(102)]': mono(H**2, 0, 1),
}
PI1 = mono(a**(D / 2)) @ BOX @ mono(a**(1 - D / 2))   # 1/2 a^D (Box varphi)^2 = 1/2 (P phi~)^2
VERT['I1 [1/2 sqrt(-g)(Box varphi)^2]'] = PI1.adjoint() @ PI1
VERT['I2 [-1/2 H^2 sqrt(-g) g dvarphi dvarphi]'] = (mono(a**(1 - D / 2)) @ mono(a**D) @ BOX
                                                     @ mono(a**(1 - D / 2))).scale(H**2)
VERT['I3 [1/2 H^4 sqrt(-g) varphi^2]'] = mono(H**4 * a**D * a**(2 - D))
VERT['N3 [-1/2 H^2 a^{D-2} grad varphi.grad varphi]'] = mono(H**2 * a**(D - 2) * a**(2 - D), 0, 1)

vec = {}
print('\n[1] Vertices delta^2 Delta S/delta phi~ delta phi~\' in the S basis (Route 1, exact in D):')
for nm, op in VERT.items():
    v = to_S(op, nm)
    vec[nm.split()[0]] = v
    nz = {k: fmt(c) for k, c in v.items() if c != 0}
    sym = opzero(op.adjoint() - op)
    print('  %-48s %s   symmetric: %s' % (nm, nz, sym))

expect = {
    'P1': {'S1': 1, 'S2': D - 2, 'S5': 2 * (D - 2)},
    'P2': {'S2': 1, 'S6': D - 2},
    'P3': {'S3': 1}, 'P4': {'S4': 1},
    'I1': {'S1': 1, 'S2': -(D - 2) * (D - 4) / 2, 'S3': D**2 * (D - 2)**2 / 16, 'S4': D * (D - 2),
           'S5': 2 * (D - 2), 'S6': -(D - 2)**3 / 2},
    'I2': {'S2': 1, 'S3': D * (D - 2) / 4, 'S6': D - 2},
    'I3': {'S3': 1}, 'N3': {'S4': 1},
}
ok = True
for k, e in expect.items():
    for nm in S_NAMES:
        if sp.simplify(vec[k][nm] - e.get(nm, 0)) != 0:
            ok = False
            print('   MISMATCH', k, nm, vec[k][nm], e.get(nm, 0))
print('  agreement with the expected exact-D vectors (T10 (2)-(3) values, used here only as a comparison):', ok)

# relations between the invariant images and the printed set
M_P = sp.Matrix([[vec[k][nm] for k in ('P1', 'P2', 'P3', 'P4')] for nm in S_NAMES])
coef = {}
for k in ('I1', 'I2', 'I3', 'N3'):
    sol = sp.symbols('x1:5')
    eqs = [sum(sol[j] * M_P[i, j] for j in range(4)) - vec[k][S_NAMES[i]] for i in range(9)]
    s = sp.solve(eqs, sol, dict=True)
    coef[k] = {('P%d' % (j + 1)): sp.factor(s[0][sol[j]]) for j in range(4)}
    print('  V[%s] = %s' % (k, ' + '.join('(%s) V[%s]' % (c, p) for p, c in coef[k].items() if c != 0)))

# ------------------------------------------------------------------------------- Route 2: euler_equations
print('\n[2] Route 2: sympy euler_equations in explicit coordinates, phi = f(eta) exp(i k x1):')
eta, kk = sp.symbols('eta k', real=True)
f = sp.Function('f')
for Dn in (4, 5, 6):
    xs = sp.symbols('x1:%d' % Dn, real=True)
    X = (eta,) + xs
    phi = sp.Function('phi')(*X)
    aa = -1 / (H * eta)
    lapf = lambda u: sum(sp.diff(u, xi, 2) for xi in xs)
    boxf = lambda u, A: -sp.diff(u, eta, 2) / A**2 - (Dn - 2) * H / A * sp.diff(u, eta) + lapf(u) / A**2
    dd = lambda u, w: -sp.diff(u, eta) * sp.diff(w, eta) + sum(sp.diff(u, xi) * sp.diff(w, xi) for xi in xs)
    vp = aa**(1 - sp.Rational(Dn, 2)) * phi           # varphi
    lags = {
        'P1': sp.Rational(1, 2) * aa**2 * boxf(phi, aa)**2,
        'P2': -sp.Rational(1, 2) * H**2 * dd(phi, phi),
        'P3': sp.Rational(1, 2) * H**4 * aa**2 * phi**2,
        'P4': -sp.Rational(1, 2) * H**2 * sum(sp.diff(phi, xi)**2 for xi in xs),
        'I1': sp.Rational(1, 2) * aa**Dn * boxf(vp, aa)**2,
        'I2': -sp.Rational(1, 2) * H**2 * aa**(Dn - 2) * dd(vp, vp),
        'I3': sp.Rational(1, 2) * H**4 * aa**Dn * vp**2,
        'N3': -sp.Rational(1, 2) * H**2 * aa**(Dn - 2) * sum(sp.diff(vp, xi)**2 for xi in xs),
    }
    g = f(eta) * sp.exp(sp.I * kk * xs[0])
    res_all = []
    for k, Lg in lags.items():
        E = euler_equations(Lg, [phi], X)[0].lhs
        lhs = sp.simplify(E.subs(phi, g).doit() / sp.exp(sp.I * kk * xs[0]))
        op = [v for nm, v in VERT.items() if nm.startswith(k)][0]
        op_n = op.subs(D, Dn).subs(a, aa)
        rhs = op_n.apply(f(eta), eta, -kk**2)
        res_all.append(sp.simplify(sp.expand(lhs - rhs)) == 0)
    print('  D = %d: Route 2 == Route 1 for %s : %s' % (Dn, list(lags.keys()), res_all))

# ------------------------------------------------------------------------------- symmetric subspace
print('\n[3] x <-> x\' symmetric kernels in span{S1..S9} (O = O^T, flat measure):')
Aadj = sp.zeros(9, 9)
for j, nm in enumerate(S_NAMES):
    v = to_S(S_OPS[nm].adjoint(), nm + '^T')
    for i, nm2 in enumerate(S_NAMES):
        Aadj[i, j] = v[nm2]
for j, nm in enumerate(S_NAMES):
    nz = {S_NAMES[i]: fmt(Aadj[i, j]) for i in range(9) if Aadj[i, j] != 0}
    print('  %s^T = %s' % (nm, nz))
Nsym = (Aadj - sp.eye(9)).nullspace()
print('  dim of the symmetric subspace =', len(Nsym))
kk_ = sp.symbols('k1:10')
cvec = sp.Matrix(kk_)
rel = sp.solve(list((Aadj - sp.eye(9)) * cvec), kk_, dict=True)[0]
print('  symmetry relations:', {str(k): fmt(v) for k, v in rel.items()})

# ------------------------------------------------------------------------------- flat limit
print('\n[4] Flat limit (H -> 0, a -> 1): H^0 parts of the S_j')
for nm in S_NAMES:
    h0 = Op({k: sp.expand(v).subs(H, 0) for k, v in S_OPS[nm].items()}).clean()
    if h0:
        print('  %s -> %s' % (nm, dict(h0)))
print('  Lorentz invariance of the flat-space divergence (only (d^2)^2 allowed) => k7 = k8 = 0.')

# ------------------------------------------------------------------------------- allowed space
print('\n[5] Allowed space = symmetric AND flat-Lorentz:')
sym_basis = [sp.Matrix(n) for n in Nsym]
Msym = sp.Matrix.hstack(*sym_basis)
yy = sp.symbols('y1:%d' % (len(sym_basis) + 1))
gen = Msym * sp.Matrix(yy)
cond = sp.solve([gen[6], gen[7]], yy, dict=True)[0]
allowed = gen.subs(cond)
free = sorted(allowed.free_symbols - {D}, key=str)
allowed_basis = [allowed.diff(s) for s in free]
print('  dim =', len(allowed_basis))
M_I = sp.Matrix([[vec[k][nm] for k in ('I1', 'I2', 'I3', 'N3')] for nm in S_NAMES])
rk = lambda M: sp.Matrix(M).rank(simplify=True)
print('  rank[allowed] =', rk(sp.Matrix.hstack(*allowed_basis)),
      '; rank[allowed | V[I1],V[I2],V[I3],V[N3]] =', rk(sp.Matrix.hstack(*allowed_basis, M_I)),
      '; rank[V[I*]] =', rk(M_I),
      '; rank[V[I*] | V[P*]] =', rk(sp.Matrix.hstack(M_I, M_P)))
print('  => span{V[I1],V[I2],V[I3],V[N3]} = span{V[P1],V[P2],S3,S4} = allowed space.')

# annihilator
zz = sp.symbols('z1:10')
eqs = [sum(zz[i] * M_I[i, j] for i in range(9)) for j in range(4)]
ann = sp.solve(eqs, zz, dict=True)[0]
print('  annihilator (linear functionals z.d vanishing on the allowed space): dim =',
      9 - len(ann), '... relations', {str(k): fmt(v) for k, v in ann.items()})
test = [Phi(dict(zip(S_NAMES, list(M_I[:, j])))) for j in range(4)]
print('  Phi5..Phi9 (g05lib) vanish on V[I1],V[I2],V[I3],V[N3]:',
      all(sp.simplify(v) == 0 for t in test for v in t.values()))
Jac = sp.Matrix([[sp.diff(Phi({nm: sp.Symbol('d_' + nm) for nm in S_NAMES})[p], sp.Symbol('d_' + nm))
                  for nm in S_NAMES] for p in ('Phi5', 'Phi6', 'Phi7', 'Phi8', 'Phi9')])
print('  Phi5..Phi9 independent (rank of their coefficient matrix) =', Jac.rank())
print('  Phi5 = d5 - 2(D-2) d1 ; Phi6 = d6 - (D-2) d2 + (D-2)^2 d1 ; Phi7 = d7 ; Phi8 = d8 ; Phi9 = d9')

# ------------------------------------------------------------------------------- printed vertex sets
print('\n[6] Printed vertex sets:')
printed_sets = {
    'A (94)-(96),(103)': {'c1': {'S1': 1}, 'c2': {'S2': 1}, 'c3': {'S3': 1}, 'c4': {'S4': 1}},
    'B (132)-(134),(136)': {'c1': {'S1': 1, 'S2': D - 2, 'S5': 2 * (D - 2)}, 'c2': {'S2': 1}, 'c3': {'S3': 1},
                            'c4': {'S4': 1}},
}
for lab, ps in printed_sets.items():
    print('  ' + lab)
    cols = []
    for c, v in ps.items():
        full = {nm: v.get(nm, 0) for nm in S_NAMES}
        cols.append(sp.Matrix([full[nm] for nm in S_NAMES]))
        op = from_S(full)
        asym = to_S((op.adjoint() - op).clean(), lab + c)
        nz = {k: fmt(x) for k, x in asym.items() if x != 0}
        print('     %s vertex %s : K^T - K = %s' % (c, {k: fmt(x) for k, x in full.items() if x != 0},
                                                  nz if nz else 0))
    Mp = sp.Matrix.hstack(*cols)
    eqs = [sum(zz[i] * Mp[i, j] for i in range(9)) for j in range(4)]
    annp = sp.solve(eqs, zz, dict=True)[0]
    print('     structures this set cannot remove (annihilator relations):',
          {str(k): fmt(v) for k, v in annp.items()})
    print('     rank[printed set | allowed] =', rk(sp.Matrix.hstack(Mp, M_I)), '(4 would mean the same span)')
print('\nruntime %.1f s' % (time.time() - t0))
