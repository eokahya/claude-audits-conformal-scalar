"""check_K2a_counterterms.py -- K2 part (a): the two counterterm Lagrangians, exactly in D.

Post-audit comparison, written after the audit at the author's request. GMPW was not used during the audit;
see README.md in this folder and ../README.md for the provenance and the timeline.

Purpose
    Decide whether the D-dimensional form of the counterterms can be the source of GMPW's local ln(aa') terms.
    GMPW = Glavan, Miao, Prokopec, Woodard, PRD 101, 106016 (2020), arXiv:2003.02549, Eqs. (103), (105)-(110).
    Audit = counterterm Lagrangian of task T10 ((A.93')+(A.102'), invariant basis I1, I2, I3, N3) and the
    printed basis P1..P4 of A (93)/(102) = B (131)/(135) = C (10) used in T23, T25, T27.

Method (all exact in D; test functions f(eta) exp(i k.x), Lap -> -k^2; operator conventions in k2common.py)
    A. GMPW (103): a^{D/2+1} (Box - xi R)(a^{1-D/2} F) = d^2 F, xi R = D(D-2)H^2/4.
    B. Powers of a in the four terms of GMPW (105) on de Sitter (phi = a^{1-D/2} phi~, sqrt(-g) = a^D,
       R = D(D-1)H^2, g^{ij} = a^-2 delta^{ij}): all four are a^0 relative to (106) -> no a^{D-4} anywhere.
    C. Vertices (107)-(110) (flat measure) as operators; V[J1] = d^2 a^-2 d^2 decomposed in the T10 basis.
    D. The audit's vertices V[P1] = a^D Box(a^{2-D} Box .), V[P2] = H^2 d^2, S3, S4 and the invariant images
       V[I1] = a^{D/2+1} Box^2 a^{1-D/2}, V[I2] = H^2 a^{D/2+1} Box a^{1-D/2} (T10 (eq:T10-img)) decomposed
       in the same basis; relation V[J1] = V[P1] - (D-1)(D-2) V[P2] + D(D-2) S4.
    E. Exact-in-D dictionary between GMPW's (alpha, beta, gamma, delta) and the audit's (c1..c4).
    F. Illustration only: what an a^{D-4} factor would look like (the D = 4 rescaling phi = phi~/a used in
       D dimensions). Neither GMPW nor the audit does this.

Expected result
    A, B: exact; C: V[J1] = S1 + 2(D-2) S5 - (D-2)^2 S2 + D(D-2) S4 - (D-1)(D-2)^2 S6 (= T10);
    D: V[P1] = S1 + (D-2) S2 + 2(D-2) S5 (= B (132)), V[P2] = S2 + (D-2) S6, the relation holds exactly;
    E: kappa^2 c1 = -alpha, kappa^2 [c2 + (D-1)(D-2) c1] = -beta, kappa^2 c3 = -delta,
       kappa^2 [c4 - D(D-2) c1] = gamma.  Same four-dimensional space, no a^{D-4}.
    Ends with 'K2a: ALL CHECKS PASSED'.  Runtime ~10 s.
"""
import sympy as sp
from k2common import D, H, k, eta, f, a_of_eta, d0, lap, d2, box, S_op, V_J1, V_P2, decompose

ok_all = True


def check(label, cond):
    global ok_all
    print(('  [ok]   ' if cond else '  [FAIL] ') + label)
    ok_all = ok_all and bool(cond)


a = a_of_eta
F = f(eta)
xiR = D*(D - 2)*H**2/4

print('K2a. Counterterm Lagrangians of GMPW (105) and of the audit, exactly in D')
print()
print('A. GMPW (103): a^{D/2+1} (Box - xi R)(a^{1-D/2} F) = d^2 F, exactly in D')
lhs = a**(D/2 + 1)*(box(a**(1 - D/2)*F) - xiR*a**(1 - D/2)*F)
check('conformal identity (103) holds exactly in D', sp.simplify(sp.expand(lhs - d2(F))) == 0)
print()

print('B. Powers of a in GMPW (105) evaluated on de Sitter (relative to (106))')
# [Box phi - xi R phi] = a^{-D/2-1} d^2 phi~  (part A);  phi = a^{1-D/2} phi~;  sqrt(-g) = a^D
p_bracket = -D/2 - 1
p_phi = 1 - D/2
pw = {
    'alpha: [..]^2 sqrt(-g)              vs (d^2 phi~)^2 / a^2': 2*p_bracket + D - (-2),
    'beta : [..] phi R sqrt(-g)          vs H^2 phi~ d^2 phi~': p_bracket + p_phi + D - 0,
    'gamma: d_i phi d_j phi g^ij R sqrt(-g) vs H^2 (d_i phi~)^2': 2*p_phi - 2 + D - 0,
    'delta: phi^2 R^2 sqrt(-g)            vs H^4 a^2 phi~^2': 2*p_phi + D - 2,
}
for lab, p in pw.items():
    p = sp.simplify(p)
    print('   %-62s extra power of a: %s' % (lab, p))
    check('no a^{D-4}-type factor in the ' + lab.split(':')[0].strip() + ' term', p == 0)
print('   R/(D(D-1)) = H^2 and R^2/(D^2(D-1)^2) = H^4 exactly, so (106) holds exactly in D.')
print()

print('C. Vertices (107)-(110) and the T10 decomposition of V[J1] = d^2 a^-2 d^2 (exact in D)')
dJ1 = decompose(V_J1, structures=(1, 2, 3, 4, 5, 6))
print('   V[J1] =', ' + '.join('(%s) S%d' % (sp.factor(c), j) for j, c in dJ1.items() if c != 0))
t10_J1 = {1: 1, 2: -(D - 2)**2, 3: 0, 4: D*(D - 2), 5: 2*(D - 2), 6: -(D - 1)*(D - 2)**2}
check('V[J1] equals T10: S1 + 2(D-2)S5 - (D-2)^2 S2 + D(D-2)S4 - (D-1)(D-2)^2 S6',
      all(sp.simplify(dJ1[j] - t10_J1[j]) == 0 for j in t10_J1))
dP2 = decompose(V_P2, structures=(1, 2, 3, 4, 5, 6))
check('GMPW (108): -beta H^2 d^2 = -beta V[P2], V[P2] = S2 + (D-2) S6',
      sp.simplify(dP2[2] - 1) == 0 and sp.simplify(dP2[6] - (D - 2)) == 0 and
      all(dP2[j] == 0 for j in (1, 3, 4, 5)))
print('   (109): +gamma H^2 Lap = +gamma S4;  (110): -delta H^4 a^2 = -delta S3   (no factor of a^{D-4})')
print()

print('D. Audit vertices (T10) in the same basis, exactly in D')
VP1 = lambda G: a**D*box(a**(2 - D)*box(G))           # flat-measure vertex of P1 = (1/2) a^2 (Box phi~)^2
VI1 = lambda G: a**(D/2 + 1)*box(box(a**(1 - D/2)*G))  # image of (1/2) sqrt(-g) (Box phi)^2
VI2 = lambda G: H**2*a**(D/2 + 1)*box(a**(1 - D/2)*G)  # image of the H^2 dphi.dphi invariant
dP1 = decompose(VP1, structures=(1, 2, 3, 4, 5, 6))
print('   V[P1] =', ' + '.join('(%s) S%d' % (sp.factor(c), j) for j, c in dP1.items() if c != 0))
check('V[P1] = S1 + (D-2) S2 + 2(D-2) S5  (= B (132), T10 (A.94\'))',
      sp.simplify(dP1[1] - 1) == 0 and sp.simplify(dP1[2] - (D - 2)) == 0 and
      sp.simplify(dP1[5] - 2*(D - 2)) == 0 and all(dP1[j] == 0 for j in (3, 4, 6)))
dI1 = decompose(VI1, structures=(1, 2, 3, 4, 5, 6))
dI2 = decompose(VI2, structures=(1, 2, 3, 4, 5, 6))
t10_I1 = {1: 1, 5: 2*(D - 2), 2: -(D - 2)*(D - 4)/2, 4: D*(D - 2), 6: -(D - 2)**3/2, 3: D**2*(D - 2)**2/16}
check('V[I1] = T10 (eq:T10-img)', all(sp.simplify(dI1[j] - t10_I1[j]) == 0 for j in t10_I1))
check('V[I2] = S2 + (D-2) S6 + D(D-2)/4 S3  (T10 (eq:T10-img1))',
      sp.simplify(dI2[2] - 1) == 0 and sp.simplify(dI2[6] - (D - 2)) == 0 and
      sp.simplify(dI2[3] - D*(D - 2)/4) == 0 and all(dI2[j] == 0 for j in (1, 4, 5)))
rel = {j: sp.simplify(dJ1[j] - (dP1[j] - (D - 1)*(D - 2)*dP2[j] + (D*(D - 2) if j == 4 else 0)))
       for j in range(1, 7)}
check('V[J1] = V[P1] - (D-1)(D-2) V[P2] + D(D-2) S4 exactly in D (P1 = J1 + (D-1)(D-2)P2 - D(D-2)P4 + t.d.)',
      all(v == 0 for v in rel.values()))
# the invariant basis spans the same space as GMPW's basis {V[J1], V[P2], S3, S4}
cJ, cP, c3s, c4s = sp.symbols('cJ cP c3s c4s')
eqs = [sp.simplify(dI1[j] - (cJ*dJ1[j] + cP*dP2[j] + (c3s if j == 3 else 0) + (c4s if j == 4 else 0)))
       for j in range(1, 7)]
sol = sp.solve(eqs, [cJ, cP, c3s, c4s], dict=True)
check('V[I1] lies in span{V[J1], V[P2], S3, S4} with D-dependent constant coefficients', len(sol) == 1)
if sol:
    s = sol[0]
    print('   V[I1] = V[J1] + (%s) V[P2] + (%s) S3 + (%s) S4' % (sp.factor(s[cP]), sp.factor(s[c3s]),
                                                              sp.factor(s[c4s])))
    check('  coefficients are 2 xi R/H^2 and (xi R/H^2)^2 (I1 - J1 = (2xiR/H^2) P2 + (xiR/H^2)^2 P3 + t.d.)',
          sp.simplify(s[cP] - 2*xiR/H**2) == 0 and sp.simplify(s[c3s] - (xiR/H**2)**2) == 0 and
          sp.simplify(s[c4s]) == 0)
print()

print('E. Dictionary GMPW (alpha, beta, gamma, delta) <-> audit printed basis (c1..c4), exactly in D')
al, be, ga, de, kap2 = sp.symbols('alpha beta gamma delta kappa2')
c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')
# vertex of GMPW's Delta S: -alpha V[J1] - beta V[P2] + gamma S4 - delta S3 ; audit: kappa^2 sum c_i V[P_i]
lhsv = {j: -al*dJ1[j] - be*dP2[j] + (ga if j == 4 else 0) - (de if j == 3 else 0) for j in range(1, 7)}
rhsv = {j: kap2*(c1*dP1[j] + c2*dP2[j] + (c3 if j == 3 else 0) + (c4 if j == 4 else 0)) for j in range(1, 7)}
smap = sp.solve([sp.simplify(lhsv[j] - rhsv[j]) for j in range(1, 7)], [c1, c2, c3, c4], dict=True)
check('the two vertex families coincide for a unique (c1..c4) given (alpha..delta)', len(smap) == 1)
if smap:
    m = smap[0]
    for cc in (c1, c2, c3, c4):
        print('   kappa^2 %s = %s' % (cc, sp.factor(kap2*m[cc])))
    check('kappa^2 c1 = -alpha', sp.simplify(kap2*m[c1] + al) == 0)
    check('kappa^2 [c2 + (D-1)(D-2) c1] = -beta', sp.simplify(kap2*(m[c2] + (D - 1)*(D - 2)*m[c1]) + be) == 0)
    check('kappa^2 c3 = -delta  (P3 is untouched by the basis change; c3 and delta are the same bare parameter)',
          sp.simplify(kap2*m[c3] + de) == 0)
    check('kappa^2 [c4 - D(D-2) c1] = gamma', sp.simplify(kap2*(m[c4] - D*(D - 2)*m[c1]) - ga) == 0)
print('   => GMPW (105) and the audit counterterms span the same four-dimensional space of local actions')
print('      for phi~, exactly in D, and neither carries a factor a^{D-4} or (aa\')^{(D-4)/2}.')
print()

print('F. Illustration only: an a^{D-4} would appear if phi = phi~/a (the D = 4 relation) were used in D dims')
phi4 = F/a
X = sp.simplify(sp.expand(a**3*(box(phi4) - xiR*phi4) - d2(F)))   # (Box - xi R)(phi~/a) = a^-3 [d^2 phi~ + X]
check('(Box - xi R)(phi~/a) = a^-3 [d^2 phi~ + X] with X = O(D-4)', sp.simplify(X.subs(D, 4)) == 0)
print('   X =', sp.factor(X))
eps = sp.Symbol('epsilon')
Apos = sp.Symbol('a', positive=True)
pref = sp.powsimp(Apos**D*(Apos**(-3))**2/Apos**-2, force=True)   # power of a carried by the wrong form
print('   wrong form: (1/2) sqrt(-g) [(Box - xi R)(phi~/a)]^2 = (1/2) [%s] a^-2 [d^2 phi~ + X]^2' % pref)
check('the wrong form carries exactly a^{D-4}', sp.simplify(pref - Apos**(D - 4)) == 0)
ser = sp.series((sp.Symbol('A')**eps - 1)/eps, eps, 0, 1).removeO()
print('   a pole r/(D-4) times a^{D-4} leaves r [a^{D-4} - 1]/(D-4) -> r ln a  (series: %s)' % ser)
check('[A^eps - 1]/eps -> ln A', sp.simplify(ser - sp.log(sp.Symbol('A'))) == 0)
print()
print('K2a: ALL CHECKS PASSED' if ok_all else 'K2a: SOME CHECKS FAILED')
