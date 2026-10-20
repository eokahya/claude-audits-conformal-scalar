"""check_K2f_structure.py -- K2 part (b): a covariant, symmetric local difference lies in the counterterm span.

Post-audit comparison, written after the audit at the author's request. GMPW was not used during the audit;
see README.md in this folder and ../README.md for the provenance and the timeline.

Purpose
    GMPW (115) and the audit's (B.174') coincide at x != x' (check_K2d) and are both dilatation covariant
    (check_K2e), symmetric under x <-> x', spatially translation and rotation invariant, and their flat limits are
    Poincare invariant.  Their difference E is local, of order <= 4 in derivatives (both extend a kernel of scaling
    degree 8).  This script classifies all such E, independently of T10's own check:
      1. dilatation covariance (weight lambda^-6) forces E/kappa^2 = sum_{m+2n<=4} C_mn H^{4-m-2n} a^{2-m-2n}
         d_0^m Lap^n delta^4 with constant C_mn (a ln(-eta) dressing violates it);
      2. x <-> x' symmetry (flat-measure adjoint O^dagger = O) leaves a six-dimensional space;
      3. the flat-limit condition (H^0 part proportional to (d^2)^2) leaves four dimensions;
      4. this space equals span{V[P1], V[P2], S3, S4} (audit) = span{V[J1], V[P2], S3, S4} (GMPW (107)-(110)).
    Consequence: E is a finite counterterm combination; in particular it cannot contain ln(aa').

Expected result
    symmetric space dimension 6, after the flat limit 4, equal to both counterterm spans (rank checks).
    Ends with 'K2f: ALL CHECKS PASSED'.  Runtime ~5 s.
"""
import sympy as sp
from k2common import H, k, eta, f, a_of_eta, d2, box, V_J1

ok_all = True


def check(label, cond):
    global ok_all
    print(('  [ok]   ' if cond else '  [FAIL] ') + label)
    ok_all = ok_all and bool(cond)


a = a_of_eta
lam = sp.Symbol('lambda', positive=True)
F = f(eta)
pairs = [(m, n) for n in range(3) for m in range(5) if m + 2*n <= 4]
C = {mn: sp.Symbol('C%d%d' % mn) for mn in pairs}

print('K2f. Covariant symmetric local kernels of weight lambda^-6 (D = 4)')
print()
print('1. Dilatation covariance of the coefficient functions')
p, q = sp.symbols('p q')
c_pow = (-eta)**p
c_log = (-eta)**p*sp.log(-eta)
for m, n in pairs[:1] + pairs[-1:]:
    lhs_pow = sp.simplify(c_pow.subs(eta, lam*eta)*lam**(-m - 2*n - 4)/c_pow)
    print('   c(eta) = (-eta)^p for (m,n) = (%d,%d): c(lambda eta) lambda^{-m-2n-4}/c(eta) = %s' % (m, n, lhs_pow))
sol_p = {mn: sp.solve(sp.Eq(p - mn[0] - 2*mn[1] - 4, -6), p)[0] for mn in pairs}
check('weight -6 fixes c_mn(eta) = C_mn (-eta)^{m+2n-2}, i.e. C_mn H^{4-m-2n} a^{2-m-2n} up to a constant',
      all(sol_p[mn] == mn[0] + 2*mn[1] - 2 for mn in pairs))
shift = sp.simplify(sp.expand_log((c_log.subs(eta, lam*eta)*lam**(-p) - c_log)/(-eta)**p, force=True))
check('a ln(-eta) (i.e. ln a) dressing is not covariant: extra term %s' % shift, sp.simplify(shift - sp.log(lam)) == 0)
print()


def act(Cd, G):
    return sum(Cd[mn]*H**(4 - mn[0] - 2*mn[1])*a**(2 - mn[0] - 2*mn[1])*(-k**2)**mn[1]*sp.diff(G, eta, mn[0])
               for mn in pairs)


def act_adj(Cd, G):
    return sum(Cd[mn]*H**(4 - mn[0] - 2*mn[1])*(-k**2)**mn[1]*(-1)**mn[0]
               * sp.diff(a**(2 - mn[0] - 2*mn[1])*G, eta, mn[0]) for mn in pairs)


def coeff_eqs(expr):
    expr = sp.expand(expr)
    eqs = []
    for j in range(5):
        dj = sp.Derivative(F, (eta, j)) if j else F
        if j:
            cj = expr.coeff(dj)
        else:
            tmp = expr
            for m in range(1, 5):
                tmp = tmp.subs(sp.Derivative(F, (eta, m)), 0)
            cj = tmp.coeff(F)
        for nn in range(3):
            c = sp.expand(cj).coeff(k, 2*nn)
            num = sp.numer(sp.together(sp.expand(c)))
            if num != 0:
                eqs += sp.Poly(sp.expand(num), eta).all_coeffs()
    return [e for e in eqs if e != 0]


print('2. Symmetry under x <-> x\' (flat-measure adjoint)')
eqs_sym = coeff_eqs(act(C, F) - act_adj(C, F))
sol_sym = sp.solve(eqs_sym, list(C.values()), dict=True)[0]
free = sorted({s for v in [sol_sym.get(c, c) for c in C.values()] for s in sp.sympify(v).free_symbols}, key=str)
print('   relations:', {str(kk): sp.factor(v) for kk, v in sol_sym.items()})
print('   free parameters:', free)
check('symmetric covariant kernels form a six-dimensional space (= T10 Step 6)', len(free) == 6)
print()

print('3. Flat limit: the H^0 part a^-2 (C40 d_0^4 + C21 d_0^2 Lap + C02 Lap^2) must be proportional to (d^2)^2')
flat_eqs = [sp.sympify(sol_sym.get(C[(2, 1)], C[(2, 1)])) + 2*sp.sympify(sol_sym.get(C[(4, 0)], C[(4, 0)])),
            sp.sympify(sol_sym.get(C[(0, 2)], C[(0, 2)])) - sp.sympify(sol_sym.get(C[(4, 0)], C[(4, 0)]))]
sol_flat = sp.solve(flat_eqs, free, dict=True)[0]
gen = {c: sp.sympify(sol_sym.get(c, c)).subs(sol_flat) for c in C.values()}
free2 = sorted({s for v in gen.values() for s in sp.sympify(v).free_symbols}, key=str)
print('   free parameters after the flat limit:', free2)
check('four-dimensional space remains', len(free2) == 4)
print()

print('4. Comparison with the counterterm vertices (D = 4)')


def read_C(op):
    """Coefficients C_mn of an operator given as a function G -> op(G) (exact identification)."""
    expr = sp.expand(op(F))
    trial = act(C, F)
    sol = sp.solve(coeff_eqs(trial - expr), list(C.values()), dict=True)
    return sol[0] if sol else None


box4 = lambda G: box(G, 4)
VP1 = lambda G: a**4*box4(a**(-2)*box4(G))          # a^D Box(a^{2-D} Box .) at D = 4
VP2 = lambda G: H**2*d2(G)
S3 = lambda G: H**4*a**2*G
S4 = lambda G: H**2*(-k**2)*G
vecs_audit = [read_C(op) for op in (VP1, VP2, S3, S4)]
vecs_gmpw = [read_C(op) for op in (V_J1, VP2, S3, S4)]
check('all eight vertices are covariant kernels of the form of part 1', all(v is not None for v in vecs_audit + vecs_gmpw))
order = [C[mn] for mn in pairs]
M_audit = sp.Matrix([[v.get(c, 0) for c in order] for v in vecs_audit])
M_gmpw = sp.Matrix([[v.get(c, 0) for c in order] for v in vecs_gmpw])
# basis of the allowed space from part 3
basis = []
for s_ in free2:
    basis.append([sp.diff(gen[c], s_) for c in order])
M_allowed = sp.Matrix(basis)
r_a, r_g, r_al = M_audit.rank(), M_gmpw.rank(), M_allowed.rank()
r_joint = M_audit.col_join(M_allowed).rank()
r_joint2 = M_gmpw.col_join(M_allowed).rank()
print('   ranks: audit vertices %d, GMPW vertices %d, allowed space %d; joint ranks %d, %d'
      % (r_a, r_g, r_al, r_joint, r_joint2))
check('span{V[P1], V[P2], S3, S4} equals the allowed space', r_a == 4 and r_al == 4 and r_joint == 4)
check('span{V[J1], V[P2], S3, S4} (GMPW (107)-(110)) equals the allowed space', r_g == 4 and r_joint2 == 4)
print()
print('=> E = (GMPW (115)) - (audit (B.174\')) is a finite combination of the four counterterm vertices.')
print('   The local ln(aa\') terms of (115) are therefore not a physical difference between the two results.')
print()
print('K2f: ALL CHECKS PASSED' if ok_all else 'K2f: SOME CHECKS FAILED')
