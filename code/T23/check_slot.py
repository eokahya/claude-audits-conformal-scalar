"""check_slot.py -- local content of the exact-D 1/y slot of the corrected Totals under the external operators.

Purpose
    T17 (corrected output (2)) hands over the exact-D 1/y slot of every corrected Total,
        f_X  >  N [ a_X(D) y^(3-D) + b_X(D) (G1/g) y^(1-D/2) ],     N = H^(2D-4) pi^(-D) Gamma(D/2-1)^2,
    whose poles cancel at D = 4 (a(D) ~ 1/(D-4) from the y^(2-D/2) term of A, b(D) ~ pi cot from A_c), and
    notes that Box acting on the propagator power y^(1-D/2) gives delta^D/(D-4) terms.  The question for
    T23 is whether the slot changes the POLES of the d_i.
    Two consistent bookkeepings exist:
      (L) localize first (the paper's: p. 22 keeps the D = 4 1/y terms as nonlocal functions under the
          external operators).  The slot is a uniformly locally integrable family, so X[slot_D] -> X[slot_4]
          as distributions: no local term at all.
      (B) Box first: Box acts pointwise on y^(3-D) (Bop y^(3-D) = 2(D-3)(D-4) y^(2-D) + 2(D-3) y^(3-D), with
          y^(2-D) localized by (145)) and on the propagator power (Box y^(1-D/2) = m H^2 y^(1-D/2) +
          (i/c_F) delta^D/a^D).  Then delta terms arise from BOTH parts.
    This script computes the (B) local content of alpha, beta2, delta (the operators with a Box; gamma, eps,
    zeta give none in either bookkeeping) with the T17 slot coefficients, and checks that
      * the b-part alone has a pole (what T17's remark refers to),
      * the a-part has the opposite pole, so the slot as a whole has NO pole in either bookkeeping;
      * the finite remainder (representation shift (B) - (L)) is of counterterm form.
    A hybrid that keeps only the b-part delta terms (Box on c*F only) would add spurious poles.
Method
    Exact sympy in D; kinlib.reduce_op ((148)) for Box acting on a^n delta; Laurent by series in eps = D-4.
    N K/U = 4/(D-2)^2 and N (i/c_F)/(H^2 U) = 2^(D+3)(D-4)(D-3)/(D-2) (derived in the chapter; re-derived here).
Expected: b-part pole nonzero, a-part pole = -(b-part pole), total pole 0 for every operator and structure;
          finite shift listed.  Runtime: about 30 s.
"""
import sympy as sp
from printed_inputs import D, OPS, K as Ksym, N_TOT, U
from kinlib import reduce_op
import corrected_inputs as CI

H = sp.Symbol('H', positive=True)
eps = sp.Symbol('epsilon')
m = D*(D - 2)/4
cF = H**(D - 2)*sp.gamma(D/2 - 1)*4**(D/2 - 1)/(4*sp.pi)**(D/2)     # F = cF y^(1-D/2)

# ---- normalizations (re-derived): N K/U and N (i/c_F)/(H^2 U)
NK_U = sp.simplify(sp.gammasimp(N_TOT*Ksym/U))
Nb_U = sp.simplify(sp.gammasimp(sp.powsimp(N_TOT*(sp.I/cF)/(H**2*U), force=True)))
print('N K / U                =', NK_U, '  (expected 4/(D-2)^2)')
print('N (i/c_F) / (H^2 U)    =', sp.simplify(Nb_U), '  (expected 2^(D+3)(D-4)(D-3)/(D-2)):',
      sp.simplify(Nb_U - 2**(D + 3)*(D - 4)*(D - 3)/(D - 2)) == 0)
Lam_a = 2*(D - 3)*(D - 4)*16*(D - 2)*NK_U        # local(Box y^(3-D)) = Lam_a H^2 delta/a^D, in units U/N
Lam_b = Nb_U                                     # local(Box y^(1-D/2)) = Lam_b H^2 delta/a^D, in units U/N
mu = {'a': 2*(D - 3), 'b': m}                    # local(Box^2 g) = Lam H^2 [Box + mu H^2] delta/a^D


def add(d, k, v):
    d[k] = d.get(k, 0) + v


def slot_local(Xop, part):
    """Box-first local content of X[y^(3-D)] (part 'a') or X[y^(1-D/2)] (part 'b'), units U/N, structures."""
    Lam = Lam_a if part == 'a' else Lam_b
    out = {}
    for c, p, O, mm in OPS[Xop]:
        n = mm - D
        if O == 'B':          # H^2 Box g -> H^2 * Lam H^2 a^(p+n) delta = Lam H^4 a^2 delta
            for k, v in reduce_op('1', n).items():
                add(out, k, c*Lam*v)
        elif O == 'BB':       # Box^2 g -> Lam [H^2 Box + mu H^4] (a^n delta) with prefactor a^p
            for k, v in reduce_op('B', n).items():
                add(out, k, c*Lam*v)
            for k, v in reduce_op('1', n).items():
                add(out, k, c*Lam*mu[part]*v)
        elif O == 'LB':       # Lap Box g -> Lam H^2 Lap delta
            for k, v in reduce_op('L', n).items():
                add(out, k, c*Lam*v)
        else:
            raise ValueError(O)
    return out


def laurent(expr):
    s = sp.series(expr.subs(D, 4 + eps), eps, 0, 1).removeO()
    s = sp.expand(s)
    return sp.nsimplify(sp.simplify(s.coeff(eps, -1))), sp.nsimplify(sp.simplify(s.coeff(eps, 0)))


GA = sp.gamma(D/2)/((D - 4)*(D - 3))
allok = True
shift = {}
for Xop in ('alpha', 'beta2', 'delta'):
    a, b = CI.SLOT_T17[Xop]
    b = b.subs(CI.P, sp.pi*sp.cot(sp.pi*D/2))
    la = slot_local(Xop, 'a')
    lb = slot_local(Xop, 'b')
    print(f'--- {Xop}: slot a = {sp.factor(a)}, b = {sp.factor(b.subs(sp.pi*sp.cot(sp.pi*D/2), CI.P))}')
    for k in sorted(set(la) | set(lb)):
        ca = sp.simplify(a*la.get(k, 0))                     # units U
        cb = sp.simplify(b*CI.G1_over_g*lb.get(k, 0))         # units U
        # contribution to the d_k bracket: GA * coefficient (units H^{D-4}/(4pi)^{D/2})
        pa, fa = laurent(GA*ca)
        pb, fb = laurent(GA*cb)
        pt, ft = laurent(GA*(ca + cb))
        ok = (pt == 0) and (sp.simplify(pa + pb) == 0)
        allok &= ok
        shift[(Xop, k)] = ft
        print(f'   {k:4s} pole: a-part {pa}, b-part {pb}, total {pt} | finite shift (B)-(L): {ft}   ok: {ok}')

print('--- summed finite shift (B)-(L) per structure, units H^{D-4}/(4pi)^{D/2} (bracket of d_k):')
tot = {}
for (Xop, k), v in shift.items():
    tot[k] = tot.get(k, 0) + v
for k, v in tot.items():
    print(f'   {k:4s} {sp.nsimplify(v)}')
print('   symmetric (row test d6 = (D-2) d2 at D = 4 level, d1 = 0):',
      sp.simplify(tot.get('H3d', 0) - 2*tot.get('HB', 0)) == 0)
print('ALL SLOT POLES CANCEL:', allok)
