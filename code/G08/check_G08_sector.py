"""
check_G08_sector.py -- G08 part (b): the complete ln(aa') sector, computed directly, exact in D.

Purpose
  Replace i Delta_A -> k ln(aa') (B and C parts -> 0) in every one-loop diagram of the
  rescaled-frame self-mass (definition A (13) = B (13); vertices B (14), (15)):
    conformal 4-point (A (59)), CC-CC 3-point (A (26)/(60)), kinetic 4-point (B (17)/(57)),
    kinetic 3-point (B (22)/(62), log part (68)-(72)), cross 3-point both orderings
    (B (28)/(104), log part (109)-(112)).
  Method: g08lib (A-B decomposition of the ln correlator; mixed representation (eta,eta';p);
  canonical form = normal part with <= 1 time derivative on G + left-convention delta terms).
  The graviton function u(eta) is kept GENERAL (u = ln a only at the end).
Checks
  (b1) diagram by diagram, exact in D, general u;
  (b2) factorization: the vertex carrying the constant tensor A collapses on the propagator,
       V1[A] G = (i kappa/2) tr A delta - kappa A_ij d_i d_j G, so each half of the 3-point
       kernel is (time-dependent vertex at one end) o (flat structure at the other end);
       x <-> x' symmetry of the canonical kernel;
  (b3) comparison with the ledger (corrected) pieces, exact in D: T13 (4) ln part, T03 (2) ln
       share, T14 (8) = T15 (1), T19 (1) = T18 (5) log share, T02-4 (CC-CC = 0);
  (b4) totals: local part in the symmetric ln(aa') convention and in the B (152) basis;
       nonlocal part; D = 4; comparison with the MMC pattern (prior D10).
Expected: all comparisons 0; total local = -(D-4)(D+1)/(4(D-3)) i kappa^2 k {(D-1) L d^2 + H^2 a^2
  - 4 L Lap} delta^D -> 0; total nonlocal at D=4 = kappa^2 k Lap {2H(a-a') d0 + (2/3) H^2 (a^2+a'^2)} G.
Runtime: ~3 min.
"""
import sympy as sp
from g08lib import (eta, etap, H, p, kap, D, I, u, XI, xi, four_point, three_point, canonical,
                    kcontract, split_by_xi, kclean, kdiff, is_zero, kdS, ksum, kmul, d_eta,
                    vertex_coefficients, apply_op, tA, pA, contract)

lx, lxp = sp.symbols('lx lxp')
CA = (D - 1) / (D - 3)
a = -1 / (H * eta)


def show(K, title, scale=kap**2):
    print(f"  {title}")
    if not K:
        print("      0")
    for key, c in sorted(K.items()):
        c = sp.factor(sp.simplify(c / scale))
        if c != 0:
            obj = {'G': 'd_eta^%d G~', 'L': 'd_eta^%d delta'}[key[0]] % key[1]
            print(f"      [{obj}]  {c}")


# ------------------------------------------------------------------ (b1)
print("=" * 100)
print("(b1) ln(aa') sector, diagram by diagram (per unit kappa^2 k; general u(eta); p^2 <-> -Lap)")
print("=" * 100)
K4 = split_by_xi(kcontract(canonical(four_point(XI))))
K3 = split_by_xi(kcontract(canonical(three_point(XI))))
diag = {
    'kinetic 4-point (B (17))': K4[0],
    'conformal 4-point (A (21)/(59))': K4[1],
    'kinetic-kinetic 3-point (B (22))': K3[0],
    'cross 3-point, both orderings (B (28))': K3[1],
    'CC-CC 3-point (A (26))': K3[2],
}
for name, K in diag.items():
    show(kclean(K), name)
print("  CC-CC 3-point identically zero:", is_zero(K3[2]), " (T02-4: every i Delta_A term of A (60) carries"
      " Lap or d^2 d'^2)")
print("  4-point CC part (xi^2) zero:", is_zero(K4[2]))

# ------------------------------------------------------------------ (b2)
print("\n" + "=" * 100)
print("(b2) factorization and symmetry")
print("=" * 100)
tB_, pB_ = sp.Symbol('tB'), sp.Symbol('pB')
f1, c1 = vertex_coefficients(eta, 1)
f1p, c1p = vertex_coefficients(etap, 1)
onlyA = {tB_: 0, pB_: 0}
onlyB = {tA: 0, pA: 0}
KAxp = canonical(apply_op({('G', 0): sp.Integer(1)}, f1p.subs(onlyA), c1p.subs(onlyA), 'xp'))
KAx = canonical(apply_op({('G', 0): sp.Integer(1)}, f1.subs(onlyA), c1.subs(onlyA), 'x'))
print("  V1[A]_{x'} G~ =", {k: sp.factor(v) for k, v in KAxp.items()}, "; V1[A]_x G~ =",
      {k: sp.factor(v) for k, v in KAx.items()})
print("    i.e. V1[A] G = (i kappa/2) trA delta^D - kappa A_ij d_i d_j G  (pAp <-> -A_ij d_i d_j):"
      " the constant-tensor vertex collapses on the propagator")
half_x = canonical(kmul(apply_op(KAxp, f1.subs(onlyB), c1.subs(onlyB), 'x'), -1))     # B (ln a) at x
half_xp = canonical(kmul(apply_op(KAx, f1p.subs(onlyB), c1p.subs(onlyB), 'xp'), -1))  # B (ln a') at x'
full3 = kcontract(canonical(three_point()))
halves = kcontract(ksum(half_x, half_xp))
print("  3-point = -V1[B ln a]_x o (V1[A]_x' G) - V1[B ln a']_x' o (V1[A]_x G):", is_zero(kdiff(full3, halves)))
# x <-> x' symmetry: normal part c0 symmetric, c1 antisymmetric (d_eta G~ is odd); local part self-adjoint
c0 = full3.get(('G', 0), 0)
c1_ = full3.get(('G', 1), 0)
sw = lambda e: e.subs({eta: sp.Symbol('_t'), etap: eta}).subs(sp.Symbol('_t'), etap)
print("  normal part: c0 symmetric:", sp.simplify(c0 - sw(c0)) == 0, "; c1 antisymmetric:",
      sp.simplify(c1_ + sw(c1_)) == 0)
Kloc = {k: v for k, v in ksum(kcontract(canonical(four_point())), full3).items() if k[0] == 'L'}
# self-adjointness of f0 + f1 d + f2 d^2: requires f1 = f2'
f0, f1l, f2 = (Kloc.get(('L', m), 0) for m in range(3))
print("  local part self-adjoint (f1 = f2'):", sp.simplify(f1l - sp.diff(f2, eta)) == 0)

# ------------------------------------------------------------------ helpers for the ledger forms
def op_kernel(coeffs, base):
    """Kernel of sum_m coeffs[m](eta) d_eta^m acting on 'base' (a left-form local kernel)."""
    out = {}
    Kc = dict(base)
    for m in range(max(coeffs) + 1):
        if m in coeffs:
            out = ksum(out, kmul(Kc, coeffs[m]))
        Kc = d_eta(Kc)
    return out


# structures per unit (delta-terms), Lap -> -p^2, Ha = -1/eta in dS
S = {
    's2': {2: -1, 1: -(D - 2) * H * a, 0: -p**2},     # a^2 Box = -d0^2 - (D-2) H a d0 + Lap
    's6': {1: H * a},                                 # H a d0
    's3': {0: H**2 * a**2},                           # H^2 a^2
    's4': {0: -p**2},                                 # Lap
}
S['dd'] = {2: -1, 0: -p**2}                           # d^2 = -d0^2 + Lap = s2 + (D-2) s6


def plain(name):
    return canonical(op_kernel(S[name], {('d', 0): sp.Integer(1)}))


def Lsym(name):
    """[ln(aa') s]_sym delta: acting on g gives l s g + s(l g), l = ln a (u in general)."""
    K1 = kmul(op_kernel(S[name], {('d', 0): sp.Integer(1)}), u(eta))
    K2 = op_kernel(S[name], {('d', 0): u(eta)})
    return canonical(ksum(K1, K2))


def local_of(K):
    return {k: v for k, v in K.items() if k[0] == 'L'}


def normal_of(K):
    return {k: v for k, v in K.items() if k[0] == 'G'}


def lin(*pairs):
    out = {}
    for c, K in pairs:
        out = ksum(out, kmul(K, c))
    return out


def eq_dS(K1, K2):
    return is_zero(kdS(kdiff(K1, K2)))


# ------------------------------------------------------------------ (b3)
print("\n" + "=" * 100)
print("(b3) comparison with the ledger (corrected) pieces, exact in D, after u -> ln a")
print("=" * 100)
k4K = {k: v / kap**2 for k, v in diag['kinetic 4-point (B (17))'].items()}
k4C = {k: v / kap**2 for k, v in diag['conformal 4-point (A (21)/(59))'].items()}
k3K = {k: v / kap**2 for k, v in diag['kinetic-kinetic 3-point (B (22))'].items()}
k3X = {k: v / kap**2 for k, v in diag['cross 3-point, both orderings (B (28))'].items()}

# T13 (4), ln part:  i kappa^2 k {-D(D-1)/4 L d^2 + D L Lap - D(D-1)/4 H^2 a^2} delta  (symmetric convention)
T13 = lin((-I * D * (D - 1) / 4, Lsym('dd')), (I * D, Lsym('s4')), (-I * D * (D - 1) / 4, plain('s3')))
print("  kinetic 4-point  == T13 (4) ln part                      :", eq_dS(k4K, T13))
# T03 (2): the k ln(aa') share of the conformal 4-point is +4 i kappa^2 H^4 a^2/(16 pi^2) at D=4,
#          i.e. +2 i kappa^2 k H^2 a^2 (k = H^2/8pi^2); exact D derived here: D(D-2)/4
cf = sp.factor(sp.simplify(kdS(k4C)[('L', 0)] / (I * H**2 * a**2)))
print("  conformal 4-point = i kappa^2 k c H^2 a^2 delta, c =", cf, "; D=4:", cf.subs(D, 4),
      " (T03 (2): +4 in i kappa^2 H^4 a^2/16pi^2 = 2 per i kappa^2 k H^2 a^2) ->", cf.subs(D, 4) == 2)
# total conformal 4-point of T03 (2): -D(D^2-9D+16)/16 (units i kappa^2 k H^2 a^2); dS-invariant share:
tot03 = -D * (D**2 - 9 * D + 16) / 16
print("     T03 total", sp.factor(tot03), "-> dS-invariant share", sp.factor(tot03 - cf), "; D=4:",
      (tot03 - cf).subs(D, 4), "(T03: -2 in 16pi^2 units = -1 here)")
# T15 (1) local + T14 (8) nonlocal
T15loc = lin((I * CA, Lsym('s2')), (I * CA * (D - 2), Lsym('s6')), (-4 * I / (D - 3), Lsym('s4')),
             (I * CA, plain('s3')))
T15non = {('G', 0): (CA - 3) * (u(eta) + u(etap)) * p**4,
          ('G', 1): (CA - 1) * (sp.diff(u(eta), eta) - sp.diff(u(etap), etap)) * (-p**2)}
print("  kinetic 3-point, local     == T15 (1) local               :", eq_dS(local_of(k3K), T15loc))
print("  kinetic 3-point, nonlocal  == T14 (8) = T15 (1) nonlocal  :", eq_dS(normal_of(k3K), T15non))
# T19 (1) (kappa^2 units): nonlocal (D-2)/((D-1)(D-3)) H^2 (a^2+a'^2) Lap G ; local -i (D-2)/(D-3) H^2 a^2
T19non = {('G', 0): (D - 2) / ((D - 1) * (D - 3)) * (sp.diff(u(eta), eta, 2) + sp.diff(u(etap), etap, 2)) * (-p**2)}
T19loc = lin((-I * (D - 2) / (D - 3), plain('s3')))
print("  cross 3-point, nonlocal    == T19 (1)                     :", eq_dS(normal_of(k3X), T19non))
print("  cross 3-point, local       == T19-3 = T18 (5) log share   :", eq_dS(local_of(k3X), T19loc))
print("     (in units kappa kappa~: multiply by 8(D-1)/(D-2); local -8i(D-1)/(D-3) k H^2 a^2, nonlocal"
      " 8/(D-3) k H^2 (a^2+a'^2) Lap G)")

# ------------------------------------------------------------------ (b4)
print("\n" + "=" * 100)
print("(b4) totals")
print("=" * 100)
tot = ksum(k4K, k4C, k3K, k3X)
locs = local_of(tot)
basis = ['s2', 's6', 's3', 's4']
al = sp.symbols('al2 al6 al3 al4')
be = sp.symbols('be2 be6 be3 be4')


def decompose(Kl):
    """Kl = sum alpha_j [L s_j]_sym + beta_j s_j (all per unit i kappa^2 k). Unique; returns dicts."""
    ans = lin(*[(I * al[j], Lsym(basis[j])) for j in range(4)], *[(I * be[j], plain(basis[j])) for j in range(4)])
    diff = kdS(kdiff(ans, Kl))
    eqs = []
    for c in diff.values():
        c = sp.expand(sp.simplify(c) * eta**4)
        eqs += sp.Poly(c, lx, p, eta, sp.log(-1 / (H * eta)), H).coeffs()
    sol = sp.solve(eqs, list(al) + list(be), dict=True)
    assert len(sol) == 1
    s = sol[0]
    return ({b: sp.factor(s[al[j]]) for j, b in enumerate(basis)},
            {b: sp.factor(s[be[j]]) for j, b in enumerate(basis)})


names = {'s2': 'L H^2a^2Box', 's6': 'L H^3a d0', 's3': 'L H^4a^2', 's4': 'L H^2 Lap'}
rows = [('kinetic 4-point', local_of(k4K)), ('conformal 4-point', local_of(k4C)),
        ('kinetic 3-point', local_of(k3K)), ('cross 3-point', local_of(k3X)), ('TOTAL', locs)]
print("  local parts, symmetric ln(aa') convention, exact in D:  -iM^2 >= i kappa^2 (k/H^2) delta^D x")
print("    { sum_j alpha_j ln(aa') S_j + beta_j S_j },  S2 = H^2a^2Box, S6 = H^3a d0, S3 = H^4a^2, S4 = H^2Lap")
res_tot = None
for name, Kl in rows:
    A_, B_ = decompose(Kl)
    print(f"   {name:18s} alpha: (S2,S6,S3,S4) = ({A_['s2']}, {A_['s6']}, {A_['s3']}, {A_['s4']})")
    print(f"   {'':18s} beta : (S2,S6,S3,S4) = ({B_['s2']}, {B_['s6']}, {B_['s3']}, {B_['s4']})")
    print(f"   {'':18s} D=4, units i kappa^2/(4pi)^2 (x2): alpha = "
          f"{[2 * A_[b].subs(D, 4) for b in basis]}, beta = {[2 * B_[b].subs(D, 4) for b in basis]}")
    if name == 'TOTAL':
        res_tot = (A_, B_)
A_, B_ = res_tot
pref = -(D - 4) * (D + 1) / (4 * (D - 3))
pred_a = {'s2': pref * (D - 1), 's6': pref * (D - 1) * (D - 2), 's3': 0, 's4': -4 * pref}
pred_b = {'s2': 0, 's6': 0, 's3': pref, 's4': 0}
ok = all(sp.simplify(A_[b] - pred_a[b]) == 0 and sp.simplify(B_[b] - pred_b[b]) == 0 for b in basis)
print("  TOTAL local == -(D-4)(D+1)/(4(D-3)) i kappa^2 k {(D-1) L d^2 + H^2 a^2 - 4 L Lap} delta^D :", ok)
print("     -> 0 at D = 4 (no pole multiplies it: the ln sector is finite)")
# split of the total cancellation
A1, B1 = decompose(ksum(local_of(k4K), local_of(k3K)))
A2, B2 = decompose(ksum(local_of(k4C), local_of(k3X)))
print("  kinetic (4pt+3pt) local: alpha =", [sp.factor(A1[b]) for b in basis], " beta_S3 =", sp.factor(B1['s3']))
print("  conformal 4pt + cross local: beta_S3 =", sp.factor(B2['s3']),
      "= (D-2)(D-4)(D+1)/(4(D-3)) ->", sp.simplify(B2['s3'] - (D - 2) * (D - 4) * (D + 1) / (4 * (D - 3))) == 0)
print("     i.e. at D=4 the conformal 4-point ln share (+2 = +4 in 16pi^2 units, T03) cancels the cross"
      " local log term (-2 = -4, T19-3).")
print("  prior D10 (KW07, MMC): kinetic local remainder proportional to (D-4)(D+1)/(4(D-3)); here kinetic"
      " part = -(D-4)(D+1)/(4(D-3)) x {(D-1)[L d^2 + H^2a^2] - 4 L Lap}:",
      all(sp.simplify(A1[b] - {'s2': pref * (D - 1), 's6': pref * (D - 1) * (D - 2), 's3': 0, 's4': -4 * pref}[b]) == 0
          for b in basis) and sp.simplify(B1['s3'] - pref * (D - 1)) == 0)

non = normal_of(tot)
show(kclean(non), "TOTAL nonlocal (general u; per unit k):", scale=1)
nonD4 = {k: sp.factor(sp.simplify(kdS(non)[k].subs(D, 4))) for k in non}
print("  TOTAL nonlocal at D=4 after u -> ln a:", nonD4)
pred4 = {('G', 0): sp.Rational(2, 3) * H**2 * (a**2 + (-1 / (H * etap))**2) * (-p**2),
         ('G', 1): 2 * H * (a - (-1 / (H * etap))) * (-p**2)}
print("  == kappa^2 k Lap{ 2H(a-a') d0 + (2/3) H^2 (a^2+a'^2) } G  :",
      all(sp.simplify(nonD4.get(k, 0) - pred4.get(k, 0)) == 0 for k in set(nonD4) | set(pred4)))
print("  coefficient of ln(aa') in the nonlocal part: -2(D-4)/(D-3) Lap^2 G (kinetic only) -> 0 at D=4")
print("  => at D = 4 the complete ln sector carries no ln(aa') factor at all, local or nonlocal;")
print("     what survives is nonlocal and ln-free: kappa^2 k Lap{2H(a-a') d0 + (2/3)H^2(a^2+a'^2)} G,")
print("     of which 2H(a-a')d0 Lap G is kinetic (Table I' = 4/x, -8 ln x rows) and (2/3)H^2(a^2+a'^2)Lap G")
print("     is cross (Table II' = 16/x per kappa kappa~ = 4/(3x) per kappa^2).")
