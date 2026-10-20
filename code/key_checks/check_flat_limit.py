"""check_flat_limit.py -- key check 3 (Paper B): the flat-space limit of the self-mass and the cross coupling.

Paper B = S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 96, 025001 (2017), arXiv:1704.05880.
Finding S26 (global test G06).

As H -> 0 the de Sitter kernel becomes (aa')^{1-D/2} times the flat one, so flat space is a sharp test of the
normalizations.  In flat space (de Donder gauge, dimensional regularization) the conformal-conformal and
kinetic-kinetic parts vanish (G06), and the whole one-loop kernel is the kinetic-conformal ("cross") part.  Its
prefactor is kappa kappa~:
  - conformal cubic vertex:  -(xi/2) sqrt(-g~) R~ phi~^2 -> -kappa~ phi~^2 R1,  coupling kappa~ = (D-2) kappa/(8(D-1));
  - kinetic cubic vertex:    -(1/2) sqrt(-g~) g~^{mu nu} d phi~ d phi~ -> +(kappa/2) hbar^{mu nu} d phi~ d phi~,
    coupling kappa (part (a)).  Paper B uses kappa~ at this vertex, i.e. kappa~^2 instead of kappa kappa~ (S26).
(b) brute force (both vertex orderings, de Donder propagator):  cross = -4 kappa kappa~ d^2 (dG.dG) at x != x';
(c) at D = 4, x != x':  -4 kappa kappa~ d^2 (dG.dG) = -6144 kappa kappa~/((4pi)^4 Dx^8) = -2 kappa^2/(pi^4 Dx^8);
(d) exactly in D: the pole  -i kappa kappa~ Gamma(D/2-1) mu^{D-4} d^4 delta^D/(4 pi^{D/2} (D-3)(D-4))  and the finite
    nonlocal part  (kappa kappa~/(32 pi^4)) d^6[ln(mu^2 Dx^2)/Dx^2];
(e) Paper B's weight kappa~^2 is kappa~/kappa = (D-2)/(8(D-1)) -> 1/12 of the true one.
(f) POST-AUDIT COMPARISON with D. Glavan, S. P. Miao, T. Prokopec, R. P. Woodard, PRD 101, 106016 (2020), Eq. (101), and
    M. B. Froeb, CQG 35, 035005 (2018), Eqs. (58)-(61).  Neither paper was used in the audit: no agent had them or
    web access; G06 was completed at 07:31, the findings list at 10:17, the paper draft at 15:23, and the author
    supplied the two papers at 16:20 local time on 20 Oct 2026, asking for this comparison.  Their numbers appear only
    in part (f); nothing in the audit was changed by the comparison.  (This short script was written after the audit,
    as a compact re-implementation of the G06 computation for readers.)
Audit code: ../G06/check_G06a_flat.py, ../T18/, ../T25/.   Runtime: about 1 s (sympy).
Each output line states a claim of the audit; PASS means that this script reproduces it.
"""
import itertools
import sympy as sp

kap, D, mu, s = sp.symbols('kappa D mu s', positive=True)   # s = Dx^2 in the radial formulas of part (d)
kt = (D - 2)*kap/(8*(D - 1))                          # kappa~ = xi kappa/2, xi = (D-2)/(4(D-1))
ETA = (-1, 1, 1, 1)
half = sp.Rational(1, 2)
ok_all = True

def report(ok, text):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(('PASS  ' if ok else 'FAIL  ') + text)

# (a) the O(kappa) part of sqrt(-g) g^{mu nu}, g = eta + kappa h, for an explicit symmetric rational h (D = 4)
eta_m = sp.diag(*ETA)
M = sp.Matrix(4, 4, lambda i, j: sp.Rational((3*i + 5*j)*(i + j + 1) % 7 - 3, 1 + (i*j) % 3))
h = M + M.T                                           # a fixed, generic symmetric perturbation h_{mu nu}
g = eta_m + kap*h
first = (sp.sqrt(-g.det())*g.inv()).diff(kap).subs(kap, 0).applyfunc(sp.simplify)
hbar_up = eta_m*h*eta_m - half*(eta_m*h).trace()*eta_m   # hbar^{mu nu} = h^{mu nu} - eta^{mu nu} h/2
report(first == -hbar_up, '(a) sqrt(-g) g^{mu nu} = eta^{mu nu} - kappa hbar^{mu nu} + O(kappa^2): the kinetic vertex '
       'is +(kappa/2) hbar d phi d phi, coupling kappa (not kappa~)')

# (b) brute force at D = 4: cross = 3K + K3 from the two vertices and the flat de Donder propagator.
#     x' = 0, so every function depends on x - x' and d'_mu = -d_mu.
X = sp.symbols('x0:4', real=True)
sq = sum(ETA[i]*X[i]**2 for i in range(4))            # Dx^2
G = 1/(4*sp.pi**2*sq)                                 # scalar propagator i Delta, d^2 G = i delta^4
d = lambda f, m: sp.diff(f, X[m])
e = lambda m, n: ETA[m] if m == n else 0
Pdd = lambda m, n, r, q: e(m, r)*e(q, n) + e(m, q)*e(r, n) - e(m, n)*e(r, q)    # <h h'> / G (2/(D-2) = 1)
Pb2 = lambda m, n, r, q: Pdd(m, n, r, q) - half*e(r, q)*sum(ETA[c]*Pdd(m, n, c, c) for c in range(4))  # <h hbar'>/G
Pb1 = lambda m, n, r, q: Pdd(m, n, r, q) - half*e(m, n)*sum(ETA[c]*Pdd(c, c, r, q) for c in range(4))  # <hbar h'>/G
Pi = lambda f, m, n: d(d(f, m), n) - e(m, n)*sum(ETA[c]*d(d(f, c), c) for c in range(4))   # Pi_{mu nu}(d) f
PiG = {(m, n): Pi(G, m, n) for m, n in itertools.product(range(4), repeat=2)}
# 3K = <i dS_conf/dphi(x) i dS_kin/dphi(x')> = i^2 (-2 kappa~)(-kappa) d'_r[ d'_q G  Pi_{mn}(d) <h^{mn} hbar'^{rq}> ]
k3 = -2*sum(d(d(G, q)*sum(Pb2(m, n, r, q)*PiG[m, n] for m, n in PiG), r) for r in range(4) for q in range(4))
# K3 = the same with the kinetic vertex at x and the conformal vertex at x'
k3m = -2*sum(d(d(G, n)*sum(Pb1(m, n, r, q)*PiG[r, q] for r, q in PiG), m) for m in range(4) for n in range(4))
dGdG = sum(ETA[i]*d(G, i)**2 for i in range(4))
claim = -4*sum(ETA[i]*d(d(dGdG, i), i) for i in range(4))   # -4 d^2 (dG.dG); everything here is per kappa kappa~
pt = dict(zip(X, (half, 1, sp.Rational(2, 3), -sp.Rational(1, 3))))
v3K, vK3, vcl = (sp.simplify(x.subs(pt)) for x in (k3, k3m, claim))
print(f'   at Dx = (1/2, 1, 2/3, -1/3): 3K = {v3K},  K3 = {vK3},  -4 d^2(dG.dG) = {vcl}   (per kappa kappa~)')
report(sp.simplify(v3K + vK3 - vcl) == 0 and sp.simplify(v3K - vK3) == 0,
       '(b) 3K = K3 and 3K + K3 = -4 kappa kappa~ d^2(dG.dG) at x != x\' (brute-force index sums)')

# (c) closed form at D = 4, x != x'
flat = sp.simplify(claim*sq**4)
report(sp.simplify(flat + 24/sp.pi**4) == 0,
       f'(c) -4 kappa kappa~ d^2(dG.dG) = {flat} kappa kappa~/Dx^8 = -6144 kappa kappa~/((4pi)^4 Dx^8)')
report(sp.simplify(flat*kt.subs(D, 4)*kap + 2*kap**2/sp.pi**4) == 0,
       '(c) with kappa kappa~ = kappa^2/12:  cross kernel = -2 kappa^2/(pi^4 Dx^8)')

# (d) dimensional regularization, exact in D.  On functions of s = Dx^2:  d^2 f(s) = 4 s f'' + 2 D f'.
#     Step 1: dG.dG = cD^2 (D-2)^2 s^{1-D}, and s^{1-D} = d^4 s^{3-D}/(4 (D-2)^2 (D-3)(D-4)) (less singular), so
#             -4 kk~ d^2(dG.dG) = -kk~ cD^2 d^6 s^{3-D}/((D-3)(D-4)).
#     Step 2: s^{3-D} = [s^{3-D} - mu^{D-4} s^{1-D/2}] + mu^{D-4} s^{1-D/2}.  The bracket is O(D-4) and gives the
#             finite logarithm; the last term gives the pole through d^2 s^{1-D/2} = (i/cD) delta^D (d^2 G = i delta^D).
rad = lambda f, dim=D: 4*s*sp.diff(f, s, 2) + 2*dim*sp.diff(f, s)
report(sp.simplify(rad(s**-3, 4).subs(s, sq) - sum(ETA[i]*d(d(sq**-3, i), i) for i in range(4))) == 0,
       '(d) the radial formula d^2 f(Dx^2) = 4 s f\'\' + 2D f\' agrees with explicit coordinates (D = 4)')
cD = sp.gamma(D/2 - 1)/(4*sp.pi**(D/2))               # G = cD s^{1-D/2}
report(sp.simplify(4*s*sp.diff(cD*s**(1 - D/2), s)**2 - cD**2*(D - 2)**2*s**(1 - D)) == 0 and
       sp.simplify(rad(rad(s**(3 - D)))/(4*(D - 2)**2*(D - 3)*(D - 4)) - s**(1 - D)) == 0,
       '(d) step 1: dG.dG = cD^2 (D-2)^2 s^{1-D} and s^{1-D} = d^4 s^{3-D}/(4 (D-2)^2 (D-3)(D-4)), exactly in D')
pole = -cD**2/((D - 3)*(D - 4))/cD                    # coefficient of i kappa kappa~ mu^{D-4} d^4 delta^D (step 2)
report(sp.simplify(pole + sp.gamma(D/2 - 1)/(4*sp.pi**(D/2)*(D - 3)*(D - 4))) == 0,
       '(d) pole: -i kappa kappa~ Gamma(D/2-1) mu^{D-4} d^4 delta^D/(4 pi^{D/2} (D-3)(D-4))')
fin_lim = sp.limit((s**(3 - D) - mu**(D - 4)*s**(1 - D/2))/(D - 4), D, 4)   # = -ln(mu^2 s)/(2 s)
fin = -cD.subs(D, 4)**2*(-half)                       # coefficient of d^6[ln(mu^2 s)/s]
d6 = sp.simplify(rad(rad(rad(sp.log(s)/s, 4), 4), 4)*s**4)
report(sp.simplify(sp.expand_log(fin_lim + sp.log(mu**2*s)/(2*s), force=True)) == 0 and
       sp.simplify(fin - 1/(32*sp.pi**4)) == 0 and d6 == -768 and sp.simplify(fin*d6 - flat) == 0,
       '(d) finite part (kappa kappa~/(32 pi^4)) d^6[ln(mu^2 Dx^2)/Dx^2]; d^6[ln Dx^2/Dx^2] = -768/Dx^8 gives (c) back')

# (e) the printed weight kappa~^2
w = sp.simplify(kt**2/(kap*kt))
report(w.subs(D, 4) == sp.Rational(1, 12), f'(e) [S26] Paper B\'s kappa~^2 / kappa kappa~ = {w} -> 1/12: every printed '
       'cross object is 1/12 of its value (with this weight alone the flat kernel would be -kappa^2/(6 pi^4 Dx^8))')
print('      (B\'s printed Table X also doubles its H^0 row 1 (T26-3): with its kappa~^2 header it carries 1/6 of')
print('       the flat kernel, and 24 times it with the weight of B (165), (174) (S38); see ../G06/README.md)')
eps = sp.Symbol('eps')                                # D = 4 + eps
print(f'      true/printed = 8(D-1)/(D-2) = {sp.series((1/w).subs(D, 4 + eps), eps, 0, 2).removeO()} + O(eps^2), '
      'D = 4 + eps: it must be applied before the 1/(D-4) poles are expanded')

# (f) POST-AUDIT comparison: the later papers' numbers are transcribed here only (see the provenance in the docstring)
print('\n(f) POST-AUDIT COMPARISON (made after the audit; neither paper was used in the audit)')
# Glavan et al. Eq. (101): coefficient of i mu^{D-4} d^4 delta^D in the H -> 0 limit of -i M^2
glavan_pole = -kap**2*sp.gamma(D/2)/(16*sp.pi**(D/2)*(D - 1)*(D - 3)*(D - 4))
report(sp.simplify(pole*kap*kt - glavan_pole) == 0, 'Glavan et al. Eq. (101), pole term: equal to ours exactly in D '
       '(their 16 pi^2 read as 16 pi^{D/2}; at D = 4 the two readings differ by a finite local term only)')
report(sp.simplify(fin*kap*kt.subs(D, 4) - kap**2/(384*sp.pi**4)) == 0,
       'Glavan et al. Eq. (101), nonlocal term kappa^2/(384 pi^4) d^6[ln(mu^2 Dx^2)/Dx^2]: equal to ours')
frob59, frob61 = kap**2/(192*sp.pi**2), kap**2/(2304*sp.pi**2)   # counterterm: Froeb's own (59); A-B converted (61)
report(sp.simplify(frob59/frob61 - 1/w.subs(D, 4)) == 0, 'Froeb Eqs. (59) vs (61): the factor 12 in the counterterm is '
       'kappa/kappa~ at D = 4, i.e. the coupling error S26')
print('      Froeb (58) vs (60): 1/12 vs (1/6 + 18) in units kappa^2/(32 pi^4).  The factor 2 (1/6) is the doubled')
print('      row 1 of B Table X (T26-3); the +18 was NOT verified (plausibly the spurious H^0 kernel of B Table VI,')
print('      S24/C56).')
print('ALL CHECKS PASS' if ok_all else 'NOT ALL CHECKS PASS')
