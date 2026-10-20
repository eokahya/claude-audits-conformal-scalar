"""check_K2b_poles.py -- K2: GMPW's local divergences (99), (111)-(114) against the audit's residues (T27).

Post-audit comparison, written after the audit at the author's request. GMPW was not used during the audit;
see README.md in this folder and ../README.md for the provenance and the timeline.

Purpose
    (i) Rebuild the local part of GMPW (99) from their component results (41), (43), (46), (60), (81), (98),
        with their stated rule (D-4)A0 -> H^2/(4 pi^2), (D-4)A1 -> H^2/(4 pi^2) (their (100)).
    (ii) Map the poles of GMPW's counterterms (111)-(114) to the audit's T10 basis S1..S6 (exactly in D, via
        the vertex decompositions of check_K2a) and compare with the corrected residues of T27:
        Res(d1..d6) = (-1/3, 23/3, 0, -38/3, -4/3, 50/3) in units K/(D-4), K = H^{D-4}/(4 pi)^{D/2}.
    GMPW = Glavan, Miao, Prokopec, Woodard, PRD 101, 106016 (2020), arXiv:2003.02549 (transcribed from page
    renders; their Eqs. are quoted in the comments).

Structures (GMPW): X0 = d^2 d'^2 [i delta^D/(aa')^{D/2-1}],  X1 = d.d' [i delta^D/(aa')^{D/2-2}],
    X2 = grad.grad' [i delta^D/(aa')^{D/2-2}];  finite local: Ld2 = d^2 i delta^4, Llap = Lap i delta^4,
    L3 = H^2 a^2 i delta^4.  For constant coefficients d.d' delta = -d^2 delta, grad.grad' delta = -Lap delta.

Expected result
    (99) is reproduced: X0 -kappa^2 A1/(4(D-1)(D-3)H^2), X1 -(19/12) kappa^2 A1, X2 kappa^2 (A0 + 3/2 A1),
    finite (kappa^2 H^2/12 pi^2)[139/24 d^2 - 17/4 Lap + 1/2 H^2 a^2].  Pole residues in the T10 basis:
    (-1/3, 23/3, 0, -38/3, -4/3, 50/3) = T27 exactly; d3 has no pole (GMPW: delta = 0 + finite).
    The printed residues of B (first forms) and of the Erratum = C v3 (d2-d4) differ.
    Ends with 'K2b: ALL CHECKS PASSED'.  Runtime ~5 s.
"""
import sympy as sp
from k2common import D, H, decompose, V_J1, V_P2, S_op

ok_all = True


def check(label, cond):
    global ok_all
    print(('  [ok]   ' if cond else '  [FAIL] ') + label)
    ok_all = ok_all and bool(cond)


R = sp.Rational
pi = sp.pi
k2 = sp.Symbol('kappa2', positive=True)          # kappa^2
A0, A1 = sp.symbols('A0 A1')
lim = H**2/(4*pi**2)                               # (100): lim (D-4) A0 = lim (D-4) A1 = H^2/(4 pi^2)

print('K2b. GMPW local divergences versus the audit (T27)')
print()
print('(i) Rebuild the local part of GMPW (99) from (41), (43), (46), (60), (81), (98)')
# coefficient of X1, X2:  cA0(D) A0 + cA1(D) A1 + finite constant (all times kappa^2)
X1 = {'cA0': -D*(D - 1)/4 + (D - 1)/(D - 3),                         # (41) + (60)
      'cA1': -R(3, 4)*(D - 1)/(D - 3) + 6/((D - 1)**2*(D - 3)),       # (60) + (81)
      'fin': H**2/(4*pi**2)}                                           # (60)
X2 = {'cA0': D - (D - 1)/(D - 3),                                      # (41) + (60)
      'cA1': R(1, 2)*(D - 1)/(D - 3),                                  # (60)
      'fin': -5*H**2/(16*pi**2)}                                       # (60)
X0 = -A1/(4*(D - 1)*(D - 3)*H**2)                                      # (81), kept exact in D as in (99)
# finite local terms in units kappa^2 H^2/(12 pi^2): (43) + (46) + (81) + (98)
u12 = H**2/(12*pi**2)
fin_direct = {
    'Ld2': (H**2/(24*pi**2))*R(-17, 6) + (H**2/(32*pi**2))*R(1, 3),
    'Llap': (H**2/(24*pi**2))*R(-11, 3) + (H**2/(32*pi**2))*R(-4, 9),
    'L3': H**2/(4*pi**2) - H**2/(8*pi**2) + (H**2/(24*pi**2))*R(-5, 2) + (H**2/(32*pi**2))*R(2, 3),
}


def pole_and_finite(c):
    p0 = sp.simplify(c['cA0'].subs(D, 4))
    p1 = sp.simplify(c['cA1'].subs(D, 4))
    fin = (sp.diff(c['cA0'], D).subs(D, 4) + sp.diff(c['cA1'], D).subs(D, 4))*lim + c['fin']
    return p0, p1, sp.simplify(fin)


p0_1, p1_1, f1 = pole_and_finite(X1)
p0_2, p1_2, f2 = pole_and_finite(X2)
print('   X1 = d.d\'[..]   : pole %s A0 + %s A1,  finite coefficient %s' % (p0_1, p1_1, sp.nsimplify(f1/u12)))
print('   X2 = grad.grad\'  : pole %s A0 + %s A1,  finite coefficient %s' % (p0_2, p1_2, sp.nsimplify(f2/u12)))
check('(99) X1 pole: 0 A0 - 19/12 A1', p0_1 == 0 and p1_1 == R(-19, 12))
check('(99) X2 pole: A0 + 3/2 A1', p0_2 == 1 and p1_2 == R(3, 2))
fin = {'Ld2': sp.nsimplify((-f1 + fin_direct['Ld2'])/u12),     # X1 finite -> -d^2
       'Llap': sp.nsimplify((-f2 + fin_direct['Llap'])/u12),   # X2 finite -> -Lap
       'L3': sp.nsimplify(fin_direct['L3']/u12)}
print('   finite local part (units kappa^2 H^2/(12 pi^2)): d^2: %s, Lap: %s, H^2 a^2: %s'
      % (fin['Ld2'], fin['Llap'], fin['L3']))
check('(99) finite part 139/24 d^2 - 17/4 Lap + 1/2 H^2 a^2 reproduced',
      fin['Ld2'] == R(139, 24) and fin['Llap'] == R(-17, 4) and fin['L3'] == R(1, 2))
print('   by diagram, H^2 a^2 i delta^4 coefficient (units kappa^2 H^2/(16 pi^2)):')
diag = {'4-point (43)+(46)': (H**2/(4*pi**2) - H**2/(8*pi**2)),
        'kinetic aa (60) + MA (41)': 0,
        'cross ab+ba (81)': (H**2/(24*pi**2))*R(-5, 2),
        'CC-CC bb (98)': (H**2/(32*pi**2))*R(2, 3)}
u16 = H**2/(16*pi**2)
for lab, v in diag.items():
    print('      %-28s %s' % (lab, sp.nsimplify(v/u16)))
print()

print('(ii) Pole residues mapped to the audit basis S1..S6 (exactly in D, then D -> 4)')
# GMPW (111)-(114):  alpha = -k2 A1/(4(D-1)(D-3)H^2), beta = 19 k2 A1/(12 H^2), gamma = (k2/H^2)(A0 + 3/2 A1),
# delta = 0 (+ finite).  The counterterm vertex is -alpha V[J1] - beta V[P2] + gamma S4 - delta S3, so the
# primitive pole part is  +alpha V[J1] + beta V[P2] - gamma S4 + delta S3  (times i), to be compared with
# the audit's  i kappa^2 sum_j d_j S_j.
# units: u = kappa^2 K/(D-4);  A1/H^2 = A0/H^2 = 4 K/(D-4) at the pole
alpha_p = -k2*4/(4*3*1)                    # -kappa^2 A1/(4*3*1*H^2) at D = 4, in units of K/(D-4)
beta_p = R(19, 12)*k2*4
gamma_p = k2*(1 + R(3, 2))*4
delta_p = 0
dJ1 = decompose(V_J1, structures=(1, 2, 3, 4, 5, 6))
dP2 = decompose(V_P2, structures=(1, 2, 3, 4, 5, 6))
res = {}
for j in range(1, 7):
    v = alpha_p*dJ1[j] + beta_p*dP2[j] - (gamma_p if j == 4 else 0) + (delta_p if j == 3 else 0)
    res[j] = sp.nsimplify(sp.simplify(v.subs(D, 4)/k2))
print('   GMPW poles: alpha -> %s, beta -> %s, gamma -> %s, delta -> %s   (units kappa^2 K/(D-4))'
      % (sp.nsimplify(alpha_p/k2), sp.nsimplify(beta_p/k2), sp.nsimplify(gamma_p/k2), delta_p))
t27 = {1: R(-1, 3), 2: R(23, 3), 3: 0, 4: R(-38, 3), 5: R(-4, 3), 6: R(50, 3)}
print('   %-4s %-12s %-12s' % ('d_j', 'GMPW', 'audit T27'))
for j in range(1, 7):
    print('   d%-3d %-12s %-12s' % (j, res[j], t27[j]))
check('GMPW pole residues equal the audit\'s corrected residues (T27) for all six structures',
      all(res[j] == t27[j] for j in range(1, 7)))
check('symmetry relations d5 = 2(D-2) d1, d6 = (D-2)[d2 - (D-2) d1] hold for the GMPW residues (D = 4)',
      res[5] == 4*res[1] and res[6] == 2*(res[2] - 2*res[1]))
check('no pole in the H^4 a^2 structure (GMPW delta = 0 + finite; audit d3 = (0; ...))', res[3] == 0)
print()
print('   For reference, printed residues that are NOT reproduced by GMPW (audit ledger values; docs/12, Tables B and E):')
printed = {'B (167)-(169), first forms': {2: R(-247, 36), 3: R(-211, 9), 4: R(437, 18)},
           'Erratum (2)-(4) = C v3 (36)-(38)': {2: R(-70, 9), 3: R(-563, 80), 4: R(4120, 9)}}
for lab, vals in printed.items():
    agree = all(vals[j] == res[j] for j in vals)
    print('      %-36s d2, d3, d4 = %s, %s, %s   -> %s' % (lab, vals[2], vals[3], vals[4],
                                                           'agree' if agree else 'disagree with GMPW'))
    check('%s differs from GMPW (as the audit found)' % lab, not agree)
print()
print('K2b: ALL CHECKS PASSED' if ok_all else 'K2b: SOME CHECKS FAILED')
