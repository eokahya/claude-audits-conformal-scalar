"""
check_G05_kinetic.py -- G05 part (b): the kinetic-sector local terms, re-derived independently.

Purpose
  The only sector in which the A-type graviton propagator enters UNDIFFERENTIATED is the kinetic one
  (vertices h^{mu nu} d phi~ d phi~), so it is the only possible source of local ln(aa') terms and of the
  pi cot(pi D/2) poles of the coincident propagator.  This script re-derives, from the printed vertex and
  propagator data and with code written for G05:
    (b1) the coincident contractions <Q^{mu nu}> and the kinetic 4-point kernel (B (17)/(53)/(57));
    (b2) the local parts of the 3-point kinetic terms 1-9 of B (62) with constant coincident parts
         (B organization = inner delta only, B (64)-(67); and the canonical split);
    (b3) the local part of the logarithm terms 1-4 of B (62) with i Delta_A -> k ln(aa') (B (69)-(72));
    (b4) a Ward identity: a constant graviton field <h h> = c T^I is a constant metric, and the full one-loop
         kinetic response to it (4-point + 3-point, local + nonlocal) follows from expanding 1/(sqrt(-g) g^{mu nu}
         p p) to second order.  For T^A it is proportional to (D-4) exactly in D;
    (b5) the total local ln(aa') content of the kinetic sector, printed vs re-derived, at D = 4.
  Comparison targets (ledger): T13 (B.57'), T14 (3) and (7), T15 (1)/(5).  Printed: B (52), (57), (64)-(67), (72).

Inputs (printed): B (14) [Q^{mu nu} = 1/8 eta h^2 - 1/4 eta h.h - 1/2 h h^{mu nu} + h^{mu rho} h_rho^nu, the kappa^2
  coefficient in L_K = -1/2 d phi d phi sqrt(-g~) g~^{mu nu}]; B (13) [definition]; B (42)-(44) [T^A, T^B, T^C];
  B (45) [i Delta_A = A(y) + k ln(aa')]; B (49)-(51) [coincidence limits]; B (55) [Box]; B (60)/(62)/(63) [nine terms].
  Dimensional-regularization rule: y-dependent powers times delta^D vanish (as in B, KW07).

Method
  (b1) explicit components at D = 4..11, rational reconstruction in D, check at D = 12, 13; kernel
       i kappa^2 d_mu[<Q^{mu nu}> d_nu delta^D] = i kappa^2 [d0(Q_u d0) + Q_e Lap] (as an operator on test functions).
  (b2), (b3) bilocal calculus of g05lib (outer derivatives act on everything at their point, d' = -d on G(x-x'),
       canonical reduction d0^2 G = Lap G - i delta^D, Taylor rule for c(eta,eta') d0^m delta).
  (b4) momentum space, constant h: Sigma = <Q> p p - <V1^2>/p^2, V1 = (-h^{mu nu} + 1/2 eta^{mu nu} h) p_mu p_nu.

Expected result
  (b1) = T13 (B.57'), exact in D; printed (57) differs.  (b2) inner delta = T14 (3); canonical = T14 (7).
  (b3) = T15 (1).  (b4) Sigma_A = c (D-4)/(D-3) [(D+1)|p|^2 - (D-1)(D+1) p^2/4 - 2|p|^4/p^2] and its local part equals
  (b1)+(b2) for the A constant.  (b5) total local ln(aa') = -(D-4)(D+1)/(4(D-3)) i kappa^2 k {(D-1) ln(aa') d^2 -
  4 ln(aa') Lap} + ... = 0 at D = 4; printed (57)+(72) = (11/4, 11/2, -6, -3/2) i kappa^2 k' (i.e. i kappa^2/(8 pi^2)).

Runtime: about 1-2 min.
"""
import time
import itertools
import sympy as sp
from g05lib import (D, H, a, la, ap, lap, Pc, Op, mono, BOX, S_NAMES, to_S, to_S_log, sym_ln, Bi, G_term,
                    delta_term, CA, CC, fmt, laurent, opeq, opzero)

t0 = time.time()
k = sp.Symbol('k')            # k = H^(D-2) Gamma(D-1)/((4 pi)^(D/2) Gamma(D/2))
print('=' * 100)
print('G05 part (b): kinetic-sector local terms (4-point, 3-point constant parts, 3-point logarithms)')
print('=' * 100)


# ------------------------------------------------------------------------------- tensors B (42)-(44)
def tensors(Dn):
    eta = [[0] * Dn for _ in range(Dn)]
    etab = [[0] * Dn for _ in range(Dn)]
    for i in range(Dn):
        eta[i][i] = -1 if i == 0 else 1
        etab[i][i] = 0 if i == 0 else 1
    d0 = [1 if i == 0 else 0 for i in range(Dn)]
    R = range(Dn)
    TA, TB, TC = {}, {}, {}
    for m, n, r, s in itertools.product(R, R, R, R):
        TA[m, n, r, s] = (etab[m][r] * etab[n][s] + etab[m][s] * etab[n][r]
                          - sp.Rational(2, Dn - 3) * etab[m][n] * etab[r][s])
        TB[m, n, r, s] = -(d0[m] * d0[s] * etab[n][r] + d0[m] * d0[r] * etab[n][s]
                           + d0[n] * d0[s] * etab[m][r] + d0[n] * d0[r] * etab[m][s])
        TC[m, n, r, s] = (sp.Rational(2, (Dn - 3) * (Dn - 2))
                          * ((Dn - 3) * d0[m] * d0[n] + etab[m][n]) * ((Dn - 3) * d0[r] * d0[s] + etab[r][s]))
    return eta, {'A': TA, 'B': TB, 'C': TC}


def Q_contractions(Dn):
    """<Q^{mu nu}> per unit i Delta_I, for I = A, B, C; returns {I: (Q_u = Q^00, Q_e = Q^11)} and checks isotropy."""
    eta, T = tensors(Dn)
    R = range(Dn)
    out = {}
    for I, TI in T.items():
        h2 = sum(eta[a1][a1] * eta[b1][b1] * TI[a1, a1, b1, b1] for a1 in R for b1 in R)
        hh = sum(eta[r][r] * eta[s][s] * TI[r, s, r, s] for r in R for s in R)
        Q = {}
        for m in R:
            for n in R:
                v = sp.Rational(1, 8) * eta[m][n] * h2 - sp.Rational(1, 4) * eta[m][n] * hh
                v += -sp.Rational(1, 2) * sum(eta[a1][a1] * eta[m][m] * eta[n][n] * TI[a1, a1, m, n] for a1 in R)
                v += sum(eta[m][m] * eta[r][r] * eta[n][n] * TI[m, r, r, n] for r in R)
                Q[m, n] = sp.nsimplify(v)
        for m in R:
            for n in R:
                if m != n:
                    assert Q[m, n] == 0
        assert all(Q[i, i] == Q[1, 1] for i in range(1, Dn))
        out[I] = (Q[0, 0], Q[1, 1], h2, hh)
    return out


def fit_rational(vals, den):
    """vals: {Dn: value}; den(D) known denominator; returns polynomial*1/den by interpolation."""
    pts = [(Dn, v * den.subs(D, Dn)) for Dn, v in vals.items()]
    poly = sp.interpolate(pts, D)
    return sp.factor(sp.expand(poly) / den)


Dfit = list(range(4, 12))
Dchk = [12, 13]
raw = {Dn: Q_contractions(Dn) for Dn in Dfit + Dchk}
den = (D - 2) * (D - 3)
Qfit = {}
for I in 'ABC':
    for j, lab in enumerate(['Q_u', 'Q_e', '<h^2>', '<h.h>']):
        f = fit_rational({Dn: raw[Dn][I][j] for Dn in Dfit}, den)
        okc = all(sp.simplify(f.subs(D, Dn) - raw[Dn][I][j]) == 0 for Dn in Dchk)
        Qfit[I, lab] = f
        print('  %s %-6s = %-45s (check D=12,13: %s)' % (I, lab, fmt(f), okc))

# coincident values B (49)-(51)
LamA = k * (-Pc + 2 * la)
cvals = {'A': LamA, 'B': -k / (D - 2), 'C': k / ((D - 2) * (D - 3))}
Qu = sum(Qfit[I, 'Q_u'] * cvals[I] for I in 'ABC')
Qe = sum(Qfit[I, 'Q_e'] * cvals[I] for I in 'ABC')
Qu_log, Qe_log = Qfit['A', 'Q_u'] * 2 * k * la, Qfit['A', 'Q_e'] * 2 * k * la        # the 2 k ln a part of Lambda
Qu_con, Qe_con = sp.expand(Qu - Qu_log), sp.expand(Qe - Qe_log)
print('\n[b1] <Q^{mu nu}> = Q_e etabar^{mu nu} + Q_u delta^mu_0 delta^nu_0 with')
print('  Q_u =', fmt(Qu))
print('  Q_e =', fmt(Qe))
# B (52) traces at D = 4 (printed): <h^2> -> -4 C_A iDelta_A + H^2/(4 pi^2); <h.h> -> ... - H^2/(8 pi^2)
tr_h2 = sum(Qfit[I, '<h^2>'] * cvals[I] for I in 'ABC')
tr_hh = sum(Qfit[I, '<h.h>'] * cvals[I] for I in 'ABC')
print('  trace checks vs B (52) lines 1-2 (non-A parts at D=4, units k = H^2/(8 pi^2)):',
      sp.simplify((tr_h2 - Qfit['A', '<h^2>'] * LamA).subs(D, 4) / k), '(printed: 2 = H^2/4pi^2 / k)',
      sp.simplify((tr_hh - Qfit['A', '<h.h>'] * LamA).subs(D, 4) / k), '(printed: -1)')

# 4-point kernel as an operator (drop i kappa^2): d0 o Q_u o d0 + Q_e Lap
K4 = (mono(1, 1, 0) @ mono(Qu) @ mono(1, 1, 0)) + mono(Qe, 0, 1)
# T13 (B.57') in the same representation
d2 = Op({(2, 0): -1, (0, 1): 1})
LAP = mono(1, 0, 1)
T13 = (d2.scale(Pc) - sym_ln(d2)).scale(k * D * (D - 1) / 4) \
    - (LAP.scale(Pc) - sym_ln(LAP)).scale(k * D) \
    - mono(k * D * (D - 1) / 4 * H**2 * a**2) \
    + (mono(D, 2, 0) + mono(D - 2, 0, 1)).scale(k * (D - 4) / (2 * (D - 2) * (D - 3)))
print('\n[b1] kinetic 4-point kernel (units i kappa^2):')
print('  derived == T13 (B.57\') exactly in D:', opeq(K4, T13))
x4, y4 = to_S_log(K4.scale(H**2 / k), 'K4')
print('  non-log part, units i kappa^2 k/H^2 = i kappa^2 k\':', {s: fmt(v) for s, v in x4.items() if v != 0})
print('  coefficient of l_a = ln a (left multiplication):', {s: fmt(v) for s, v in y4.items() if v != 0})
# printed (57), units i kappa^2 k' (= k/H^2), a^{D/2} -> a^2 reading; ln(aa') to the left -> 2 l_a
P57 = {'S2': D * (D - 5) / 4 * Pc, 'S6': (D - 2) * Pc - sp.Rational(1, 2), 'S4': -D * (D - 5) / 4 * Pc}
P57ln = {'S2': -sp.Rational(1, 4), 'S6': -sp.Rational(1, 2), 'S4': -sp.Rational(1, 2)}
print('  printed (57): Pc/const parts', {s: fmt(v) for s, v in P57.items()}, '; ln(aa\') parts', P57ln)
for s in ('S2', 'S6', 'S4', 'S3'):
    print('     %s: derived %-40s printed %s' % (s, fmt(x4[s]), fmt(P57.get(s, 0))))
print('  ln(aa\') coefficients at D=4 (derived, as coefficient of ln(aa\') = 2 l_a):',
      {s: fmt(sp.simplify(y4[s] / 2).subs(D, 4)) for s in ('S2', 'S6', 'S3', 'S4')},
      ' printed (57):', P57ln)
# symmetry of the derived kernel
print('  derived 4-point kernel symmetric (K^T = K) exactly in D:', opzero(K4.adjoint() - K4))


# ------------------------------------------------------------------------------- nine terms of B (62)
def nine_terms(cA, cB, cC):
    """B (62) with coefficient functions (no x-vector dependence) in place of i Delta_A,B,C (units kappa^2)."""
    T = {}
    T[1] = G_term(-cA, 0, 2)                                         # -grad.grad'[cA grad.grad' G]
    T[2] = G_term(-cA, 2, 0).dxp0().dx0().scale(CA)                  # C_A d0 d0'[cA d0 d0' G]
    T[3] = G_term(cA, 1, 1).dxp0()                                   # -d_i d0'[cA d_i d0' G]
    T[4] = G_term(-cA, 1, 1).dx0()                                   # -d0 d_i'[cA d0 d_i' G]
    T[5] = G_term(-cB, 0, 1).dxp0().dx0()                            # d0 d0'[cB d_i d_i' G]
    T[6] = G_term(-cB, 1, 1).dxp0()                                  # d_i d0'[cB d0 d_i' G]
    T[7] = G_term(cB, 1, 1).dx0()                                    # d0 d_i'[cB d_i d0' G]
    T[8] = G_term(cB, 2, 1)                                          # d_i d_i'[cB d0 d0' G]
    T[9] = G_term(-cC, 2, 0).dxp0().dx0().scale(-CC)                 # -C_C d0 d0'[cC d0 d0' G]
    return T


def inner_delta_terms(cA, cB, cC):
    """B's organization: only the inner delta of d0 d0' G (= +i delta) in terms 2, 8, 9 (B (60))."""
    T = {}
    T[2] = delta_term(sp.I * cA).dxp0().dx0().scale(CA)
    T[8] = delta_term(-sp.I * cB, 0, 1)                               # d_i d_i' = -Lap on delta(x-x')
    T[9] = delta_term(sp.I * cC).dxp0().dx0().scale(-CC)
    return T


Ac, Bc, Cc = -k * Pc, -k / (D - 2), k / ((D - 2) * (D - 3))
print('\n[b2] 3-point kinetic terms with the constant coincident parts A_c, B_c, C_c (units i kappa^2):')
inner = inner_delta_terms(Ac, Bc, Cc)
L_inner = Op()
for n, t in inner.items():
    L_inner = L_inner + t.local_op()
L_inner = L_inner.scale(-sp.I)          # factor out i
T14_3 = (mono(1, 2, 0).scale(CA * Pc + 2 / (D - 3)**2) + mono(1 / (D - 2), 0, 1)).scale(k)
print('  inner-delta local part == T14 (3) i kappa^2 k {X d0^2 + Lap/(D-2)}:', opeq(L_inner, T14_3))
xi = to_S(L_inner.scale(H**2 / k), 'inner')
print('  inner-delta local part in S basis (units i kappa^2 k\'):', {s: fmt(v) for s, v in xi.items() if v != 0})
P67 = {'S2': -(CA * Pc + 2), 'S6': -(CA * (D - 2) * Pc + 4), 'S3': CA * (D - 2) * (3 * D - 8) / 4 * Pc + 4,
       'S4': CA * Pc + sp.Rational(5, 2)}
print('  printed (67) (units i kappa^2 k\', a^{D/2} -> a^2):', {s: fmt(v) for s, v in P67.items()})
for s in ('S2', 'S6', 'S3', 'S4'):
    print('     %s: derived %-45s printed %-45s Res(derived-printed)/(units k\') = %s'
          % (s, fmt(xi[s]), fmt(P67[s]), laurent(xi[s] - P67[s])[0]))

canon = nine_terms(Ac, Bc, Cc)
L_can = Op()
NL_can = {}
for n, t in canon.items():
    r = t.reduce()
    L_can = L_can + r.local_op()
    for kk2, v in r.nonlocal_part().items():
        NL_can[kk2] = sp.simplify(NL_can.get(kk2, 0) + v)
L_can = L_can.scale(-sp.I)
T14_7 = (mono(1, 2, 0) + mono(1, 0, 1)).scale(k * (CA * Pc + 2 / (D - 3)**2)) \
    + mono(k * (4 / (D - 2) - 2 * Pc), 0, 1)
print('  canonical local part == T14 (7) i kappa^2 k {X(d0^2+Lap) + [4/(D-2) - 2 Pc] Lap}:',
      opeq(L_can, T14_7))
print('  canonical nonlocal remainder (coefficients of d0^m Lap^n G):',
      {kk2: fmt(v) for kk2, v in NL_can.items() if sp.simplify(v) != 0})
print('    (T14 (7): -kappa^2 k [(C_A-3) Pc + 4/(D-2) + 2/(D-3)^2] Lap^2 G, i.e. O(D-4)):',
      fmt(sp.simplify(NL_can.get((0, 2), 0) + k * ((CA - 3) * Pc + 4 / (D - 2) + 2 / (D - 3)**2))))

# ------------------------------------------------------------------------------- logarithm terms 1-4
print('\n[b3] 3-point logarithm terms 1-4 with i Delta_A -> k ln(aa\') (units i kappa^2):')
cL = k * (la + lap)
logs = nine_terms(cL, 0, 0)
L_log = Op()
NL_log = {}
for n in (1, 2, 3, 4):
    r = logs[n].reduce()
    lo = r.local_op()
    L_log = L_log + lo
    for kk2, v in r.nonlocal_part().items():
        NL_log[kk2] = sp.simplify(NL_log.get(kk2, 0) + v)
L_log = L_log.scale(-sp.I)
Olog = d2.scale(CA) + LAP.scale(-4 / (D - 3))
T15 = (sym_ln(Olog) + mono(CA * H**2 * a**2)).scale(k)
print('  derived local part == T15 (1) i kappa^2 k {L[C_A d^2 - 4 Lap/(D-3)] + C_A H^2 a^2} exactly in D:',
      opeq(L_log, T15))
print('  derived local part symmetric:', opzero(L_log.adjoint() - L_log))
xl, yl = to_S_log(L_log.scale(H**2 / k), 'log')
print('  non-log part (units i kappa^2 k\'):', {s: fmt(v) for s, v in xl.items() if v != 0})
print('  ln(aa\') = 2 l_a coefficients:', {s: fmt(sp.simplify(v / 2)) for s, v in yl.items() if v != 0})
print('  nonlocal remainder:', {kk2: fmt(v) for kk2, v in NL_log.items() if sp.simplify(v) != 0})
# printed (72), local part, D=4: i kappa^2 (H^2/8pi^2) ln(aa') [3 a^2 Box + 6 H a d0 - 6 H^2 a^2 - Lap] delta^4
P72ln = {'S2': 3, 'S6': 6, 'S3': -6, 'S4': -1}
print('  printed (72) local ln(aa\') coefficients (units i kappa^2 k\', D=4):', P72ln, '; derived at D=4:',
      {s: fmt(sp.simplify(yl[s] / 2).subs(D, 4)) for s in ('S2', 'S6', 'S3', 'S4')},
      '+ non-log', {s: fmt(xl[s].subs(D, 4)) for s in S_NAMES if xl[s] != 0})

# ------------------------------------------------------------------------------- Ward identity
print('\n[b4] Ward identity: constant graviton field <h_ab h_cd> = c T^I_abcd (constant metric):')
p0, p1 = sp.symbols('p0 p1')


def ward(Dn, I):
    eta, T = tensors(Dn)
    R = range(Dn)
    pl = [p0, p1] + [0] * (Dn - 2)                                # p_mu (lower)
    pu = [eta[m][m] * pl[m] for m in R]                         # p^mu
    p2 = sum(pl[m] * pu[m] for m in R)
    w = {(al, be): -pu[al] * pu[be] + sp.Rational(1, 2) * p2 * (eta[al][be]) for al in R for be in R}
    TI = T[I]
    V2 = sum(TI[al, be, ga, de] * w[al, be] * w[ga, de] for al in R for be in R for ga in R for de in R
             if TI[al, be, ga, de] != 0)
    return sp.expand(V2)


s_, P2 = sp.symbols('s P2')              # s = |p|^2, P2 = p^2 = -p0^2 + s
res_ward = {}
for I in 'ABC':
    coefs = {}
    for Dn in Dfit + Dchk:
        V2 = ward(Dn, I).subs(p0**2, s_ - P2).subs(p1**2, s_)
        V2 = sp.expand(V2.subs(p0, sp.sqrt(s_ - P2)).subs(p1, sp.sqrt(s_)))
        coefs[Dn] = [V2.coeff(s_, 2).coeff(P2, 0), V2.coeff(s_, 1).coeff(P2, 1), V2.coeff(s_, 0).coeff(P2, 2)]
    al_, be_, ga_ = [fit_rational({Dn: coefs[Dn][j] for Dn in Dfit}, den) for j in range(3)]
    okc = all(sp.simplify(f.subs(D, Dn) - coefs[Dn][j]) == 0 for j, f in enumerate([al_, be_, ga_]) for Dn in Dchk)
    # Sigma/c = <Q>pp - <V1^2>/p^2 ;  <Q> pp = Q_u p0^2 + Q_e |p|^2 = Q_u (s - P2) + Q_e s
    Qu_I, Qe_I = Qfit[I, 'Q_u'], Qfit[I, 'Q_e']
    loc_s = sp.factor(Qu_I + Qe_I - be_)           # coefficient of |p|^2
    loc_P = sp.factor(-Qu_I - ga_)                 # coefficient of p^2
    nl = sp.factor(-al_)                           # coefficient of |p|^4/p^2
    res_ward[I] = (loc_s, loc_P, nl)
    print('  T^%s: Sigma/c = [%s] |p|^2 + [%s] p^2 + [%s] |p|^4/p^2   (fit check: %s)'
          % (I, fmt(loc_s), fmt(loc_P), fmt(nl), okc))
# local part in position space: -i M~^2_c,loc = i kappa^2 c [(Q_u+gamma) d0^2 + (Q_e-beta-gamma) Lap]
#   with p_mu -> -i d_mu ; written via Sigma:  |p|^2 -> -Lap ; p^2 -> d0^2 - Lap ; overall -i kappa^2 Sigma
print('  (A) expected  Sigma_A/c = (D-4)/(D-3) [(D+1)|p|^2 - (D-1)(D+1)p^2/4 - 2|p|^4/p^2]:',
      sp.simplify(res_ward['A'][0] - (D - 4) * (D + 1) / (D - 3)) == 0,
      sp.simplify(res_ward['A'][1] + (D - 4) * (D - 1) * (D + 1) / (4 * (D - 3))) == 0,
      sp.simplify(res_ward['A'][2] + 2 * (D - 4) / (D - 3)) == 0)


def ward_local_op(I, c):
    ls, lP, _ = res_ward[I]
    # -i kappa^2 Sigma_loc with Sigma_loc = ls |p|^2 + lP p^2 and p_mu -> -i d_mu: |p|^2 -> -Lap, p^2 -> d0^2 - Lap.
    # Divided by i kappa^2: -Sigma_loc -> (ls + lP) Lap - lP d0^2
    return (mono(ls + lP, 0, 1) + mono(-lP, 2, 0)).scale(c)


# explicit 4-point + 3-point canonical local terms, channel by channel
print('  explicit (4-point + 3-point canonical) local terms vs Ward identity, per channel and constant c:')
cc = sp.Symbol('c')
for I in 'ABC':
    cAx, cBx, cCx = (cc if I == 'A' else 0), (cc if I == 'B' else 0), (cc if I == 'C' else 0)
    K4I = (mono(1, 1, 0) @ mono(Qfit[I, 'Q_u'] * cc) @ mono(1, 1, 0)) + mono(Qfit[I, 'Q_e'] * cc, 0, 1)
    L3I = Op()
    for n, t in nine_terms(cAx, cBx, cCx).items():
        L3I = L3I + t.reduce().local_op()
    L3I = L3I.scale(-sp.I)
    tot = K4I + L3I
    print('    T^%s: explicit == Ward: %s ; total local = %s' % (I, opeq(tot, ward_local_op(I, cc)),
                                                             {kk2: fmt(v) for kk2, v in tot.items()}))

# ------------------------------------------------------------------------------- total logarithms
print('\n[b5] Total local ln(aa\') content of the kinetic sector:')
# the 4-point ln part is the 2k l_a part of Lambda; collect everything with l_a, plus the H^2 a^2 terms tied to it
K4_log = (mono(1, 1, 0) @ mono(Qu_log) @ mono(1, 1, 0)) + mono(Qe_log, 0, 1)
K4_con = (mono(1, 1, 0) @ mono(Qu_con) @ mono(1, 1, 0)) + mono(Qe_con, 0, 1)
print('  4-point kernel = constant part + log part:', opeq(K4, K4_log + K4_con))
tot_log = L_log + K4_log
tot_expected = (sym_ln(d2.scale(D - 1) + LAP.scale(-4)) + mono((D - 1) * H**2 * a**2)) \
    .scale(-k * (D - 4) * (D + 1) / (4 * (D - 3)))
print('  4-point(ln a part) + 3-point log local == -(D-4)(D+1)/(4(D-3)) k{(D-1)[L d^2 + H^2 a^2] - 4 L Lap}:',
      opeq(tot_log, tot_expected))
xt, yt = to_S_log(tot_log.scale(H**2 / k), 'tot')
print('  at D = 4: non-log', {s: fmt(v.subs(D, 4)) for s, v in xt.items() if v != 0},
      '; ln(aa\') coefficients', {s: fmt(sp.simplify(v / 2).subs(D, 4)) for s, v in yt.items() if v != 0})
print('  => no local ln(aa\') term (and no tied H^2 a^2 term) survives at D = 4 in the kinetic sector.')
P_tot = {s: P57ln.get(s, 0) + P72ln.get(s, 0) for s in ('S2', 'S6', 'S3', 'S4')}
print('  printed (57) + (72) ln(aa\') coefficients, units i kappa^2 k\' = i kappa^2/(8 pi^2):', P_tot)
print('  printed B (152) line: (11/4, 11/2, -6, -3/2) with prefactor i kappa^2/(4 pi)^2 = half of the inputs\' unit.')

# ------------------------------------------------------------------------------- constant-part poles
print('\n[b6] Pole bookkeeping of the constant parts (A_c pole):')
tot_const = K4_con + L_can
xc = to_S(tot_const.scale(H**2 / k), 'const')
print('  4-point (non-log) + 3-point canonical constant-part local, units i kappa^2 k\':')
for s in S_NAMES:
    if xc[s] != 0:
        r_, f_ = laurent(xc[s])
        print('     %s: %-60s residue %s' % (s, fmt(xc[s]), r_))
print('  => the A_c (pi cot) poles cancel between the 4-point and the 3-point constant parts (Ward identity).')
print('\nruntime %.1f s' % (time.time() - t0))
