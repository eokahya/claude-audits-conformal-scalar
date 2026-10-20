#!/usr/bin/env python3
"""seq_check.py -- T03 (Paper A, conformal 4-point part): checks of the SEQUENTIAL pass.

Purpose
    The sequential pass re-checks T03 with the corrected outputs of the earlier tasks
    (corrections ledger: T01, T02, T09, T10).  This script

    (A) confirms that no ledger entry changes the value of a T03 input
        (printed_inputs.CORRECTED_INPUTS equals printed_inputs.as_dict()) and prints
        printed_inputs.LEDGER_STATUS;
    (B) ledger T02-2: the leading term i Delta_cf of (49)-(50) at coincidence, under both
        readings, F(y) (A (34)) and (a a')^{D/2-1} F(y) (A (27)/(63), B (32)).  Two derivatives
        scale like |Delta x|^{-D} (numerical scaling test) and vanish at coincidence for
        Re D < 0 (numerical, D = -1.3).  Neither reading contributes to (55)-(57) or to the
        one-per-leg limits;
    (C) an independent recomputation of the T03 chain.
        - the coincidence rules for y (33) and ln(aa') (47);
        - s_I from the printed (y/4)^1 coefficients of (48)-(50) and k of (47);
        - a field-equation check of the traces of (55)-(57), from (38)-(43), R^ = D(D-1)H^2
          (A (31), ledger T02-1) and the n = 0 coefficients of (49)-(50);
        - the ten coincident values of (21)/(59) in explicit components (exact rationals,
          D = 4, 5, 6, 7), from a fresh transcription of the bracket of (15), with the leg
          placement read off from (15); Sigma(D) and -iM^2_4pt against the closed forms;
        - the printed (21) read literally (one primed derivative in every term);
    (D) new item T03-6: the kinetic/conformal split of the 4-point vertex depends on the frame.
        - the field-redefinition identity for the kinetic term (symbolic);
        - with the Weyl identity of ledger T01 (corrected output 1), the difference
          Delta L_c between the physical-frame and rescaled-frame conformal terms;
        - the coincident <(sqrt(-g~) g~^{mu nu})^(2)> in explicit components (D = 4..7);
        - the assembled difference of the two conformal 4-point kernels, including its
          ln a term;
    (E) the result in the physical frame (ledger T01-2c), the row test of ledger T10-5 /
        T10 corrected output 4, and the finite Delta c3 that removes the term in the two
        insertion conventions (ledger T10-6).

Method
    sympy (symbolic in D where stated), fractions.Fraction for the component sums, and
    mpmath-backed sympy evalf for the numerical limits in (B).  It imports only
    printed_inputs.py (for (A)) and shares no code with derived.py, tensor_engine.py or
    the check_*/verify_* scripts.

Expected result
    Every line marked [check] ends with True.  Key numbers:
    2V_i at D = 4 = (8, 20, -16, -32, 16, -8, -8, 64, -40, -16), bracket 6,
    -iM^2_4pt = 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4; literal primes: bracket 18;
    g'_A, g'_B, g'_C = D(D-1)/4, -(D-1)/2, -3/2.  The frame difference contains
    D^2(D-1)(D-2)/8 * i kappa^2 k H^2 a^2 ln a delta^D, i.e. 24 i kappa^2 (H^4 a^2/16 pi^2)
    ln a delta^4 at D = 4.

Runtime
    about 10 s.
"""
from fractions import Fraction as Fr
from itertools import product

import sympy as sp

import printed_inputs as PI

D = sp.Symbol('D')
G = sp.gamma


def chk(label, ok):
    print(f"   [check] {label}: {bool(ok)}")
    return bool(ok)


ALL = []

# =====================================================================================
print("(A) ledger entries and the T03 inputs")
# =====================================================================================
for key, txt in PI.LEDGER_STATUS.items():
    print(f"   {key:10s}: {txt}")
ci, pi = PI.CORRECTED_INPUTS, PI.as_dict()
same = set(ci) == set(pi)
for kk in pi:
    v1, v2 = pi[kk], ci[kk]
    if callable(v1):
        same &= (v1 is v2)
    elif isinstance(v1, list):
        same &= (v1 == v2)
    else:
        same &= (sp.simplify(v1 - v2) == 0)
ALL.append(chk("CORRECTED_INPUTS == printed inputs (every entry)", same))

# =====================================================================================
print("\n(B) ledger T02-2: the leading term i Delta_cf of (49)-(50) at coincidence")
# =====================================================================================
t, x1, tp, x1p = sp.symbols('t x1 tp x1p', real=True)
Hs = sp.Integer(1)
a_ = -1 / (Hs * t)
ap_ = -1 / (Hs * tp)
r2 = -(t - tp)**2 + (x1 - x1p)**2
yy = a_ * ap_ * Hs**2 * r2
F_dS = (4 / yy)**(D / 2 - 1)                    # reading F(y), A (34) (constants dropped)
F_fl = (4 / (Hs**2 * r2))**(D / 2 - 1)          # reading (aa')^{D/2-1} F(y) = flat form, A (27)/(63), B (32)
derivs = {'d0 d0': (t, t), 'd0 d0\'': (t, tp), 'd1 d1': (x1, x1), 'd1 d1\'': (x1, x1p)}
dexpr = {(nm, rd): sp.diff(F, *v) for rd, F in (('F(y)', F_dS), ('(aa\')^{D/2-1}F', F_fl))
         for nm, v in derivs.items()}


def at_point(e, Dval, eps):
    # x = (eta = -1, x1 = 0), x' = x + eps*(0.3, 1): spacelike separation, a = a' = 1 at coincidence
    return sp.N(e.subs({D: Dval, t: -1, x1: 0, tp: -1 + sp.Rational(3, 10) * eps, x1p: eps}), 30)


for Dval in (sp.Rational(-13, 10), sp.Rational(33, 10)):
    print(f"   D = {Dval}:  max |two derivatives| at eps = 1e-2, 1e-4, 1e-6, and the fitted power of eps")
    for rd in ('F(y)', '(aa\')^{D/2-1}F'):
        vals = []
        for eps in (sp.Rational(1, 10**2), sp.Rational(1, 10**4), sp.Rational(1, 10**6)):
            vals.append(max(abs(complex(at_point(dexpr[(nm, rd)], Dval, eps))) for nm in derivs))
        slope = sp.log(vals[2] / vals[1]) / sp.log(sp.Rational(1, 100))
        print(f"      {rd:18s}: {vals[0]:.3e} {vals[1]:.3e} {vals[2]:.3e}   power {float(slope):+.3f} (expected {float(-Dval):+.3f})")
        ALL.append(chk(f"   power = -D for reading {rd}, D = {Dval}", abs(float(slope) + float(Dval)) < 1e-3))
        if Dval < 0:
            ALL.append(chk(f"   -> 0 at coincidence (Re D < 0) for reading {rd}", vals[2] < vals[1] < vals[0]))

# =====================================================================================
print("\n(C) independent recomputation")
# =====================================================================================
# (C1) coincidence rules for y and ln(aa') in 1+2 coordinates
T0, X1, X2, T0p, X1p, X2p, Hh = sp.symbols('T0 X1 X2 T0p X1p X2p Hh', positive=True)
A0, A0p = -1 / (Hh * (-T0)), -1 / (Hh * (-T0p))       # eta = -T0 < 0
XX, XXp = (-T0, X1, X2), (-T0p, X1p, X2p)
Ydef = A0 * A0p * Hh**2 * (-(XX[0] - XXp[0])**2 + (XX[1] - XXp[1])**2 + (XX[2] - XXp[2])**2)
LNdef = sp.log(A0 * A0p)
coinc = {T0p: T0, X1p: X1, X2p: X2}
etaM = sp.diag(-1, 1, 1)
uu = sp.diag(1, 0, 0)
vars_x = (T0, X1, X2)
vars_xp = (T0p, X1p, X2p)
sgn = (-1, 1, 1)                                   # d/d eta = -d/dT0
def second(f, i, j, cross):
    vj = vars_xp[j] if cross else vars_x[j]
    return sp.simplify(sgn[i] * sgn[j] * sp.diff(f, vars_x[i], vj).subs(coinc))
Mys = sp.Matrix(3, 3, lambda i, j: second(Ydef, i, j, False))
Myc = sp.Matrix(3, 3, lambda i, j: second(Ydef, i, j, True))
Mls = sp.Matrix(3, 3, lambda i, j: second(LNdef, i, j, False))
Mlc = sp.Matrix(3, 3, lambda i, j: second(LNdef, i, j, True))
aa2 = (A0**2).subs(coinc)
ALL.append(chk("lim d_a d_b y = 2 H^2 a^2 eta_ab", sp.simplify(Mys - 2 * Hh**2 * aa2 * etaM) == sp.zeros(3)))
ALL.append(chk("lim d_a d'_b y = -2 H^2 a^2 eta_ab", sp.simplify(Myc + 2 * Hh**2 * aa2 * etaM) == sp.zeros(3)))
ALL.append(chk("d_a d_b ln(aa') = H^2 a^2 u_a u_b", sp.simplify(Mls - Hh**2 * aa2 * uu) == sp.zeros(3)))
ALL.append(chk("d_a d'_b ln(aa') = 0", sp.simplify(Mlc) == sp.zeros(3)))

# (C2) s_I from the printed (y/4)^1 coefficients (units K = H^{D-2}/(4pi)^{D/2})
k47 = G(D - 1) / G(D / 2)                                  # (47)
c1 = {'A': G(D) / G(D / 2 + 1),                            # (48), n = 1: (1/n) Gamma(n+D-1)/Gamma(n+D/2)
      'B': -G(D - 1) / G(D / 2 + 1),                       # (49), n = 1: -Gamma(n+D-2)/Gamma(n+D/2)
      'C': 2 * G(D - 2) / G(D / 2 + 1)}                    # (50), n = 1: +(n+1)Gamma(n+D-3)/Gamma(n+D/2)
c0 = {'B': -G(D - 2) / G(D / 2), 'C': G(D - 3) / G(D / 2)}  # (49), (50), n = 0
# S^I = (c1/4)*2H^2a^2 eta + k H^2a^2 u u delta_IA = P (s_I eta + delta_IA u u), P = k H^2 a^2
s = {I: sp.factor(sp.gammasimp(c1[I] / (2 * k47))) for I in 'ABC'}
print("   s_A, s_B, s_C =", s['A'], ",", s['B'], ",", s['C'])
ALL.append(chk("s_I = (D-1)/D, -1/D, 2/(D(D-2))",
               all(sp.simplify(s[I] - e) == 0 for I, e in zip('ABC', ((D - 1) / D, -1 / D, 2 / (D * (D - 2)))))))

# (C3) field-equation check of the traces: lim Box_x i Delta_I = m_I^2 i Delta_I(x;x) (delta^D(0) = 0 in dim reg)
# Box = a^-2 eta^{ab} d_a d_b - (D-2) H a^-1 d_0 (A (62)); lim d_0 i Delta_A = k H a (from k ln(aa')), lim d_0 i Delta_{B,C} = 0
Rhat = D * (D - 1)                                          # units H^2 (A (31); ledger T02-1)
m2 = {'A': 0, 'B': sp.Rational(1) / D * (D - 2) / (D - 1) * Rhat, 'C': sp.Rational(2) / D * (D - 3) / (D - 1) * Rhat}  # (38)-(40)
trA = D * s['A'] - 1 - (D - 2)                              # units k H^2
trB = D * s['B'] * k47 - m2['B'] * c0['B']                  # units K H^2
trC = D * s['C'] * k47 - m2['C'] * c0['C']
ALL.append(chk("trace of (55) consistent with D_A i Delta_A = i delta (A (43))", sp.simplify(trA) == 0))
ALL.append(chk("trace of (56) consistent with D_B i Delta_B = i delta and b0 of (49)", sp.simplify(sp.gammasimp(trB)) == 0))
ALL.append(chk("trace of (57) consistent with D_C i Delta_C = i delta and c0 of (50)", sp.simplify(sp.gammasimp(trC)) == 0))


# (C4) explicit components
def tensors(Dn):
    eta = [Fr(-1)] + [Fr(1)] * (Dn - 1)              # eta_{xx} = eta^{xx}
    def eb(p, q):
        return Fr(1) if (p == q and p > 0) else Fr(0)
    def u(p):
        return Fr(1) if p == 0 else Fr(0)
    def TA(p, q, r, w):                               # (44): 2 eb_{p(r} eb_{w)q} - 2/(D-3) eb_pq eb_rw
        return eb(p, r) * eb(w, q) + eb(p, w) * eb(r, q) - Fr(2, Dn - 3) * eb(p, q) * eb(r, w)
    def TB(p, q, r, w):                               # (45): -4 delta^0_(p eb_q)(r delta^0_w)
        return -(u(p) * eb(q, r) * u(w) + u(q) * eb(p, r) * u(w) + u(p) * eb(q, w) * u(r) + u(q) * eb(p, w) * u(r))
    def E(p, q):
        return (Dn - 3) * u(p) * u(q) + eb(p, q)
    def TC(p, q, r, w):                               # (46)
        return Fr(2, (Dn - 3) * (Dn - 2)) * E(p, q) * E(r, w)
    return eta, u, {'A': TA, 'B': TB, 'C': TC}


def contract(T, L, leg1, leg2, eta):
    """sum over all index values; every index name appears exactly twice (one eta^{xx} per name)."""
    names = []
    for nm in leg1[0] + leg1[1] + leg2[0] + leg2[1]:
        if nm not in names:
            names.append(nm)
    allidx = leg1[0] + leg1[1] + leg2[0] + leg2[1]
    assert all(allidx.count(nm) == 2 for nm in names), (leg1, leg2)
    tot = Fr(0)
    for vals in product(range(len(eta)), repeat=len(names)):
        env = dict(zip(names, vals))
        tv = T(*[env[x] for x in leg1[0] + leg2[0]])
        if tv == 0:
            continue
        w = Fr(1)
        for nm in names:
            w *= eta[env[nm]]
        tot += w * tv * L(*[env[x] for x in leg1[1] + leg2[1]])
    return tot


# fresh transcription of the bracket of (15) (A p. 3): (c_i, leg1, leg2), leg = (h indices, derivative indices)
B15 = [
    (Fr(-2),    (('m', 'n'), ()),      (('l', 'n'), ('m', 'l'))),   # -2 h^{mn} h_{ln,m}^{l}
    (Fr(1),     (('m', 'n'), ()),      (('m', 'n'), ('l', 'l'))),   # + h^{mn} h_{mn,l}^{l}
    (Fr(1),     (('m', 'n'), ()),      (('a', 'a'), ('m', 'n'))),   # + h^{mn} h_{,mn}
    (Fr(3, 4),  (('m', 'n'), ('l',)),  (('m', 'n'), ('l',))),       # + 3/4 h^{mn}_{,l} h_{mn}^{,l}
    (Fr(1),     (('m', 'n'), ('m',)),  (('a', 'a'), ('n',))),       # + h^{mn}_{,m} h_{,n}
    (Fr(-1),    (('m', 'n'), ('m',)),  (('l', 'n'), ('l',))),       # - h^{mn}_{,m} h_{ln}^{,l}
    (Fr(-1, 2), (('m', 'n'), ('l',)),  (('l', 'n'), ('m',))),       # - 1/2 h^{mn}_{,l} h^{l}_{n,m}
    (Fr(-1, 4), (('a', 'a'), ('m',)),  (('b', 'b'), ('m',))),       # - 1/4 h_{,m} h^{,m}
    (Fr(-1, 2), (('a', 'a'), ()),      (('b', 'b'), ('m', 'm'))),   # - 1/2 h h^{,m}_{m}
    (Fr(1, 2),  (('a', 'a'), ()),      (('m', 'n'), ('m', 'n'))),   # + 1/2 h h^{mn}_{,mn}
]
# printed (21) read literally (A p. 4): unprimed derivative on the first pair (x), primed on the second (x')
P21 = [
    (Fr(1),     (('m', 'n'), ('l',)), (('l', 'n'), ('m',))),   # d^l d'_m i[^{mn} D_{ln}]
    (Fr(-1, 2), (('m', 'n'), ('l',)), (('m', 'n'), ('l',))),   # d^l d'_l i[^{mn} D_{mn}]
    (Fr(-1, 2), (('m', 'n'), ('m',)), (('a', 'a'), ('n',))),   # d_m d'_n i[^{mn} D^a_a]
    (Fr(-3, 8), (('m', 'n'), ('l',)), (('m', 'n'), ('l',))),   # d^l d'_l i[^{mn} D_{mn}]
    (Fr(-1, 2), (('a', 'a'), ('m',)), (('m', 'n'), ('n',))),   # d_m d'_n i[^a_a D^{mn}]
    (Fr(1, 2),  (('m', 'n'), ('l',)), (('l', 'n'), ('m',))),   # d^l d'_m i[^{mn} D_{ln}]  (printed as term 1)
    (Fr(1, 4),  (('l', 'n'), ('m',)), (('m', 'n'), ('l',))),   # d^m d'_l i[^{ln} D_{mn}]
    (Fr(1, 8),  (('a', 'a'), ('m',)), (('b', 'b'), ('m',))),   # d_m d'^m i[^a_a D^b_b]
    (Fr(1, 4),  (('a', 'a'), ('l',)), (('b', 'b'), ('l',))),   # d^l d'_l i[^a_a D^b_b]
    (Fr(-1, 4), (('a', 'a'), ('m',)), (('m', 'n'), ('n',))),   # d_m d'_n i[^a_a D^{mn}]
]


def values(terms, Dn):
    eta, u, T = tensors(Dn)
    sv = {I: Fr(str(sp.Rational(s[I].subs(D, Dn)))) for I in 'ABC'}
    out = []
    for _, l1, l2 in terms:
        nd = (len(l1[1]), len(l2[1]))
        same_leg = nd in ((2, 0), (0, 2))
        assert same_leg or nd == (1, 1)
        v = Fr(0)
        for I in 'ABC':
            if same_leg:      # S^I_ef = P (s_I eta_ef + delta_IA u_e u_f)
                L = (lambda e, f, I=I: sv[I] * (eta[e] if e == f else 0) + (u(e) * u(f) if I == 'A' else 0))
            else:             # X^I_ef = -P s_I eta_ef
                L = (lambda e, f, I=I: -sv[I] * (eta[e] if e == f else 0))
            v += contract(T[I], L, l1, l2, eta)
        out.append(v)
    return out                                       # units of P


SigT = (D**4 - 6 * D**3 + 9 * D**2 + 4 * D - 16) / (D - 2)**2
SigD = -4 * (D**2 - 3 * D + 4) / (D - 2)**2
TA_ = (D - 1) * (D**2 - 3 * D - 2) / (D - 3)
DA_ = -4 * (D - 1) / (D - 3)
Vclosed = [SigT, D * SigT - TA_, SigD, -D * SigT, -SigD, -SigT, -SigT, -D * SigD, D * SigD - DA_, SigD]
Sigma_closed = -D * (D - 1) * (D**2 - 9 * D + 16) / (8 * (D - 2))
final_closed = -D * (D**2 - 9 * D + 16) / 16          # coefficient of i kappa^2 P delta^D
for Dn in (4, 5, 6, 7):
    V = values(B15, Dn)
    r = [-c / 2 for c, _, _ in B15]
    Sig = sum(ri * vi for ri, vi in zip(r, V))
    LCC = Fr(-(Dn - 2), 8 * (Dn - 1))
    fin = 2 * LCC * sum(c * vi for (c, _, _), vi in zip(B15, V))   # -iM^2/(i kappa^2 P delta^D)
    okV = all(sp.Rational(str(vi)) == sp.simplify(vc.subs(D, Dn)) for vi, vc in zip(V, Vclosed))
    okS = sp.Rational(str(Sig)) == Sigma_closed.subs(D, Dn)
    okF = sp.Rational(str(fin)) == final_closed.subs(D, Dn)
    print(f"   D = {Dn}: V_i/P = {[str(v) for v in V]}")
    ALL.append(chk(f"   D = {Dn}: ten values = closed forms; Sigma(D) = -D(D-1)(D^2-9D+16)/(8(D-2)); final = -D(D^2-9D+16)/16",
                   okV and okS and okF))
    if Dn == 4:
        twoV = [2 * v for v in V]
        print("   D = 4, 2V_i (units H^4 a^2/16 pi^2):", [int(v) for v in twoV],
              "  bracket:", sum(ri * vi for ri, vi in zip(r, twoV)),
              "  -iM^2_4pt =", 2 * fin, "i kappa^2 H^4 a^2/(16 pi^2) delta^4")
        ALL.append(chk("   printed (59) values reproduced", [int(v) for v in twoV] == [8, 20, -16, -32, 16, -8, -8, 64, -40, -16]))
        ALL.append(chk("   bracket 6 and final 2 i kappa^2 H^4 a^2/(16 pi^2)", sum(ri * vi for ri, vi in zip(r, twoV)) == 6 and 2 * fin == 2))
        Vlit = values(P21, 4)
        twoVl = [2 * v for v in Vlit]
        brl = sum(c * v for (c, _, _), v in zip(P21, twoVl))
        print("   printed (21) read literally, D = 4, 2V_i:", [int(v) for v in twoVl], "  bracket:", brl,
              "  -iM^2_4pt = (1/3) x bracket =", brl / 3, "i kappa^2 H^4 a^2/(16 pi^2) delta^4")
        ALL.append(chk("   literal primes give bracket 18 (not the printed 6)", brl == 18))

# =====================================================================================
print("\n(D) T03-6: the kinetic/conformal split of the 4-point vertex depends on the frame")
# =====================================================================================
# (D1) kinetic term: phi = a^{1-D/2} phi~, a = e^w, sqrt(-g) g^{mn} = a^{D-2} g~frak^{mn}
dim = 3
gf = sp.Matrix(dim, dim, lambda i, j: sp.Symbol(f'g{min(i, j)}{max(i, j)}'))    # symmetric g~frak^{mn}
p = sp.Matrix(sp.symbols(f'p0:{dim}'))      # d phi~
wv = sp.Matrix(sp.symbols(f'w0:{dim}'))     # d omega
f, wsym, divGw = sp.symbols('f omega divGw')
dphi = sp.exp((1 - D / 2) * wsym) * (p + (1 - D / 2) * f * wv)                   # d(a^{1-D/2} phi~)
kin_phys = -sp.Rational(1, 2) * sp.exp((D - 2) * wsym) * (dphi.T * gf * dphi)[0]
kin_resc = -sp.Rational(1, 2) * (p.T * gf * p)[0]
dfsq = 2 * f * p                                                                  # d(phi~^2)
claim = kin_resc + (D - 2) / 4 * (dfsq.T * gf * wv)[0] - (D - 2)**2 / 8 * f**2 * (wv.T * gf * wv)[0]
ALL.append(chk("kin_phys = kin_resc + (D-2)/4 gfrak d(phi~^2).dw - (D-2)^2/8 phi~^2 gfrak dw.dw", sp.simplify(sp.expand(kin_phys - claim)) == 0))
# (D2) Weyl identity (ledger T01, corrected output 1): L(phi,g) - L(phi~,g~) = d_m[(D-2)/4 phi~^2 gfrak^{mn} d_n w]
#      = (D-2)/4 [ d(phi~^2).gfrak.dw + phi~^2 d_m(gfrak^{mn} d_n w) ]
weyl = (D - 2) / 4 * ((dfsq.T * gf * wv)[0] + f**2 * divGw)
dLc = weyl - (kin_phys - kin_resc)
dLc_claim = (D - 2) / 4 * f**2 * divGw + (D - 2)**2 / 8 * f**2 * (wv.T * gf * wv)[0]
ALL.append(chk("Delta L_c = conf_phys - conf_resc = (D-2)/4 phi~^2 d_m(gfrak^{mn} d_n w) + (D-2)^2/8 phi~^2 gfrak dw dw",
               sp.simplify(sp.expand(dLc - dLc_claim)) == 0))


# (D3) <gfrak2^{mn}> = <h^{ma}h_a^n - 1/2 h h^{mn} + eta^{mn}(1/8 h^2 - 1/4 h_ab h^ab)> = sum_I G_I^{mn} i Delta_I(x;x)
def G_comp(T, eta, Dn, mu, nu):
    t1 = sum(eta[mu] * eta[al] * eta[nu] * T(mu, al, al, nu) for al in range(Dn))
    t2 = sum(eta[al] * eta[mu] * eta[nu] * T(al, al, mu, nu) for al in range(Dn))
    t3 = sum(eta[al] * eta[be] * T(al, al, be, be) for al in range(Dn) for be in range(Dn))
    t4 = sum(eta[al] * eta[be] * T(al, be, al, be) for al in range(Dn) for be in range(Dn))
    e = eta[mu] if mu == nu else 0
    return t1 - t2 / 2 + e * (t3 / 8 - t4 / 4)


gp_closed = {'A': D * (D - 1) / 4, 'B': -(D - 1) / 2, 'C': sp.Rational(-3, 2)}
for Dn in (4, 5, 6, 7):
    eta, u, T = tensors(Dn)
    okall = True
    gps = {}
    for I in 'ABC':
        Gm = [[G_comp(T[I], eta, Dn, mu, nu) for nu in range(Dn)] for mu in range(Dn)]
        offd = all(Gm[mu][nu] == 0 for mu in range(Dn) for nu in range(Dn) if mu != nu)
        iso = all(Gm[i][i] == Gm[1][1] for i in range(1, Dn))
        gps[I] = Gm[0][0]                                   # g'_I = u_m u_n G^{mn} = G^{00}
        okall &= offd and iso and sp.Rational(str(Gm[0][0])) == gp_closed[I].subs(D, Dn)
    print(f"   D = {Dn}: g'_A, g'_B, g'_C = {gps['A']}, {gps['B']}, {gps['C']}")
    ALL.append(chk(f"   D = {Dn}: <gfrak2> = g eta-bar + g' u u, with g' = D(D-1)/4, -(D-1)/2, -3/2", okall))

# (D4) assemble <F>, F = (D-2)/4 d_m(gfrak2^{mn} d_n w) + (D-2)^2/8 gfrak2^{mn} d_m w d_n w, w = ln a
#      coincident values (units k): i Delta_A = -pi cot(pi D/2) + 2 ln a, b0 = -1/(D-2), c0 = 1/((D-2)(D-3))
eta_c, Hc, Lna = sp.symbols('eta_c H_c lna')
kk = sp.Symbol('k', positive=True)
a_c = -1 / (Hc * eta_c)
cot = sp.Symbol('picot')                                   # pi cot(pi D/2)
coin = {'A': kk * (-cot + 2 * sp.log(a_c)), 'B': kk * c0['B'] / k47, 'C': kk * c0['C'] / k47}
G00 = sum(gp_closed[I] * coin[I] for I in 'ABC')          # gfrak2^{00} = g'-part (u_m u_n G^{mn} = G^{00})
V0 = G00 * sp.diff(sp.log(a_c), eta_c)                   # gfrak2^{0n} d_n w  (only n = 0)
Fexpr = (D - 2) / 4 * sp.diff(V0, eta_c) + (D - 2)**2 / 8 * G00 * sp.diff(sp.log(a_c), eta_c)**2
F_claim = Hc**2 * a_c**2 * ((D - 2) * D / 8 * G00 + (D - 2) / 2 * kk * gp_closed['A'])
ALL.append(chk("<F> = H^2 a^2 [ D(D-2)/8 sum_I g'_I i Delta_I(x;x) + (D-2)/2 k g'_A ]",
               sp.simplify(sp.gammasimp(Fexpr - F_claim)) == 0))
# Delta(-iM~^2_4pt) = 2 i kappa^2 delta^D <F>  (conf_phys converted minus conf_resc); coefficient of i kappa^2 k H^2 a^2 delta^D:
Dcoef = sp.expand(sp.gammasimp(2 * F_claim / (kk * Hc**2 * a_c**2)))
Dcoef = Dcoef.subs(sp.log(a_c), Lna)
ln_coef = sp.factor(Dcoef.coeff(Lna))
cot_coef = sp.factor(Dcoef.coeff(cot))
rest = sp.factor(sp.simplify(Dcoef - ln_coef * Lna - cot_coef * cot))
print("   Delta(-iM~^2_4pt) / (i kappa^2 k H^2 a^2 delta^D) = [", ln_coef, "] ln a + [", cot_coef, "] pi cot(pi D/2) + [", rest, "]")
ALL.append(chk("ln a coefficient = D^2 (D-1)(D-2)/8", sp.simplify(ln_coef - D**2 * (D - 1) * (D - 2) / 8) == 0))
# at D = 4: k H^2 a^2 = 2 H^4 a^2/(16 pi^2)
print("   D = 4: ln a term =", 2 * ln_coef.subs(D, 4), "i kappa^2 (H^4 a^2/16 pi^2) ln a delta^4;",
      "pi cot coefficient =", 2 * cot_coef.subs(D, 4), "(x i kappa^2 H^4 a^2/16 pi^2 delta^4; pi cot ~ 2/(D-4));",
      "remaining constant =", 2 * rest.subs(D, 4))
ALL.append(chk("D = 4: ln a term = 24 i kappa^2 (H^4 a^2/16 pi^2) ln a delta^4", 2 * ln_coef.subs(D, 4) == 24))
print("   => (aa')^{1-D/2} x [physical-frame MMC 4-point (KW07)] + A (59) = [full 4-point] - Delta, Delta != 0")

# =====================================================================================
print("\n(E) physical frame (T01-2c), T10 row test, and Delta c3 (T10-6)")
# =====================================================================================
fD = -D * (D**2 - 9 * D + 16) / 16 * G(D - 1) / G(D / 2)
print("   -iM~^2_4pt = f(D) i kappa^2 H^D a^2/(4pi)^{D/2} delta^D,  f(D) =", fD, ";  f(4) =", sp.simplify(fD.subs(D, 4)))
print("   -iM^2_phys,4pt = (aa')^{D/2-1} (-iM~^2_4pt) = f(D) i kappa^2 H^D a^D/(4pi)^{D/2} delta^D  -> 2 i kappa^2 (H^4/16 pi^2) a^4 delta^4")
print("   equivalent constant mass term (Gamma = S - 1/2 int int phi M^2 phi', M^2 = m^2 sqrt(-g) delta): m^2_4pt = -2 kappa^2 H^4/(16 pi^2) = -kappa^2 H^4/(8 pi^2)")
d = dict(d1=0, d2=0, d3=1, d4=0, d5=0, d6=0)
ALL.append(chk("T10 row test: d5 = 2(D-2) d1 and d6 = (D-2)[d2-(D-2)d1] (only d3 != 0)",
               d['d5'] == 2 * (D - 2) * d['d1'] and d['d6'] == (D - 2) * (d['d2'] - (D - 2) * d['d1'])))
ALL.append(chk("series about D = 4: 2 + (3 - gamma)(D - 4)",
               sp.simplify(sp.series(fD, D, 4, 2).removeO() - (2 + (3 - sp.EulerGamma) * (D - 4))) == 0))
print("   Delta c3 that removes 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4: -1/(8 pi^2) with vertices added (T10, B, C);"
      " +1/(8 pi^2) in the subtracted convention of A (128)-(129)")

print("\nALL CHECKS PASSED:", all(ALL), f"({sum(ALL)}/{len(ALL)})")
