"""check_06_chain_57.py -- Paper B (53) -> (57): Laurent comparison of complete kernels.

Purpose
    Compare, as distributions acting on a test function and order by order in
    eps = D - 4 (pole and finite part), the derived kernel (57') of T13 with the printed
    (53) and (57) of Paper B (arXiv:1704.05880v3), and test whether the printed (57)
    follows from the printed (53) with the printed (54)-(56) ("chain check").
    Also: which readings of (17)/(52) reproduce the printed (53) bracket, and the effect
    of writing a^{D/2} instead of a^2 in front of the pi cot poles.

Checks
    (a) printed (57) - derived (57'): pole part and finite part (nonzero = disagreement).
    (b) chain A: printed (53) with the printed (54) substituted, vs printed (57).
    (c) chain B: printed (53) as it stands (no identity used) vs printed (57).
    (d) printed (53) - derived (57')  [(53') = (57') identically].
    (e) a^{D/2} versus a^2: derived (57') with a^2 -> a^{D/2}, a -> a^{D/2-1} in the pole terms only.
    (f) variants of (17)/(52) and the bracket of (53): third coefficient (-i/2 derived, -i/4 printed)
        x tensor of the A parts of lines 3, 4 of (52) (etabar / eta); the coefficient of
        Lambda-structures must be free of 1/(D-3) and equal [D(D-1)/4 - D] for the printed (53).
    (g) finite B/C parts of (53) for several readings of (52) lines 3, 4, compared with the printed
        -i kappa^2 (H^2/4pi^2) (1/4) d_0^2 delta.

Method
    SymPy.  Kernels act on f(eta, x1) [lap -> d_1^2]; coefficients of f, f_t, f_tt, lap f are
    expanded in eps with Pc = pi cot(pi D/2) = 2/eps + O(eps), a^{D/2} = a^2 exp(eps ln a /2).
    Common factor i kappa^2 k(D) (k exact) is divided out.  The finite prefactor of (53),
    H^2/(4 pi^{D/2}), is kept exactly as r(D) k(D), r(4) = 2.

Expected result
    (a)-(d) nonzero differences (listed); (e) finite shift +3 ln a H^2 d^2 delta (pole residue
    times ln a); (f) only "-i/2 with eta in both A parts" gives [D(D-1)/4 - D] without 1/(D-3);
    (g) none of the listed readings gives the printed (1/4) d_0^2 term.

Runtime
    about 3 s.
"""
import sympy as sp
import common as C
import derived as DV
from printed_inputs import INPUTS

D, H, t, f, a, L, eps, Pc = C.D, C.H, C.t, C.f, C.a_t, C.L_t, C.eps, C.Pc
d0, lap, flat, a2Box, symln = C.d0, C.lap, C.flat_box, C.a2Box, C.sym_ln
A_, L_ = C.A_sym, C.L_sym
R = sp.Rational
k = sp.Symbol('k', positive=True)

# ----------------------------------------------------------------------------- kernels (units i kappa^2 k)
# derived (57'), exact in D
der57 = (D*(D - 1)/4*(Pc*flat(f) - symln(flat)) - D*(Pc*lap(f) - symln(lap)) - D*(D - 1)/4*H**2*a**2*f
         + (D - 4)/(2*(D - 2)*(D - 3))*(D*d0(d0(f)) + (D - 2)*lap(f)))
# printed (57): i kappa^2 (k/H^2){[Pc D(D-5)/4 - ln(aa')/4] H^2 a^{D/2} Box + [Pc(D-2) - 1/2 - ln(aa')/2] H^3 a^{D/2-1} d_0
#                                 - [Pc D(D-5)/4 + ln(aa')/2] H^2 lap} delta
aD2Box = lambda g: a**(D/2 - 2)*a2Box(g)                 # a^{D/2} Box
aD21d0 = lambda g: H*a**(D/2 - 1)*d0(g)                  # H a^{D/2-1} d_0
pr57 = (Pc*D*(D - 5)/4*aD2Box(f) - R(1, 4)*symln(aD2Box)
        + (Pc*(D - 2) - R(1, 2))*aD21d0(f) - R(1, 2)*symln(aD21d0)
        - Pc*D*(D - 5)/4*lap(f) - R(1, 2)*symln(lap))
# printed (53): i kappa^2 k Pc [D(D-1)/4 - D] d^2 delta - i kappa^2 (H^2/(4 pi^{D/2})) {[...] d^mu(ln a d_mu) delta + (1/4) d_0^2 delta}
kD = INPUTS['k']
r = sp.simplify(H**2/(4*sp.pi**(D/2))/kD)               # r(4) = 2
dmuL = lambda g: -d0(L*d0(g)) + L*lap(g)                 # d^mu(ln a d_mu g)
pr53 = Pc*(D*(D - 1)/4 - D)*flat(f) - r*((D*(D - 1)/4 - D)*dmuL(f) + R(1, 4)*d0(d0(f)))
# printed (54) second line as a kernel
pr54b = lambda g: -(H*a*d0(g) + R(1, 2)*symln(a2Box, g) + (D - 2)/2*H*symln(lambda G: a*d0(G), g) - symln(lap, g))
chainA = Pc*(D*(D - 1)/4 - D)*flat(f) - r*((D*(D - 1)/4 - D)*pr54b(f) + R(1, 4)*d0(d0(f)))


def laurent_coeffs(expr):
    """pole and finite parts of the coefficients of f_tt, lap f, f_t, f."""
    cs = C.coeffs(sp.expand(expr))
    out = {}
    for kk, v in cs.items():
        v = v.subs(Pc, sp.pi*sp.cot(sp.pi*D/2)).subs(D, 4 + eps)
        v = v.replace(lambda e: e.is_Pow and e.base == A_ and e.exp.has(eps),
                      lambda e: A_**(e.exp.subs(eps, 0))*sp.exp((e.exp - e.exp.subs(eps, 0))*L_))
        s = sp.series(v, eps, 0, 1).removeO()
        out[kk] = (sp.factor(sp.simplify(s.coeff(eps, -1))), sp.expand(sp.simplify(s.coeff(eps, 0))))
    return out


def show(name, expr):
    lc = laurent_coeffs(expr)
    print(f"  {name}")
    for kk in ('M_tt', 'M_xx', 'M_t', 'M_0'):
        print(f"     {kk:5s}: pole/eps {lc[kk][0]!s:28s} finite {lc[kk][1]}")
    return lc


lab = {'M_tt': 'd_0^2 f', 'M_xx': 'lap f', 'M_t': 'd_0 f', 'M_0': 'f'}
print("== Laurent coefficients (units i kappa^2 k; coefficient of d_0^2 f, lap f, d_0 f, f) ==")
Lder = show("derived (57')", der57)
Lpr57 = show("printed (57)", pr57)
Lpr53 = show("printed (53)", pr53)
LchA = show("chain A = printed (53) + printed (54)", chainA)


def compare(n1, l1, n2, l2):
    same_pole = all(sp.simplify(l1[kk][0] - l2[kk][0]) == 0 for kk in l1)
    same_fin = all(sp.simplify(l1[kk][1] - l2[kk][1]) == 0 for kk in l1)
    print(f"  {n1} vs {n2}: pole parts equal {same_pole}; finite parts equal {same_fin}")
    for kk in l1:
        dp = sp.simplify(l1[kk][0] - l2[kk][0])
        df = sp.expand(sp.simplify(l1[kk][1] - l2[kk][1]))
        if dp != 0 or df != 0:
            print(f"       {lab[kk]:8s}: d(pole) = {dp!s:22s} d(finite) = {df}")


print("== (a)-(d) comparisons ==")
compare("(a) printed (57)", Lpr57, "derived (57')", Lder)
compare("(b) printed (57)", Lpr57, "chain A [printed (53)+(54)]", LchA)
compare("(c) printed (57)", Lpr57, "printed (53)", Lpr53)
compare("(d) printed (53)", Lpr53, "derived (57')", Lder)

print("== (e) a^{D/2} instead of a^2 (a^{D/2-1} instead of a) in the pole terms of the derived kernel ==")
der57_aD2 = (D*(D - 1)/4*(Pc*(aD2Box(f) + (D - 2)*aD21d0(f)) - symln(flat)) - D*(Pc*lap(f) - symln(lap))
             - D*(D - 1)/4*H**2*a**2*f + (D - 4)/(2*(D - 2)*(D - 3))*(D*d0(d0(f)) + (D - 2)*lap(f)))
LaD2 = laurent_coeffs(der57_aD2)
compare("derived with a^{D/2}", LaD2, "derived (57')", Lder)
shift = sp.expand(3*L*flat(f))
lsh = laurent_coeffs(shift)
print("  the finite shift equals +3 ln a d^mu d_mu delta (i.e. +3 ln a [a^2 Box + 2 H a d_0] at D=4):",
      all(sp.simplify(LaD2[kk][1] - Lder[kk][1] - lsh[kk][1]) == 0 for kk in Lder))

print("== (f) which reading of (17)/(52) reproduces the bracket of the printed (53)? ==")
k_, Lam = sp.Symbol('k', positive=True), sp.Symbol('Lambda')
for c3name, q3 in (("-i/2 (derived)", R(-1, 2)), ("-i/4 (printed (17))", R(-1, 4))):
    for t3 in ('etabar', 'eta'):
        for t4 in ('deltabar', 'delta'):
            inp = dict(INPUTS)
            inp['q14'] = dict(INPUTS['q14'], h_hmn=q3)
            con = DV.contractions(inp, Lam, 0, 0)
            A3e, A3u = sp.expand(con['X3'][0]).coeff(Lam), sp.expand(con['X3'][1]).coeff(Lam)
            A4e, A4u = sp.expand(con['X4low'][0]).coeff(Lam), sp.expand(con['X4low'][1]).coeff(Lam)
            if t3 == 'eta':                 # A part of line 3 read as  A3 * eta^{rs} = A3 (etabar - uu)
                A3u = -A3e
            if t4 == 'delta':               # A part of line 4 read as  A4 * delta^s_a  (eta_{ms} lowered)
                A4u = -A4e
            qq = inp['q14']
            S_eta = qq['eta_h2']*sp.expand(con['X1']).coeff(Lam) + qq['eta_hh']*sp.expand(con['X2']).coeff(Lam)
            Qe = S_eta + qq['h_hmn']*A3e + qq['hmr_hrn']*A4e
            Qu = -S_eta + qq['h_hmn']*A3u + qq['hmr_hrn']*A4u
            c_dmu = sp.factor(-Qu)          # coefficient of i k^2 d^mu(Lambda d_mu delta)  [(-iM^2) = i k^2 (Qe lap + d0 Qu d0)]
            c_lap = sp.factor(Qe + Qu)      # coefficient of i k^2 Lambda lap delta
            match = (sp.simplify(c_dmu - (-(D*(D - 1)/4 - D))) == 0 and sp.simplify(c_lap) == 0)
            print(f"  third coeff {c3name:20s} line3 A: {t3:7s} line4 A: {t4:9s} -> "
                  f"-i k^2 [{sp.factor(-c_dmu)}] d^mu(Lam d_mu) + i k^2 [{c_lap}] Lam lap ; printed (53) form: {match}")

print("== (g) finite B/C part of (53) at D = 4 for readings of (52) lines 3, 4 (units i kappa^2 h, h = H^2/16pi^2) ==")
h = sp.Symbol('h')
for c3name, c3p in (("-i/2", R(1, 2)), ("-i/4", R(1, 4))):
    for beta in (2, 1):                        # coefficient of etabar^{rs} in the finite part of line 3
        for x4 in (-2, 2):                     # finite part of line 4: x4 h d^0_a d^s_0  (B: -2, KW07 printed: +2)
            # finite <Q>: X1 = 4h, X2 = -2h, X3 = (2 uu + beta etabar) h, X4^{mn} = -x4 h u^m u^n
            # kernel/(i k^2) = d_mu[Q^{mn} d_n] with Q = (1/8) eta X1 - (1/4) eta X2 - c3p X3 + X4
            Q_eta = R(1, 8)*4*h - R(1, 4)*(-2*h)              # coefficient of eta^{mn}
            Q_ebar = Q_eta - c3p*beta*h                        # eta = etabar - uu
            Q_uu = -Q_eta - c3p*2*h - x4*h
            print(f"  third {c3name}, line-3 etabar coeff {beta}, line-4 finite {x4:+d}h d0d0 -> "
                  f"{sp.simplify(Q_uu)} d_0^2 + {sp.simplify(Q_ebar)} lap")
print("  printed (53): -i kappa^2 (H^2/4pi^2)(1/4) d_0^2 = -i kappa^2 h d_0^2  ->  -h d_0^2 + 0 lap")
