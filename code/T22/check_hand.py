"""check_hand.py -- symbolic verification of the hand derivation in notes/chapters/T22.tex.

Purpose
    The chapter derives by hand (i) closed forms of the half-integer-power coefficients of A, B, C,
    (ii) the 'symbols' of the elementary row structures on monomials, and (iii) the Totals of
    Tables XXI (alpha), XXII (beta1), XXVII (delta) completely and the divergent part of Table XXIII
    (beta2).  This script re-checks every displayed intermediate formula with plain sympy (it does not
    import engine.py, derived.py or printed_inputs.py).
Equations checked: Paper B (32), (46)-(48), (105); the rows of Tables XXI, XXII, XXIII, XXVII.
Method: the hand formulas are typed as sympy expressions and compared with direct evaluation of the
    printed series; the monomial symbols are compared with sympy.integrate/diff on y^s.
Expected result: every line ends in True.   Runtime: a few seconds.
"""
import sympy as sp

D, s, y = sp.symbols("D s y", positive=True)
k = sp.Symbol("k", integer=True, nonnegative=True)
G = sp.gamma
h = 1 - D / 2
ok_all = True


def chk(label, expr):
    global ok_all
    v = sp.simplify(sp.gammasimp(expr)) == 0
    ok_all &= v
    print("%-70s %s" % (label, v))


# (i) half-power coefficients: X_half = N sum_k x_k (4/y)^{D/2-1-k};  hat x_k = x_k / Gamma(D/2-1)
def a_printed(kk):
    if kk == 0:
        return G(D / 2 - 1)
    if kk == 1:
        return G(D / 2 + 1) / (D / 2 - 2)
    n = kk - 1
    return -1 / (n - D / 2 + 2) * G(n + D / 2 + 1) / G(n + 2)


def b_printed(kk):
    return G(D / 2 - 1) if kk == 0 else G(kk - 1 + D / 2) / G(kk + 1)


def c_printed(kk):
    return G(D / 2 - 1) if kk == 0 else -(kk - 1 - D / 2 + 3) * G(kk - 1 + D / 2 - 1) / G(kk + 1)


ahat = lambda kk: G(kk + D / 2) / ((D / 2 - 1 - kk) * sp.factorial(kk) * G(D / 2 - 1))
bhat = lambda kk: G(kk + D / 2 - 1) / (sp.factorial(kk) * G(D / 2 - 1))
chat = lambda kk: (D / 2 - 2 - kk) * G(kk + D / 2 - 2) / (sp.factorial(kk) * G(D / 2 - 1))
for kk in range(5):
    chk("a_%d closed form vs (46)" % kk, ahat(kk) - a_printed(kk) / G(D / 2 - 1))
    chk("b_%d closed form vs (47)" % kk, bhat(kk) - b_printed(kk) / G(D / 2 - 1))
    chk("c_%d closed form vs (48)" % kk, chat(kk) - c_printed(kk) / G(D / 2 - 1))
chk("a1 = D(D-2)/(2(D-4))", ahat(1) - D * (D - 2) / (2 * (D - 4)))
chk("a2 = D(D+2)(D-2)/(8(D-6))", ahat(2) - D * (D + 2) * (D - 2) / (8 * (D - 6)))
chk("b1 = (D-2)/2", bhat(1) - (D - 2) / 2)
chk("c1 = (D-6)/2", chat(1) - (D - 6) / 2)
chk("c2 = (D-8)(D-2)/8", chat(2) - (D - 8) * (D - 2) / 8)
chk("a1 - c1 = 4(D-3)/(D-4)", ahat(1) - chat(1) - 4 * (D - 3) / (D - 4))
chk("a2 - c2 = 2(D-2)(D-3)/(D-6)", ahat(2) - chat(2) - 2 * (D - 2) * (D - 3) / (D - 6))

# (ii) symbols on F = y^h, X = y^s (canonical integrals, no constants)
F, X = y**h, y**s


def Iy(e, n=1):
    for _ in range(n):
        e = sp.integrate(sp.expand_power_base(e), y, conds="none")
    return e


Qs = Iy(F * sp.diff(X, y, 3), 3) - Iy(F * sp.diff(X, y, 2), 2)
q = -h * s * (s - 1) / ((s + h - 2) * (s + h - 1) * (s + h))
chk("Q[y^s] = q(s) y^{s+h}", sp.powsimp(Qs / y**(s + h)) - q)
Js = Iy(sp.diff(F, y) * sp.diff(X, y))
j = h * s / (s + h - 1)
chk("I[F'X'][y^s] = j(s) y^{s+h-1}", sp.powsimp(Js / y**(s + h - 1)) - j)

# (iii) Totals.  Units: F X_half,k = U hat x_k 4^{-2-k} y^{k+2-D}
C1, C2, C3, C4 = 4, 4 * (D - 2) / (D - 3), 4 / (D - 3), 4 * (D - 1) / (D - 3)
qk = lambda kk: q.subs(s, kk + h)
jk = lambda kk: j.subs(s, kk + h)
chk("q_0 = -(D-2)/(8(D-1))", qk(0) + (D - 2) / (8 * (D - 1)))
chk("q_1 = (D-2)(4-D)/(8(D-1)(D-3))", qk(1) - (D - 2) * (4 - D) / (8 * (D - 1) * (D - 3)))
chk("j_0 = -(D-2)^2/(4(D-1))", jk(0) + (D - 2) ** 2 / (4 * (D - 1)))
chk("j_1 = (4-D)/4", jk(1) - (4 - D) / 4)
chk("j_2 = (D-2)(D-6)/(4(3-D))", jk(2) - (D - 2) * (D - 6) / (4 * (3 - D)))
# alpha: f = C4 * 2 [Q(A) - Q(C)]
alpha_Dm2 = C4 * 2 * (ahat(0) - chat(0)) * qk(0) / 16
alpha_Dm3 = C4 * 2 * (ahat(1) - chat(1)) * qk(1) / 64
chk("alpha (1/y)^{D-2} = 0", alpha_Dm2)
chk("alpha (1/y)^{D-3} = -(D-2)/(16(D-3))", alpha_Dm3 + (D - 2) / (16 * (D - 3)))
# beta1: f = C4 [2(D-2)(D-1)(Q(A)-Q(C)) + 8(I[F'A'] - I[F'C'])]
b1_Dm1 = C4 * 8 * (ahat(0) - chat(0)) * jk(0) / 16
b1_Dm2 = C4 * (2 * (D - 2) * (D - 1) * (ahat(0) - chat(0)) * qk(0) / 16 + 8 * (ahat(1) - chat(1)) * jk(1) / 64)
b1_Dm3 = C4 * (2 * (D - 2) * (D - 1) * (ahat(1) - chat(1)) * qk(1) / 64 + 8 * (ahat(2) - chat(2)) * jk(2) / 256)
chk("beta1 (1/y)^{D-1} = 0", b1_Dm1)
chk("beta1 (1/y)^{D-2} = -(D-1)/2", b1_Dm2 + (D - 1) / 2)
chk("beta1 (1/y)^{D-3} = -(D-2)^2(D-1)/(8(D-3))", b1_Dm3 + (D - 2) ** 2 * (D - 1) / (8 * (D - 3)))
# integer part of beta1 at D=4: 8 C4 * [y^1 coefficient of (A-C)_int] * F-prefactor * j(1) ; units H^4/pi^4
n4 = sp.Rational(1, 256)                                     # N^2 at D=4 in units H^4/pi^4
Aint1 = G(D) / G(1 + D / 2) / 4
Cint1 = 2 * G(D - 2) / G(1 + D / 2) / 4
Fpref = G(D / 2 - 1) * 4 ** (D / 2 - 1)
b1_int4 = (8 * C4 * (Aint1 - Cint1) * Fpref * j.subs(s, 1)).subs(D, 4) * n4
chk("beta1 integer-part 1/y at D=4 = +3/4", b1_int4 - sp.Rational(3, 4))
chk("beta1 total 1/y at D=4 = -3/4", sp.limit(sp.gammasimp(b1_Dm3), D, 4) + b1_int4 + sp.Rational(3, 4))
# beta2 divergent part
wA_I = -C2 * (-2 * (D - 1)) + C4 * (-2)
wC_I = C3 * (-2 * (D - 1)) - C4 * (-2)
chk("beta2 weight of I[F'A'] = 8(D-1)", wA_I - 8 * (D - 1))
chk("beta2 weight of I[F'C'] = 0", wC_I)
b2_Dm1 = (wA_I * ahat(0) + wC_I * chat(0)) * jk(0) / 16
b2_Dm2 = (wA_I * ahat(1) + wC_I * chat(1)) * jk(1) / 64 + (C4 - C4) * (-(D - 2) ** 2 * qk(0) - (D - 2) ** 2 / 2) / 16
chk("beta2 (1/y)^{D-1} = -(D-2)^2/8", b2_Dm1 + (D - 2) ** 2 / 8)
chk("beta2 (1/y)^{D-2} = -D(D-1)(D-2)/64", b2_Dm2 + D * (D - 1) * (D - 2) / 64)
# delta: weights of Q(A), Q(B), Q(C)
wA, wB, wC = -C1 - C2 + 2 * C4, 2 * C1, C3 - 2 * C4
chk("delta weights 12/(D-3), 8, (12-8D)/(D-3)", (wA - 12 / (D - 3)) ** 2 + (wB - 8) ** 2 + (wC - (12 - 8 * D) / (D - 3)) ** 2)
chk("delta (1/y)^{D-2} = 0", (wA + wB + wC) * qk(0) / 16)
br = 12 * D * (D - 2) + 8 * (D - 2) * (D - 3) * (D - 4) + (12 - 8 * D) * (D - 6) * (D - 4)
chk("delta bracket = 32(D-1)(D-3)", br - 32 * (D - 1) * (D - 3))
d_Dm3 = (wA * ahat(1) + wB * bhat(1) + wC * chat(1)) * qk(1) / 64
chk("delta (1/y)^{D-3} = -(D-2)/(32(D-3))", d_Dm3 + (D - 2) / (32 * (D - 3)))
print("ALL HAND FORMULAS VERIFIED:", ok_all)
