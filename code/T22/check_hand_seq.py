"""check_hand_seq.py -- checks of the hand steps of the T22 sequential pass (chapter Sec. 'By hand').

Purpose / equations checked
  (a) Table XXIII with the corrected rows: (3A) f = -2(D-1) I[F'X'] (printed = T21 derived), (4A) f = -2 I[F'X']
      (T21 derived, T21:R56).  Header weights: I[F'A'] gets 2(D-1)C2 - 2C4 = 8(D-1), I[F'C'] gets
      -2(D-1)C3 + 2C4 = 0, hence f_beta2 = 8(D-1) I[F'A'] exactly (compared with corrected_rows R2).
  (b) Its Total by hand: (1/y)^{D-1}: 8(D-1) j0/16 = -(D-2)^2/8; (1/y)^{D-2}: 8(D-1) a1 j1/64 = -D(D-1)(D-2)/64;
      y^{3-D}: 8(D-1) a2 j2/256 = -D(D-1)(D+2)(D-2)^2/(1024(D-3)) -> -9/32 at D=4; integer family n=1:
      8(D-1) * 4N * N * a1int * j(1) / y with a1int(4) = 3/4 -> +9/32 H^4/pi^4 /y.  Sum at D=4: 0, no ln.
      j(s) = h s/(s+h-1), h = 1-D/2; a_k: closed forms of the first draft (check_hand.py).
  (c) Table XXI with the corrected rows: no label of R2 has an alpha part, so f_alpha = 0 exactly.
Method: sympy; (a), (c) against the engine (corrected_rows.py).   Expected: all True.   Runtime: ~1 min.
"""
import sympy as sp
import corrected_rows as cr
from engine import evaluate, prop, F_fn, to_expr, D, y, Xf, Ff, Iop, toK

R = sp.Rational
h = 1 - D / 2
res = []

# (a)
X, F = Xf(y), Ff(y)
K1 = Iop(sp.Derivative(F, y) * sp.Derivative(X, y), 1)
wA = sp.simplify(2 * (D - 1) * cr.CVAL[cr.C2] - 2 * cr.CVAL[cr.C4])
wC = sp.simplify(-2 * (D - 1) * cr.CVAL[cr.C3] + 2 * cr.CVAL[cr.C4])
res.append(("weight of I[F'A'] = 8(D-1)", sp.simplify(wA - 8 * (D - 1)) == 0))
res.append(("weight of I[F'C'] = 0", wC == 0))
fb = cr.totals("R2")["beta2"]
ref = evaluate(K1, prop("A"), F_fn(), {}).scale(toK(8 * (D - 1)))
dd = fb - ref
res.append(("R2 f_beta2 == 8(D-1) I[F'A'] (all orders)", all(sp.simplify(to_expr(v)) == 0 for v in dd.t.values())))

# (b)
j = lambda s: h * s / (s + h - 1)
a = lambda k: sp.gamma(k + D / 2) / ((D / 2 - 1 - k) * sp.factorial(k) * sp.gamma(D / 2 - 1))
c1 = sp.simplify(8 * (D - 1) * a(0) * j(h) / 16)
c2 = sp.simplify(8 * (D - 1) * sp.gammasimp(a(1)) * j(1 + h) / 64)
a3 = sp.simplify(8 * (D - 1) * sp.gammasimp(a(2)) * j(2 + h) / 256)
res.append(("(1/y)^{D-1} = -(D-2)^2/8", sp.simplify(c1 + (D - 2)**2 / 8) == 0))
res.append(("(1/y)^{D-2} = -D(D-1)(D-2)/64", sp.simplify(c2 + D * (D - 1) * (D - 2) / 64) == 0))
res.append(("a3 = -D(D-1)(D+2)(D-2)^2/(1024(D-3))", sp.simplify(a3 + D * (D - 1) * (D + 2) * (D - 2)**2 / (1024 * (D - 3))) == 0))
a3_4 = sp.limit(a3, D, 4)
a1int4 = sp.gamma(1 + 3) / (1 * sp.gamma(1 + 2) * 4)     # (1/n) Gamma(n+D-1)/(Gamma(n+D/2) 4^n), n=1, D=4
N2 = R(1, 256)                                           # N^2 = H^4/(256 pi^4) at D=4
b_part = 8 * 3 * 4 * a1int4 * 1 * N2                    # 8(D-1) * (F prefactor 4N) * N * a1int * j(1)
res.append(("a3(4) = -9/32", a3_4 == R(-9, 32)))
res.append(("integer part = +9/32", sp.nsimplify(b_part) == R(9, 32)))
t = cr.totals("R2")["beta2"]
res.append(("engine: R2 b1 slot of beta2 = (D-1)/(2D)", sp.simplify(to_expr(t.coeff(-1, 1)) - (D - 1) / (2 * D)) == 0))

# (c)
rows = cr.build("R2")
res.append(("no alpha row in any R2 label", all("alpha" not in r or all(sp.simplify(to_expr(v)) == 0 for v in r["alpha"].t.values()) for r in rows.values())))

for name, ok in res:
    print("%-55s %s" % (name, ok))
print("ALL TRUE:", all(ok for _, ok in res))
