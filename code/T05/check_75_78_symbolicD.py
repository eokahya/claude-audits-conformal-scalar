"""check_75_78_symbolicD.py -- symbolic-D check of (A.75)-(A.79) and Table V.

Purpose
    Verify, with D, p, q symbolic, the spatial specialization of (74):
      (77) first line, (77) last line as printed [8(D^2-1)] and corrected
      [4(D^2-1)], (78), the identity (79), and the Table V row functions.

Method
    Only spatial derivatives occur, so a, a', H and deta are constants:
    y = c (r^2 - t^2), c = a a' H^2, r = |dx| in D-1 spatial dimensions.
    For a function g(y) the spatial Laplacian is
        Lap g = 4 c^2 r^2 g'' + 2 c (D-1) g' = 4 c (y + c t^2) g'' + 2 c (D-1) g'
    (radial Laplacian g_rr + (D-2)/r g_r), analytic in D; grad.grad' = -Lap.
    F = y^p, A = y^q.  Every function that occurs is a finite sum
    sum_k C_k y^(e0 + k) with symbolic coefficients C_k (class Ser below);
    I acts as I[y^s] = y^(s+1)/(s+1) (no constants).  Identities are reduced to
    the coefficient list, each coefficient is simplified with sympy.
    The radial formula itself is checked against an explicit Cartesian
    Laplacian at D = 4, 5, 6.

Expected result
    (77) line 1, (77) with 4(D^2-1), (78), (79), Table V: residual 0.
    (77) as printed with 8(D^2-1): residual = -4(D^2-1) c^2 {I[F'A'']+I^2[F'A''']} != 0.

Runtime
    a few seconds.
"""
import sympy as sp

D, p, q, c, t, s = sp.symbols('D p q c t s')


class Ser:
    """sum_k C[k] * y**(e0 + k); e0 symbolic, k integer."""
    def __init__(self, e0, C=None):
        self.e0 = e0; self.C = {k: v for k, v in (C or {}).items()}
    def __add__(self, o):
        assert sp.simplify(self.e0 - o.e0) == 0
        C = dict(self.C)
        for k, v in o.C.items(): C[k] = C.get(k, 0) + v
        return Ser(self.e0, C)
    def __rmul__(self, a):
        return Ser(self.e0, {k: a * v for k, v in self.C.items()})
    def __sub__(self, o):
        return self + (-1) * o
    def d(self):          # d/dy
        return Ser(self.e0, {k - 1: v * (self.e0 + k) for k, v in self.C.items()})
    def ymul(self):       # multiply by y
        return Ser(self.e0, {k + 1: v for k, v in self.C.items()})
    def I(self, n=1):     # power-law antiderivative
        out = self
        for _ in range(n):
            out = Ser(out.e0, {k + 1: v / (out.e0 + k + 1) for k, v in out.C.items()})
        return out
    def simplify(self):
        C = {k: sp.factor(sp.simplify(v)) for k, v in self.C.items()}
        return {k: v for k, v in C.items() if v != 0}


def Lap(g):
    gpp = g.d().d()
    return 4 * c * (gpp.ymul() + (c * t**2) * gpp) + (2 * c * (D - 1)) * g.d()


def ff(x, n):
    out = sp.Integer(1)
    for j in range(n): out *= (x - j)
    return out

e0 = p + q
FA = lambda n: Ser(e0, {-n: ff(q, n)})           # F A^(n)
FpA = lambda n: Ser(e0, {-1 - n: p * ff(q, n)})  # F' A^(n)
A = Ser(q, {0: 1})
LapLapA = Lap(Lap(A))                               # base q
LHS = Ser(e0, {k: v for k, v in LapLapA.C.items()})  # times F = y^p -> base p+q

I4 = FA(4).I(4)
J12 = FpA(2).I(1); J23 = FpA(3).I(2); J13 = FpA(3).I(1); J33 = FpA(3).I(3)
r2J13 = (1 / c) * J13.ymul() + (t**2) * J13      # r^2 I[F'A''']

res = {}
rhs77 = Lap(Lap(I4)) + (4 * (D**2 - 1) * c**2) * (J12 + J23) + (16 * (D + 1) * c**3) * r2J13
res['(77) first line (coefficient 4(D^2-1))'] = (LHS - rhs77).simplify()
rhs77p = Lap(Lap(I4)) + (8 * (D**2 - 1) * c**2) * (J12 + J23) + (16 * (D + 1) * c**3) * r2J13
res['(77) last line as printed, 8(D^2-1)'] = (LHS - rhs77p).simplify()
res['   printed residual + 4(D^2-1)c^2(J12+J23)'] = (LHS - rhs77p + (4 * (D**2 - 1) * c**2) * (J12 + J23)).simplify()
rhs78 = Lap(Lap(I4)) + (4 * (D**2 - 1) * c**2) * (J12 - J23) + (4 * (D + 1) * c) * Lap(J33)
res['(78)'] = (LHS - rhs78).simplify()
# variant: (78) rebuilt from the printed 8(D^2-1) of (77): 8(D^2-1)I[F'A''] only
rhs78v = Lap(Lap(I4)) + (8 * (D**2 - 1) * c**2) * J12 + (4 * (D + 1) * c) * Lap(J33)
res['(78) rebuilt from printed 8(D^2-1) [should fail]'] = (LHS - rhs78v).simplify()
f = Ser(s, {0: 1})
res['(79) for f = y^s'] = ((f.ymul() + (c * t**2) * f)   # c r^2 f = (y + c t^2) f
                           - ((-(D - 1) / sp.Integer(2)) * f.I() + (1 / (4 * c)) * Lap(f.I(2)))).simplify()
# Table V: zeta = Lap^2 on I4, gamma1 = (aa')^2 H^4 = c^2, eps1 = aa'H^2 Lap = c Lap
fg1 = (4 * (D**2 - 1)) * (J12 - J23); fe1 = (4 * (D + 1)) * J33; fz = I4
res['Table V rows (zeta: I4, gamma1, eps1)'] = (LHS - (Lap(Lap(fz)) + c**2 * fg1 + c * Lap(fe1))).simplify()

for k, v in res.items():
    print('%-52s residual coefficients = %s' % (k, v if v else 0))
assert res['(77) first line (coefficient 4(D^2-1))'] == {}
assert res['(78)'] == {} and res['(79) for f = y^s'] == {} and res['Table V rows (zeta: I4, gamma1, eps1)'] == {}
assert res['   printed residual + 4(D^2-1)c^2(J12+J23)'] == {}
assert res['(77) last line as printed, 8(D^2-1)'] != {} and res['(78) rebuilt from printed 8(D^2-1) [should fail]'] != {}

# radial Laplacian formula vs explicit Cartesian coordinates
Y = sp.Symbol('Y')
for Dn in (4, 5, 6):
    xs = sp.symbols('u1:%d' % Dn)
    yexpr = c * (sum(u**2 for u in xs) - t**2)
    e = sp.Rational(-3, 7)
    G = yexpr**e
    cart = sum(sp.diff(G, u, 2) for u in xs)
    g = Ser(e, {0: 1}); L = Lap(g)
    rad = sum(v.subs(D, Dn) * yexpr**(e + k) for k, v in L.C.items())
    pt = {u: sp.Rational(k + 2, 5) for k, u in enumerate(xs)}; pt.update({c: sp.Rational(3, 2), t: sp.Rational(1, 3)})
    diff = sp.N((cart - rad).subs(pt), 30)
    print('radial-Laplacian formula vs Cartesian, D=%d: difference = %s' % (Dn, diff))
    assert abs(diff) < 1e-25
print('PASS: (77) line 1, (78), (79), Table V hold for symbolic D,p,q; printed 8(D^2-1) in (77) does not.')
