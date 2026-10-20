"""check_09_seq_recheck.py -- sequential-pass re-check of T09 (written from scratch in the
sequential pass; it imports nothing from the other T09 scripts).

Purpose
  Independent re-check of the T09 results that matter downstream.
  (a) Composition, exact in D: the local part of A (114) = B (147) from the printed A (106)
      and the printed local part of A (113), as polynomials in B = Box/H^2 acting on K delta/a^D.
  (b) Composition at D = 4: the nonlocal part of (114) as 1/24 B applied to the printed
      nonlocal part of A (113) (polynomial algebra in B on the basis L, Z).
  (c) Pointwise test at D = 4, x != x': Box -> H^2 Lop with
      Lop = (4y - y^2) d^2/dy^2 + 4(2 - y) d/dy (A (105), D = 4, y != 0). The nonlocal
      parts of (112), (113), derived (114') must give y^-2, y^-3, y^-4; the printed (114)
      is tested too.
  (d) A (115) = B (148), A (116) = B (149) and B (150) on a generic f(eta, x) with
      symbolic n and D, using Box = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 d_x^2 (A (62); one
      spatial coordinate suffices because the Laplacian commutes with everything here),
      a = -1/(H eta).
Inputs: printed A (62), (105) (pointwise part), (106), (113) [inputs to the composition];
  targets compared only at the end.
Expected: (a) True, (b) True, (c) derived True x3, printed (114) False with residual printed,
  (d) True x3.
Runtime: a few seconds (SymPy only).
"""
import sympy as sp

y, D, n, x = sp.symbols('y D n x')
H = sp.Symbol('H', positive=True)
eta = sp.Symbol('eta', negative=True)   # conformal time, a = -1/(H eta) > 0
B = sp.Symbol('B')  # B = Box/H^2 as a formal commuting symbol

# ---------- (a) local part, exact in D ----------
loc113 = 8/(D-2)*B - 8                       # printed A (113), coefficient of K delta/a^D
loc114 = sp.expand(B/(2*(D-1)*D)*loc113)      # (1/y)^D = 1/(2D(D-1)) B (1/y)^{D-1}, from A (106)
target_loc = 4/((D-2)*(D-1)*D)*B**2 - 4/((D-1)*D)*B   # B (147) form (Box^2/H^4)
print("(a) local part of (114) from (106)+(113) equals 4/((D-2)(D-1)D) B^2 - 4/((D-1)D) B:",
      sp.simplify(loc114 - target_loc) == 0)

# ---------- (b) nonlocal part at D = 4, basis {L, Z}; coefficient of 4^-D ----------
Ls, Zs = sp.symbols('Ls Zs')
nl113 = -2*B**2*Ls + B*(8*Ls - 2*Zs) - 8*Ls + 4*Zs      # printed A (113) nonlocal, times 4^D
nl114 = sp.expand(B/24*nl113)                            # 1/(2*4*3) at D = 4
derived114 = -(sp.Rational(1, 12)*B**3*Ls - B**2*(Ls/3 - Zs/12) + B*(Ls/3 - Zs/6))
printed114 = -(sp.Rational(1, 12)*B**3*Ls + B**2*(Ls/3 - Zs/12) - Ls/3 + Zs/6)
print("(b) 1/24 B (113)_nonlocal equals derived (114'):", sp.expand(nl114 - derived114) == 0)
print("    derived minus printed (114), times 4^D:", sp.expand(derived114 - printed114))

# ---------- (c) pointwise D = 4 ----------
Lg = 4/y*sp.log(y/4)
Z = 4/y


def Lop(f):
    return sp.expand((4*y - y**2)*sp.diff(f, y, 2) + 4*(2 - y)*sp.diff(f, y))


def apply_poly(expr):
    """expr: polynomial in B, Ls, Zs (linear in Ls, Zs) -> function of y."""
    expr = sp.expand(expr)
    out = 0
    for sym, fun in ((Ls, Lg), (Zs, Z)):
        c = sp.Poly(expr.coeff(sym), B)
        for (k,), ck in c.terms():
            g = fun
            for _ in range(k):
                g = Lop(g)
            out += ck*g
    return sp.simplify(out/256)   # 4^-D at D = 4


nl112 = -16*B*Ls + 32*Ls - 16*Zs
for name, ex, pw in (("(112)", nl112, 2), ("(113)", nl113, 3), ("(114') derived", derived114, 4)):
    print("(c) nonlocal %-15s gives y^-%d at x!=x':" % (name, pw), sp.simplify(apply_poly(ex) - y**-pw) == 0)
res = sp.simplify(apply_poly(printed114) - y**-4)
print("(c) printed (114) gives y^-4:", res == 0, "; residual =", sp.factor(res))

# ---------- (d) moving a^n through Box ----------
a = -1/(H*eta)
f = sp.Function('f')(eta, x)


def Box(g):
    return -a**-2*sp.diff(g, eta, 2) - (D-2)*H/a*sp.diff(g, eta) + a**-2*sp.diff(g, x, 2)


d0 = lambda g: sp.diff(g, eta)
lhs115 = Box(a**n*f)
rhs115 = a**n*Box(f) - (n**2 + n*(D-1))*H**2*a**n*f - 2*n*H*a**(n-1)*d0(f)
print("(d) (115):", sp.simplify(sp.expand(lhs115 - rhs115)) == 0)
lhs150 = Box(a**n*d0(f))
rhs150 = a**n*(Box(d0(f)) - n*(n+D-1)*H**2*d0(f) - 2*n*H/a*d0(d0(f)))
print("(d) (150):", sp.simplify(sp.expand(lhs150 - rhs150)) == 0)
lhs116 = Box(Box(a**n*f))
rhs116 = (a**n*Box(Box(f)) - 2*n*(3*n + D - 1)*H**2*a**n*Box(f) - 4*n*H*a**(n-1)*d0(Box(f))
          + 4*n**3*H**3*a**(n-1)*d0(f) + 4*n*(n-1)*H**2*a**(n-2)*sp.diff(f, x, 2)
          + n**2*(n + D - 1)**2*H**4*a**n*f)
print("(d) (116):", sp.simplify(sp.expand(lhs116 - rhs116)) == 0)
