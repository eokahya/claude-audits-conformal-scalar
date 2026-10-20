"""check_identities.py -- symbolic checks of the operator identities used in the T31 derivation.

Purpose / equations checked
    (a) Paper C (45)-(46) in explicit conformal coordinates with the Box of (12) and the y of (13)
        (delta -> 0, spacelike or timelike, x' at the origin):
            Box ln(y/4) = H^2 (4/y - 3),
            Box [ (1/2) ln^2(y/4) - ln(y/4) ] = H^2 ( 4 ln(y/4)/y - 3 ln(y/4) + 2 ).
    (b) Paper C (47) from (12) with a = -1/(H eta):  Box/H^2 = -[a^2 d_a^2 + 4 a d_a + k^2/(a^2 H^2)]
        on F(a) e^{i k.x}.
    (c) The rule used for every row (chapter, Eq. (T31.Drule)):
            Dop[a^n P(ln a)] = -a^n [ n(n+3) P + (2n+3) P' + P'' ],   Dop = Box/H^2 at k = 0,
        and its consequences Dop^N[a^-1] = 2^N a^-1,
            Dop^N[(3 - ln a)/a] = 2^N (3 + N/2 - ln a)/a,
        hence the closed formula for a row alpha ln x/x + beta/x with (aa')^2(a^2+a'^2) H^4 (Box/H^2)^N:
            w 2^N a [ -alpha ln a + (3 + N/2) alpha - beta ].
Expected result: every residual 0.
Runtime: about 5 s.
"""
import sympy as sp

H = sp.Symbol('H', positive=True)
eta, etap, r = sp.symbols('eta etap r', real=True)
av = -1/(H*eta)
apv = -1/(H*etap)
y = av*apv*H**2*(r**2 - (eta - etap)**2)


def box(f):
    """Paper C (12) on a function of (eta, r): a^-2 [-d_eta^2 - 2 a H d_eta + d_r^2 + (2/r) d_r]"""
    lap = sp.diff(f, r, 2) + 2*sp.diff(f, r)/r
    return (-sp.diff(f, eta, 2) - 2*av*H*sp.diff(f, eta) + lap)/av**2


ok = True


def rep(label, expr):
    global ok
    z = sp.simplify(expr)
    ok &= (z == 0)
    print(f"  {label:60s} residual: {z}")


print("(a) identities (45)-(46)")
Ly = sp.log(y/4)
rep("Box ln(y/4) - H^2 (4/y - 3)", box(Ly) - H**2*(4/y - 3))
rep("Box[ln^2/2 - ln] - H^2 (4 ln/y - 3 ln + 2)", box(Ly**2/2 - Ly) - H**2*(4*Ly/y - 3*Ly + 2))

print("(b) operator (47)")
a, k = sp.symbols('a k', positive=True)
F = sp.Function('F')
x1 = sp.Symbol('x1', real=True)
# act with (12) on F(a(eta)) e^{i k x1}, then express through a
G = F(av)*sp.exp(sp.I*k*x1)
boxG = (-sp.diff(G, eta, 2) - 2*av*H*sp.diff(G, eta) + sp.diff(G, x1, 2))/av**2
target = -(a**2*sp.diff(F(a), a, 2) + 4*a*sp.diff(F(a), a) + k**2/(a**2*H**2)*F(a))*H**2*sp.exp(sp.I*k*x1)
boxG_a = sp.simplify(boxG.subs(eta, -1/(H*a)).doit())
rep("Box[F(a) e^{ikx}] - H^2 (47)", sp.simplify(boxG_a - target))

print("(c) Dop on a^n P(ln a)")
L = sp.Symbol('L')
n = sp.Symbol('n')
P = sp.Function('P')
aa = sp.Symbol('a', positive=True)
f = aa**n*P(sp.log(aa))
Df = -(aa**2*sp.diff(f, aa, 2) + 4*aa*sp.diff(f, aa))
rule = -aa**n*(n*(n + 3)*P(sp.log(aa)) + (2*n + 3)*sp.Subs(sp.diff(P(L), L), L, sp.log(aa)).doit()
               + sp.Subs(sp.diff(P(L), L, 2), L, sp.log(aa)).doit())
rep("Dop[a^n P(ln a)] - rule", sp.simplify(Df - rule))


def Dop(e):
    return sp.expand(-(aa**2*sp.diff(e, aa, 2) + 4*aa*sp.diff(e, aa)))


for N in range(0, 6):
    e1 = 1/aa
    e2 = (3 - sp.log(aa))/aa
    for _ in range(N):
        e1 = Dop(e1)
        e2 = Dop(e2)
    rep(f"Dop^{N}[1/a] - 2^{N}/a", e1 - 2**N/aa)
    rep(f"Dop^{N}[(3-ln a)/a] - 2^{N}(3+{N}/2-ln a)/a", e2 - 2**N*(3 + sp.Rational(N, 2) - sp.log(aa))/aa)

# closed formula for a (aa')^2(a^2+a'^2) row: a^2 Dop^N[alpha (3 - ln a)/a + beta (-1/a)] (K = 2 piece)
al, be, w = sp.symbols('alpha beta w')
for N in range(0, 4):
    e = al*(3 - sp.log(aa))/aa - be/aa
    for _ in range(N):
        e = Dop(e)
    val = sp.expand(w*aa**2*e)
    cf = w*2**N*aa*(-al*sp.log(aa) + (3 + sp.Rational(N, 2))*al - be)
    rep(f"closed formula, N={N}", val - cf)

print("ALL IDENTITIES VERIFIED" if ok else "SOME IDENTITY FAILED")
