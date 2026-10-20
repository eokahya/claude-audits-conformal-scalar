"""check_localization_A114.py -- key check 2 (Papers A, B): the localization formula (A.114) = (B.147) is wrong.

Paper A = arXiv:1409.7753, Eqs. (112)-(114); Paper B = arXiv:1704.05880, Eqs. (145)-(147).  Finding S4.

Background.  The power (1/y)^D is too singular at y = 0 to be a distribution in D = 4.  Papers A and B write it as
derivatives of integrable functions plus a local (delta-function) part,
    (1/y)^D = [local part ~ delta^D(x - x')/(D - 4)] + 4^-D Q(B; L, Z) + O(D - 4),
with B = Box/H^2 (de Sitter d'Alembertian), L = (4/y) ln(y/4), Z = 4/y; (A.112) and (A.113) do the same for (1/y)^{D-2}
and (1/y)^{D-1}.  Away from coincidence (y != 0) the local part vanishes, so at D = 4 the nonlocal part alone must
reproduce y^-4 POINTWISE.  On functions of y, at D = 4,
    B f(y) = (4y - y^2) f'' + 4 (2 - y) f' .
The test needs nothing but this formula.

Printed (A.114) = (B.147), nonlocal part:   Q = -{ (1/12) B^3 L + B^2 [L/3 - Z/12] - L/3 + Z/6 }
Corrected (T09):                            Q = -{ (1/12) B^3 L - B^2 [L/3 - Z/12] + B [L/3 - Z/6] }
The corrected form is (1/24) B times the nonlocal part of (A.113), because B (1/y)^{D-1} = 2D(D-1) (1/y)^D exactly.

Consequences (not recomputed here): A's Table IV used the printed form without its last B, which shifts rows R3, R4,
R7, R8; Paper C's Table VIII Total a[-ln(a)/40 + 9/80] is entirely this artifact.
Audit code: ../T09/check_04_pointwise_D4.py (also ../T09/check_07_independent.py, ../T12/, ../G02/).
Runtime: about 1 s (sympy, mpmath).  Each output line states a claim of the audit; PASS means it is reproduced.
"""
import sympy as sp
import mpmath as mp

y, Dim = sp.symbols('y D', positive=True)
b, Lg, Zs = sp.symbols('b Lg Zs')                    # formal symbols: b = Box/H^2, Lg = L, Zs = Z
FUN = {Lg: 4/y*sp.log(y/4), Zs: 4/y}
ok_all = True

def report(ok, text):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(('PASS  ' if ok else 'FAIL  ') + text)

def box(f, D=4):
    """de Sitter Box/H^2 acting on a function of y, in D dimensions."""
    return (4*y - y**2)*sp.diff(f, y, 2) + D*(2 - y)*sp.diff(f, y)

def evaluate(Q):
    """4^-4 Q(B; L, Z) at D = 4 as an explicit function of y (B applied k times for the b^k terms)."""
    Q, tot = sp.expand(Q), 0
    for sym, f in FUN.items():
        coeffs = sp.Poly(Q.coeff(sym), b).all_coeffs()[::-1]     # coefficient of b^0, b^1, ...
        for c in coeffs:
            tot += c*f
            f = sp.expand(box(f))
    return sp.simplify(tot/4**4)

FORMS = {  # name: (nonlocal part Q, power p that it must reproduce at D = 4)
    'printed (A.112) = (B.145)': (-16*b*Lg + 32*Lg - 16*Zs, 2),
    'printed (A.113) = (B.146)': (-2*b**2*Lg + b*(8*Lg - 2*Zs) - 8*Lg + 4*Zs, 3),
    'printed (A.114) = (B.147)': (-(sp.Rational(1, 12)*b**3*Lg + b**2*(Lg/3 - Zs/12) - Lg/3 + Zs/6), 4),
    'corrected (A.114\')       ': (-(sp.Rational(1, 12)*b**3*Lg - b**2*(Lg/3 - Zs/12) + b*(Lg/3 - Zs/6)), 4)}

print('Pointwise test at D = 4, y != 0: does 4^-4 Q(B; L, Z) equal (1/y)^p ?')
res = {}
for name, (Q, p) in FORMS.items():
    res[name] = sp.simplify(evaluate(Q) - y**-p)
    print(f'   {name} -> (1/y)^{p}:  residual = {res[name]}')
report(res['printed (A.112) = (B.145)'] == 0 and res['printed (A.113) = (B.146)'] == 0,
       'the printed (A.112) and (A.113) pass the test (so the test is fair)')
r114 = res['printed (A.114) = (B.147)']
target = (y**2*(15 - 10*sp.log(y/4)) + 56*y + 128)/(384*y**3)
report(r114 != 0 and sp.simplify(r114 - target) == 0,
       '[S4] the printed (A.114) = (B.147) FAILS: residual = [y^2 (15 - 10 ln(y/4)) + 56 y + 128]/(384 y^3)')
ratio = sp.simplify((r114 + y**-4)*y**4)
report(sp.diff(ratio, y) != 0, 'the printed form is not even proportional to y^-4 (it has ln y terms), and a local '
       'term (delta function) cannot remove a residual at y != 0')
report(res['corrected (A.114\')       '] == 0, 'the corrected (A.114\') reproduces y^-4 exactly')

# why the corrected form is right: B (1/y)^(D-1) = 2D(D-1) (1/y)^D for y != 0, exactly in D
ident = sp.simplify(box(y**(1 - Dim), Dim) - 2*Dim*(Dim - 1)*y**(-Dim))
report(ident == 0, 'exactly in D: Box/H^2 (1/y)^(D-1) = 2D(D-1) (1/y)^D, i.e. (1/y)^4 = (1/24) B (1/y)^3 at D = 4')
Q113, Q114c = FORMS['printed (A.113) = (B.146)'][0], FORMS['corrected (A.114\')       '][0]
Q114p = FORMS['printed (A.114) = (B.147)'][0]
report(sp.expand(Q114c - b*Q113/24) == 0 and sp.expand(Q114p - b*Q113/24) != 0,
       'corrected (A.114\') = (1/24) B x [nonlocal part of (A.113)]; the printed (A.114) is not')

# independent numerical route: mpmath differentiation of the nested functions (no sympy calculus)
mp.mp.dps = 30
fL, fZ = (lambda t: 4/t*mp.log(t/4)), (lambda t: 4/t)
boxn = lambda fn: (lambda t: (4*t - t**2)*mp.diff(fn, t, 2) + 4*(2 - t)*mp.diff(fn, t))

def evaln(Q, t):
    Q, tot = sp.expand(Q), mp.mpf(0)
    for sym, fn in ((Lg, fL), (Zs, fZ)):
        for c in sp.Poly(Q.coeff(sym), b).all_coeffs()[::-1]:
            tot += mp.mpf(sp.Rational(c).p)/sp.Rational(c).q*fn(t)
            fn = boxn(fn)
    return tot/4**4

print('Independent numerical check (mpmath, 30 digits): relative deviation from y^-4 at y = 0.37, 1.9, 3.3, 7.5')
dev = {}
for name in ('printed (A.114) = (B.147)', 'corrected (A.114\')       '):
    dev[name] = [abs(evaln(FORMS[name][0], mp.mpf(t))*mp.mpf(t)**4 - 1) for t in ('0.37', '1.9', '3.3', '7.5')]
    print(f'   {name}: ' + ', '.join(mp.nstr(v, 3) for v in dev[name]))
report(max(dev['corrected (A.114\')       ']) < 1e-20 and min(dev['printed (A.114) = (B.147)']) > 1e-2,
       'numerically: corrected form = y^-4 to round-off; the printed form is off by more than 1 % at every point')
print('ALL CHECKS PASS' if ok_all else 'NOT ALL CHECKS PASS')
