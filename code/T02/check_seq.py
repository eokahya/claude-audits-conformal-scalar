"""check_seq.py -- Task T02, sequential pass: independent re-checks that do not use the two-term recursions.

Purpose
    The sequential pass of the audit re-checks T02 with the corrected inputs of the earlier tasks (ledger: T01 only;
    no T01 entry changes a T02 input).  This script re-checks the central T02 statements by routes that differ from
    check_series.py / check_verifier.py:

    (a) Direct substitution.  The printed series A (48), A (49) and A (50) (with iDelta_cf -> F), truncated after K
        terms, are inserted into L - mu, with L = (z - z^2) d_z^2 + D (1/2 - z) d_z (the y-form of Box/H^2), by
        explicit differentiation of z^p P(z) + Q(z), p = 1 - D/2 symbolic.  The recursion formulas are NOT used.
        Expected: every coefficient below the truncation order vanishes for symbolic D; for A the analytic tower
        gives the constant source (D-1) Gamma(D-1)/Gamma(D/2) = (D-1) k/N of Box k ln(aa').
    (b) Negative controls: KW07's printed first coefficient Gamma(D/2-1)/(D/2-1) in A, and F with the B mass
        removed from the series (the series alone, without F) must fail.
    (c) Frame consistency with the T01 corrected output (5): with phi = a^(1-D/2) phi~, the T01 physical operator
        d_mu(a^(D-2) eta^{mu nu} d_nu .) - (1/4) D (D-2) H^2 a^D acting on a^(1-D/2) g(eta, x) equals
        a^(D/2-1) d^2 g (symbolic D, one spatial coordinate suffices for the Laplacian term).  Hence
        <phi phi'> = (aa')^(1-D/2) <phi~ phi~'> = F(y): the rescaled propagator (aa')^(D/2-1) F of A (63) and the
        physical-frame F of A (34) are the same object in the two frames of T01.
    (d) A (63) as an identity of functions at random complex points with the i delta prescription, written directly
        from A (33) and A (63) (D = 4.3, 3.7), and the delta coefficient i a^(2-D) / i of the two lines of the rule
        obtained from the kink formula with the leading coefficient (symbolic D).

Equations checked
    A (48)-(50) [= B (46)-(48)] against A (43) with (38)-(40); A (63) [= B (32), (58)]; B (60); T01 output (5).
Method
    SymPy (symbolic D) for (a)-(c); mpmath (30 digits) at two sample points for (d).
Expected result
    All lines print True; the negative controls print False.
Runtime
    about 10 s (single process, small sizes).
"""
import sympy as sp
import mpmath as mp

D, z, eta, x, H = sp.symbols('D z eta x H', positive=True)
G = sp.gamma
p = 1 - D/2
K = 5  # number of terms kept in each tower


def L_mu(P, Q, mu):
    """(L - mu)[z^p P + Q] = z^(p-1) R1 + R2; returns (R1, R2) as polynomials (explicit differentiation)."""
    w = z**p
    f1 = w*P
    expr1 = (z - z**2)*sp.diff(f1, z, 2) + D*(sp.Rational(1, 2) - z)*sp.diff(f1, z) - mu*f1
    R1 = sp.expand(sp.powsimp(sp.expand(expr1/z**(p - 1)), force=True))
    expr2 = (z - z**2)*sp.diff(Q, z, 2) + D*(sp.Rational(1, 2) - z)*sp.diff(Q, z) - mu*Q
    R2 = sp.expand(expr2)
    return R1, R2


def coeffs_vanish(R, upto, src=0):
    ok = True
    poly = sp.Poly(R, z)
    for j in range(upto):
        c = poly.coeff_monomial(z**j)
        if j == 0:
            c = c - src
        c = sp.simplify(sp.gammasimp(sp.expand_func(c)))
        if c != 0:
            ok = False
    return ok


def series(kind, c0=None):
    if kind == 'A':
        c0 = G(D/2 - 1) if c0 is None else c0
        P = c0 + G(D/2 + 1)/(D/2 - 2)*z - sum(G(n + D/2 + 1)/((n - D/2 + 2)*G(n + 2))*z**(n + 1) for n in range(1, K))
        Q = -sp.pi*sp.cot(sp.pi*D/2)*G(D - 1)/G(D/2) + sum(G(n + D - 1)/(n*G(n + D/2))*z**n for n in range(1, K))
        return P, Q, 0
    if kind == 'B':
        c0 = G(D/2 - 1) if c0 is None else c0
        P = c0 + sum(G(n + D/2)/G(n + 2)*z**(n + 1) for n in range(K))
        Q = -sum(G(n + D - 2)/G(n + D/2)*z**n for n in range(K))
        return P, Q, D - 2
    if kind == 'C':
        c0 = G(D/2 - 1) if c0 is None else c0
        P = c0 - sum((n - D/2 + 3)*G(n + D/2 - 1)/G(n + 2)*z**(n + 1) for n in range(K))
        Q = sum((n + 1)*G(n + D - 3)/G(n + D/2)*z**n for n in range(K))
        return P, Q, 2*(D - 3)


print('(a) direct substitution of the truncated printed series (symbolic D, K = %d)' % K)
srcA = (D - 1)*G(D - 1)/G(D/2)
for kind in 'ABC':
    P, Q, mu = series(kind)
    R1, R2 = L_mu(P, Q, mu)
    ok1 = coeffs_vanish(R1, K)          # non-analytic tower: orders z^(p-1) ... z^(p-1+K-1)
    ok2 = coeffs_vanish(R2, K - 1, src=(srcA if kind == 'A' else 0))   # analytic tower
    print(f'    {kind}: non-analytic tower closes: {ok1};  analytic tower closes'
          f'{" with source (D-1)Gamma(D-1)/Gamma(D/2)" if kind == "A" else ""}: {ok2}')

print('(b) negative controls (expected False)')
P, Q, mu = series('A', c0=G(D/2 - 1)/(D/2 - 1))
R1, _ = L_mu(P, Q, mu)
print('    A with KW07 printed first coefficient: non-analytic tower closes:', coeffs_vanish(R1, K))
P, Q, mu = series('B', c0=0)
R1, _ = L_mu(P, Q, mu)
print('    B without the F term (series alone): non-analytic tower closes:', coeffs_vanish(R1, K))
P, Q, mu = series('B')
R1, _ = L_mu(P, Q, 0)
print('    B series with mu = 0 instead of (D-2): closes:', coeffs_vanish(R1, K))

print('(c) frame consistency with T01 output (5)')
a = -1/(H*eta)
g = sp.Function('g')(eta, x)
phys = sp.diff(-a**(D - 2)*sp.diff(a**(1 - D/2)*g, eta), eta) + a**(D - 2)*sp.diff(a**(1 - D/2)*g, x, 2) \
    - sp.Rational(1, 4)*D*(D - 2)*H**2*a**D*a**(1 - D/2)*g
resc = a**(D/2 - 1)*(-sp.diff(g, eta, 2) + sp.diff(g, x, 2))
print('    d(a^(D-2) d(a^(1-D/2) g)) - D(D-2)/4 H^2 a^D a^(1-D/2) g = a^(D/2-1) d^2 g :',
      sp.simplify(sp.powsimp(sp.expand((phys - resc)/a**(D/2 - 1)), force=True)) == 0)

print('(d) A (63) at random complex points, and the delta coefficients')
mp.mp.dps = 30
ok = True
for Dv, (et, etp, r, dl) in [('4.3', ('-0.7', '-1.9', '0.83', '1e-3')), ('3.7', ('-2.2', '-0.4', '1.7', '2e-2'))]:
    Dv, et, etp, r, dl = [mp.mpf(v) for v in (Dv, et, etp, r, dl)]   # timelike (Re X < 0) sample points
    Hv = mp.mpf('1.3')
    av, apv = -1/(Hv*et), -1/(Hv*etp)
    X = r**2 - (abs(et - etp) - mp.mpc(0, 1)*dl)**2
    y = av*apv*Hv**2*X
    lhs = mp.gamma(Dv/2 - 1)/(4*mp.pi)**(Dv/2)*(4/X)**(Dv/2 - 1)
    F = Hv**(Dv - 2)/(4*mp.pi)**(Dv/2)*mp.gamma(Dv/2 - 1)*(4/y)**(Dv/2 - 1)
    rhs = (av*apv)**(Dv/2 - 1)*F
    flat = mp.gamma(Dv/2 - 1)/(4*mp.pi**(Dv/2))*X**(1 - Dv/2)
    ok = ok and abs(lhs/rhs - 1) < 1e-25 and abs(lhs/flat - 1) < 1e-25
print('    A (63): Gamma(D/2-1)/(4pi)^(D/2) (4/Dx^2)^(D/2-1) = (aa\')^(D/2-1) F(y) = B (175):', ok)
# kink formula: [d0 d0' G]_sing = -2 dG/du|_{u=0} delta(Delta eta);  G = c0 N (4/y)^(D/2-1) f(eta,eta')
r_, dl_, A_, f_ = sp.symbols('r delta a f', positive=True)
Nn = H**(D - 2)/(4*sp.pi)**(D/2)
u = sp.Symbol('u')
yy = A_**2*H**2*(r_**2 - (u - sp.I*dl_)**2)
Gs = G(D/2 - 1)*Nn*(4/yy)**(D/2 - 1)*f_
S = (-2*sp.diff(Gs, u)).subs(u, 0)
# nascent delta: integral over R^(D-1) of delta (r^2+delta^2)^(-D/2) -> pi^(D/2)/Gamma(D/2)
S_red = sp.simplify(S*(r_**2 + dl_**2)**(D/2)/dl_)
coef = sp.simplify(sp.gammasimp(S_red*sp.pi**(D/2)/G(D/2)))
print('    coefficient of delta^D from d0 d0\' on Gamma(D/2-1) N (4/y)^(D/2-1) f :', coef,
      '; = i a^(2-D) f:', sp.simplify(coef - sp.I*A_**(2 - D)*f_) == 0,
      '; with f = (aa\')^(D/2-1) -> a^(D-2): i :', sp.simplify(coef.subs(f_, A_**(D - 2)) - sp.I) == 0)
