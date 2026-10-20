"""check_series.py -- Task T02: the scalar propagator series A (48)-(50) [= B (46)-(48) = KW07 (I.14), (I.26)-(I.28)]
solve the propagator equations A (43) with the operators A (38)-(40), for general D.

Purpose
    Independent code check of the analytic statements of Sec. "The A, B, C series" of chapter T02.

Equations checked
    Away from coincidence, with z = y/4 and Box f(y) = H^2 L0[f],  L0 = (z - z^2) d_z^2 + D(1/2 - z) d_z:
      A:  L0[A/N] = (D-1) Gamma(D-1)/Gamma(D/2)        (because Box k ln(aa') = -(D-1) H^2 k)
      B:  (L0 - (D-2))   [iDelta_B/N] = 0                (m_B^2 = (1/D)(D-2)/(D-1) Rhat = (D-2)H^2)
      C:  (L0 - 2(D-3))  [iDelta_C/N] = 0                (m_C^2 = 2(D-3)H^2)
    with N = H^(D-2)/(4 pi)^(D/2), and iDelta_cf in (49)-(50) read as F(y) (the de Sitter form (34)).

Method
    (1) L0[z^s] = s(s-1+D/2) z^(s-1) - s(s-1+D) z^s.  Each equation splits into a recursion for the analytic
        tower (z^n) and one for the non-analytic tower (z^(n+1-D/2)); the two towers never mix for generic D.
        (a) symbolic n and D: the recursions are verified for ALL n by gammasimp of the coefficient ratios;
        (b) explicit orders n = 0..6, symbolic D;
        (c) the indicial equation and the constant (source) term of the analytic tower of A.
    (2) The first coefficient c0 of A(y) required by the recursion with the printed second coefficient:
        Gamma(D/2-1) (A (48)) versus KW07's printed Gamma(D/2-1)/(D/2-1) (finding C4 of the prior audit).
    (3) Independent numerical check (mpmath, 30 digits): the series summed to n = 400 at D = 4.6 and D = 3.3,
        z = 0.07 and 0.21, then the ODE residual from mp.diff (numerical derivatives of the summed series).
    (4) The B and C equations with F(y) replaced by the flat-propagator reading (aa')^(D/2-1) F(y) are not
        functions of y; that failure is checked in check_rescaled.py (e).

Expected result
    All recursions True; c0 = Gamma(D/2-1); numerical residuals ~ 1e-25 or smaller.
Runtime
    about 10 s.
"""
import sympy as sp
import mpmath as mp

D, n = sp.symbols('D n')
G = sp.gamma


def L0coef(s):
    """L0[z^s] = A_s z^(s-1) + B_s z^s."""
    return s*(s - 1 + D/2), -s*(s - 1 + D)


def zero(e):
    return sp.simplify(sp.gammasimp(sp.combsimp(e))) == 0


# Non-analytic tower: f ~ sum_m e_m z^(m+1-D/2).  Coefficient of z^(m+1-D/2) in (L0 - mu) f:
#   e_{m+1} A_{s_{m+1}} + e_m (B_{s_m} - mu) = 0.     Analytic tower: f ~ sum_n a_n z^n:
#   a_{n+1} A_{n+1} + a_n (B_n - mu) = source * delta_{n0}.
def nonan_rel(e, mu, m):
    s1, s0 = m + 2 - D/2, m + 1 - D/2
    return e(m + 1)*L0coef(s1)[0] + e(m)*(L0coef(s0)[1] - mu)


def an_rel(a, mu, m):
    return a(m + 1)*L0coef(m + 1)[0] + a(m)*(L0coef(m)[1] - mu)


print('== (1) recursions of the two towers ==')
# ---- A:  e_0 = c0, e_1 = c1, e_m = coefficient of z^(m+1-D/2) = A_nonan(n=m-1) for m >= 2
c0_A = G(D/2 - 1)                       # A (48) first coefficient (the target; here it is tested, not assumed)
eA = lambda m: (c0_A if m == 0 else -G(m - 1 + D/2 + 1)/((m - 1 - D/2 + 2)*G(m - 1 + 2)))
# m=1 of the general formula: -G(D/2+1)/((1-D/2) G(2)) = G(D/2+1)/(D/2-1)?  no: n=0 gives -G(D/2+1)/((2-D/2)G(2)) = G(D/2+1)/(D/2-2) = printed c1
print('  A: n=0 member of the z^(n-D/2+2) family equals the printed 2nd coefficient G(D/2+1)/(D/2-2):',
      zero(eA(1) - G(D/2 + 1)/(D/2 - 2)))
aA = lambda m: (sp.Symbol('a0') if m == 0 else G(m + D - 1)/(m*G(m + D/2)))
# symbolic-n proof for the non-analytic tower (m >= 1) and the analytic tower (n >= 1):
eAn = lambda m: -G(m + D/2)/((m + 1 - D/2)*G(m + 1))      # = eA(m) for m >= 1 (shifted index)
aAn = lambda m: G(m + D - 1)/(m*G(m + D/2))
r1 = sp.gammasimp(nonan_rel(eAn, 0, n)/eAn(n))
r2 = sp.gammasimp(an_rel(aAn, 0, n)/aAn(n))
print('  A non-analytic tower, all m>=1 (symbolic n):', sp.simplify(r1) == 0)
print('  A analytic tower, all n>=1 (symbolic n):    ', sp.simplify(r2) == 0)
print('  A non-analytic, m=0 link c0 -> c1:', zero(nonan_rel(eA, 0, 0)))
print('  A indicial: A_{1-D/2} =', sp.simplify(L0coef(1 - D/2)[0]))
src = sp.simplify(sp.gammasimp(aA(1)*L0coef(1)[0]))     # constant produced by L0 on the z^1 term
print('  A source: L0 acting on the z^1 term gives the constant', src,
      '; (D-1)G(D-1)/G(D/2) - that =', sp.simplify(sp.gammasimp((D - 1)*G(D - 1)/G(D/2) - src)))
print('  A explicit orders m=0..6 (non-analytic), n=1..6 (analytic):',
      all(zero(nonan_rel(eA, 0, m)) for m in range(0, 7)), all(zero(an_rel(aA, 0, m)) for m in range(1, 7)))

# ---- B: iDelta_B/N = G(D/2-1) z^(1-D/2) - sum_n [G(n+D-2)/G(n+D/2) z^n - G(n+D/2)/G(n+2) z^(n-D/2+2)]
muB = D - 2
eB = lambda m: G(m - 1 + D/2)/G(m + 1)          # m=0: G(D/2-1) = the F(y) term; m>=1: +G(n+D/2)/G(n+2), n=m-1
aB = lambda m: -G(m + D - 2)/G(m + D/2)
print('  B: m=0 member of the family = F(y) coefficient G(D/2-1):', zero(eB(0) - G(D/2 - 1)))
print('  B non-analytic, all m>=0 (symbolic):', sp.simplify(sp.gammasimp(nonan_rel(eB, muB, n)/eB(n))) == 0)
print('  B analytic, all n>=0 (symbolic):    ', sp.simplify(sp.gammasimp(an_rel(aB, muB, n)/aB(n))) == 0)
print('  negative control (B series with the wrong mass D-3): recursion holds?',
      sp.simplify(sp.gammasimp(an_rel(aB, D - 3, n)/aB(n))) == 0)
print('  B explicit orders 0..6:', all(zero(nonan_rel(eB, muB, m)) for m in range(7)), all(zero(an_rel(aB, muB, m)) for m in range(7)))
# ---- C
muC = 2*(D - 3)
eC = lambda m: (G(D/2 - 1) if m == 0 else -(m - 1 - D/2 + 3)*G(m - 1 + D/2 - 1)/G(m + 1))
eCn = lambda m: -(m + 2 - D/2)*G(m + D/2 - 2)/G(m + 1)
aC = lambda m: (m + 1)*G(m + D - 3)/G(m + D/2)
print('  C: m=0 member of the family -(2-D/2)G(D/2-2)/G(1) equals G(D/2-1):', zero(eCn(0) - G(D/2 - 1)))
print('  C non-analytic, all m (symbolic):', sp.simplify(sp.gammasimp(nonan_rel(eCn, muC, n)/eCn(n))) == 0)
print('  C analytic, all n>=0 (symbolic): ', sp.simplify(sp.gammasimp(an_rel(aC, muC, n)/aC(n))) == 0)
print('  C explicit orders 0..6:', all(zero(nonan_rel(eC, muC, m)) for m in range(7)), all(zero(an_rel(aC, muC, m)) for m in range(7)))
print('  F(y) alone in the B and C equations: (B_s - mu) for s=1-D/2:',
      sp.factor(L0coef(1 - D/2)[1] - muB), ' and ', sp.factor(L0coef(1 - D/2)[1] - muC),
      ' (nonzero for D != 4: the n=0 series terms are needed)')

print('== (2) first coefficient c0 of A(y) fixed by the recursion with the printed c1 ==')
c0, c1 = sp.symbols('c0 c1')
cond = c1*L0coef(2 - D/2)[0] + c0*L0coef(1 - D/2)[1]
c0sol = sp.solve(cond, c0)[0].subs(c1, G(D/2 + 1)/(D/2 - 2))
print('  required c0 =', sp.simplify(sp.gammasimp(c0sol)), '; equals A (48) Gamma(D/2-1):', zero(c0sol - G(D/2 - 1)),
      '; equals KW07 printed Gamma(D/2-1)/(D/2-1):', zero(c0sol - G(D/2 - 1)/(D/2 - 1)))

print('== (3) numerical ODE residuals of the summed series (mpmath) ==')
mp.mp.dps = 30


def series(kind, Dn, z, nmax=400):
    Dn = mp.mpf(Dn)
    if kind == 'A':
        s = mp.gamma(Dn/2 - 1)*z**(1 - Dn/2) + mp.gamma(Dn/2 + 1)/(Dn/2 - 2)*z**(2 - Dn/2) \
            - mp.pi*mp.cot(mp.pi*Dn/2)*mp.gamma(Dn - 1)/mp.gamma(Dn/2)
        for k in range(1, nmax):
            s += mp.gamma(k + Dn - 1)/(k*mp.gamma(k + Dn/2))*z**k \
                 - mp.gamma(k + Dn/2 + 1)/((k - Dn/2 + 2)*mp.gamma(k + 2))*z**(k - Dn/2 + 2)
        return s
    F = mp.gamma(Dn/2 - 1)*z**(1 - Dn/2)
    if kind == 'B':
        return F - mp.fsum(mp.gamma(k + Dn - 2)/mp.gamma(k + Dn/2)*z**k - mp.gamma(k + Dn/2)/mp.gamma(k + 2)*z**(k - Dn/2 + 2)
                           for k in range(nmax))
    return F + mp.fsum((k + 1)*mp.gamma(k + Dn - 3)/mp.gamma(k + Dn/2)*z**k
                       - (k - Dn/2 + 3)*mp.gamma(k + Dn/2 - 1)/mp.gamma(k + 2)*z**(k - Dn/2 + 2) for k in range(nmax))


for Dn in ('4.6', '3.3'):
    Dm = mp.mpf(Dn)
    for zv in ('0.07', '0.21'):
        z = mp.mpf(zv)
        out = []
        for kind, mu, rhs in (('A', 0, (Dm - 1)*mp.gamma(Dm - 1)/mp.gamma(Dm/2)), ('B', Dm - 2, 0), ('C', 2*(Dm - 3), 0)):
            f = lambda t: series(kind, Dn, t)
            res = (z - z**2)*mp.diff(f, z, 2) + Dm*(mp.mpf(1)/2 - z)*mp.diff(f, z) - mu*f(z) - rhs
            out.append(f'{kind}: {mp.nstr(res, 3)}')
        print(f'  D={Dn}, z={zv}:  ' + '   '.join(out))
