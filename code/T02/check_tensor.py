"""check_tensor.py -- Task T02: component check that the tensor factors A (44)-(46) [= B (42)-(44) = KW07 (I.22)-(I.24)]
invert the kinetic operator A (37) [= B (35) = KW07 (I.16)], i.e. the propagator equation A (41) [= B (39) = KW07 (I.25)].

Purpose
    Independent code check for Sec. "Graviton propagator" of chapter T02.

Equations checked
    Write D_{mu nu}^{rho sigma} = sum_I [P_I]_{mu nu}^{rho sigma} D_I with the three constant tensors of (37).  Then
        D x sum_J T^J iDelta_J = sum_{I,J} (P_I . T^J) D_I iDelta_J ,
    and with D_I iDelta_I = i delta^D (A (43)) the equation (41) holds iff
        P_I . T^J = 0 (I != J)   and   sum_I P_I . T^I = delta_mu^(alpha delta_nu^beta).
    (Off-diagonal products must vanish separately, because D_I iDelta_J (I != J) is not a delta function:
    D_A iDelta_B = i delta^D + (D-2) H^2 a^D iDelta_B.)
    Also: sum_I T^I = 2 eta_mu(rho eta_sigma)nu - 2/(D-2) eta_mu nu eta_rho sigma, the flat de Donder tensor of B (179);
    this is what the printed B (29) (ghat = eta, Rhat = 0, hence D_A = D_B = D_C) would give.

Method
    Explicit components for D = 4, 5, 6, 7 (exact rationals), indices raised with eta = diag(-1, 1, ..., 1).
    A negative control replaces 2/(D-3) in T^A by 2/(D-2).

Expected result
    All True (negative control False).
Runtime
    about 5 s.
"""
import itertools
import sympy as sp


def run(Dv, TA2=None):
    d = sp.Integer(Dv)
    R = range(Dv)
    eta = [[(-1 if m == 0 else 1) if m == n else 0 for n in R] for m in R]   # eta_{mn} = eta^{mn}
    u = [1 if m == 0 else 0 for m in R]                                       # delta^0_mu (lower) ; delta^mu_0 (upper) has the same comps
    ebar = [[eta[m][n] + u[m]*u[n] for n in R] for m in R]                    # etabar_{mn}; etabar^{mn} has the same comps
    dbar = [[(1 if (m == n and m > 0) else 0) for n in R] for m in R]         # deltabar_mu^rho
    # ---- operator pieces, first pair lower (mu nu), second pair upper (rho sigma)
    PA = lambda m, n, r, s: (sp.Rational(1, 4)*(dbar[m][r]*dbar[n][s] + dbar[m][s]*dbar[n][r])
                             - sp.Rational(1, 4)*eta[m][n]*eta[r][s] - u[m]*u[n]*u[r]*u[s]/(2*(d - 3)))
    PB = lambda m, n, r, s: sp.Rational(1, 4)*(u[m]*dbar[n][r]*u[s] + u[n]*dbar[m][r]*u[s] + u[m]*dbar[n][s]*u[r] + u[n]*dbar[m][s]*u[r])
    PC = lambda m, n, r, s: (d - 2)/(2*(d - 3))*u[m]*u[n]*u[r]*u[s]
    # ---- tensor factors, all lower
    ta2 = -2/(d - 3) if TA2 is None else TA2
    TA = lambda m, n, r, s: ebar[m][r]*ebar[s][n] + ebar[m][s]*ebar[r][n] + ta2*ebar[m][n]*ebar[r][s]
    TB = lambda m, n, r, s: -(u[m]*ebar[n][r]*u[s] + u[n]*ebar[m][r]*u[s] + u[m]*ebar[n][s]*u[r] + u[n]*ebar[m][s]*u[r])
    f = lambda m, n: (d - 3)*u[m]*u[n] + ebar[m][n]
    TC = lambda m, n, r, s: 2/((d - 2)*(d - 3))*f(m, n)*f(r, s)
    up = lambda T: (lambda r, s, a, b: eta[a][a]*eta[b][b]*T(r, s, a, b))    # raise the second pair (eta diagonal)
    Ps, Ts = (PA, PB, PC), tuple(up(T) for T in (TA, TB, TC))

    def prod(P, T):
        return {(m, n, a, b): sum(P(m, n, r, s)*T(r, s, a, b) for r in R for s in R)
                for m, n, a, b in itertools.product(R, R, R, R)}
    M = [[prod(P, T) for T in Ts] for P in Ps]
    off = all(v == 0 for I in range(3) for J in range(3) if I != J for v in M[I][J].values())
    ident = {(m, n, a, b): sp.Rational(1, 2)*((m == a)*(n == b) + (m == b)*(n == a)) for m, n, a, b in itertools.product(R, R, R, R)}
    diag = all(sp.simplify(M[0][0][k] + M[1][1][k] + M[2][2][k] - ident[k]) == 0 for k in ident)
    flat = all(sp.simplify(TA(*k) + TB(*k) + TC(*k) - (eta[k[0]][k[2]]*eta[k[3]][k[1]] + eta[k[0]][k[3]]*eta[k[2]][k[1]]
                                                       - 2/(d - 2)*eta[k[0]][k[1]]*eta[k[2]][k[3]])) == 0
               for k in itertools.product(R, R, R, R))
    return off, diag, flat


for Dv in (4, 5, 6, 7):
    off, diag, flat = run(Dv)
    print(f'D={Dv}:  P_I.T^J = 0 for I!=J: {off};  sum_I P_I.T^I = sym. identity: {diag};  T^A+T^B+T^C = flat (B 179) tensor: {flat}')
off, diag, flat = run(5, TA2=-sp.Rational(2, 3))
print(f'negative control D=5 with -2/(D-2) in T^A: off-diagonal {off}, identity {diag}')
