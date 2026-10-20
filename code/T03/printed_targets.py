"""printed_targets.py -- the printed TARGETS of task T03 (for comparison only, never used as inputs).

Purpose
    Encodes the printed values of Paper A (arXiv:1409.7753v2), Eqs. (18), (19), (21),
    (52)-(59), as SymPy objects so that `derived.py` and the check scripts can compare the
    derived results with them.  Read from the PDF rendered at 400 dpi (pp. 4, 7, 8).

Encoding
    (21): each term is (relative coefficient, leg_x, leg_x', text) with leg = (h_indices,
    derivative_indices).  The leg written first inside i[ . Delta . ](x;x') sits at x,
    the second at x' (Eq. (20)); unprimed derivatives act on the x leg, primed ones on
    the x' leg.  This is the LITERAL reading of the printed primes.
    (52)-(57): abstract tensors in the notation of tensor_engine (u_mu = delta^0_mu,
    so delta^mu_0 delta^0_lambda = -u^mu u_lambda and deltabar^mu_lambda = eta + u u).

Runtime
    < 1 s.
"""
import sympy as sp
import tensor_engine as te

D = te.D
R = sp.Rational

# (19), second and third lines: coefficient of i delta^D d^lambda d_mu <h^{mu nu}(x) h_{lambda nu}(x')>
P19_KAPPA2 = (D - 2) / (2 * (D - 1))          # times kappa^2
P19_KTILDE2 = 32 * (D - 1) / (D - 2)          # times kappa~^2 ; both derivatives unprimed in (19)

# (18), last line: -(D-2)/(8(D-1)) [ -4 kappa^2 delta^D h^{mu nu}(x') d^lambda d_mu h_{mu nu}(x) ]
P18_COEF = -(D - 2) / (8 * (D - 1)) * (-4)    # times kappa^2 ; printed second-h index: _{mu nu}

# (21): prefactor (times kappa~^2 i delta^D) and the ten printed terms (literal primes)
P21_PREF = 32 * (D - 1) / (D - 2)
P21_TERMS = [
    (R(1),     (('m', 'n'), ('l',)), (('l', 'n'), ('m',)), "d^lambda d'_mu i[^{mu nu} Delta_{lambda nu}]"),
    (R(-1, 2), (('m', 'n'), ('l',)), (('m', 'n'), ('l',)), "d^lambda d'_lambda i[^{mu nu} Delta_{mu nu}]"),
    (R(-1, 2), (('m', 'n'), ('m',)), (('a', 'a'), ('n',)), "d_mu d'_nu i[^{mu nu} Delta^alpha_alpha]"),
    (R(-3, 8), (('m', 'n'), ('l',)), (('m', 'n'), ('l',)), "d^lambda d'_lambda i[^{mu nu} Delta_{mu nu}]"),
    (R(-1, 2), (('a', 'a'), ('m',)), (('m', 'n'), ('n',)), "d_mu d'_nu i[^alpha_alpha Delta^{mu nu}]"),
    (R(1, 2),  (('m', 'n'), ('l',)), (('l', 'n'), ('m',)), "d^lambda d'_mu i[^{mu nu} Delta_{lambda nu}]"),
    (R(1, 4),  (('l', 'n'), ('m',)), (('m', 'n'), ('l',)), "d^mu d'_lambda i[^{lambda nu} Delta_{mu nu}]"),
    (R(1, 8),  (('a', 'a'), ('m',)), (('b', 'b'), ('m',)), "d_mu d'^mu i[^alpha_alpha Delta^beta_beta]"),
    (R(1, 4),  (('a', 'a'), ('l',)), (('b', 'b'), ('l',)), "d^lambda d'_lambda i[^alpha_alpha Delta^beta_beta]"),
    (R(-1, 4), (('a', 'a'), ('m',)), (('m', 'n'), ('n',)), "d_mu d'_nu i[^alpha_alpha Delta^{mu nu}]"),
]


# (52)-(54): [^{mu nu} T^I_{lambda nu}] with free indices (mu, lambda) -> abstract ('i','j')
def dbar(i, j):
    return te.add(te.eta(i, j), te.mul(te.u(i), te.u(j)))


def d00(i, j):   # delta^mu_0 delta^0_lambda  = - u^mu u_lambda
    return te.scale(-1, te.mul(te.u(i), te.u(j)))


P52 = lambda i, j: te.scale((D**2 - 3 * D - 2) / (D - 3), dbar(i, j))
P53 = lambda i, j: te.add(dbar(i, j), te.scale(D - 1, d00(i, j)))
P54 = lambda i, j: te.scale(2 / ((D - 3) * (D - 2)), te.add(te.scale((D - 3)**2, d00(i, j)), dbar(i, j)))

# (55)-(57): lim d^lambda d_mu i Delta_I, in units of P = H^D a^2 Gamma(D-1)/((4pi)^{D/2} Gamma(D/2))
P55 = lambda i, j: te.add(te.scale((D - 1) / D, te.eta(i, j)), te.scale(-1, d00(i, j)))
P56 = lambda i, j: te.scale(-1 / D, te.eta(i, j))
P57 = lambda i, j: te.scale(2 / (D * (D - 2)), te.eta(i, j))

# (58): first term, units of P ; D = 4 value in units of H^4 a^2/(16 pi^2)
P58 = (D**4 - 6 * D**3 + 9 * D**2 + 4 * D - 16) / (D - 2)**2
P58_D4 = 8

# (59): prefactor i kappa~^2/3 (times delta^4 H^4 a^2/16pi^2), coefficients, values, final
P59_PREF_PRINTED = ('kappa_tilde^2', R(1, 3))
P59_COEFS = [R(1), R(-1, 2), R(-1, 2), R(-3, 8), R(-1, 2), R(1, 2), R(1, 4), R(1, 8), R(1, 4), R(-1, 4)]
P59_VALUES = [8, 20, -16, -32, 16, -8, -8, 64, -40, -16]
P59_FINAL = 2       # -i M^2_4pt = 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4(x-x')

if __name__ == '__main__':
    print("(59) printed bracket sum:", sum(c * v for c, v in zip(P59_COEFS, P59_VALUES)))
