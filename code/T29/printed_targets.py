"""printed_targets.py -- the printed TARGETS of task T29, for the final comparison only (compare.py).

Never imported by derived.py or by the check scripts that derive results.  All values were read from page
renders (150-400 dpi) of arXiv:1708.01831v3 (Paper C), arXiv:1409.7753v2 (Paper A), arXiv:1704.05880v3 (Paper B).
Paper C v3 already contains all erratum items (Phys. Rev. D 98, 029903(E)); none of the targets below is touched by
the erratum (the erratum changes d1-d5, (56), (58), Table III and captions only).

Notation: A = scale factor a, L = ln a, eps = 1/(4 pi)^2.
"""
import sympy as sp
from printed_inputs import H, k, eps, Dc1, Dc2, Dc3, Dc4

A = sp.Symbol('a', positive=True)
L = sp.Symbol('L', real=True)

PRINTED = {
    # C (23), p. 4
    'C23_tree_mode': 'exp(-I*k*eta)/sqrt(2*k)',
    # C (26), p. 4:  (-d_eta^2 - k^2) u~1 = + int_{eta_i}^0 deta' u~0(eta') int d^3x' M^2_1 e^{ik.(x'-x)}
    'C26_sign_of_source': +1,
    # C (27), p. 5:  [d_t^2 + 3H d_t + k^2/a^2] u~1 = -(1/a^2) int deta' u~0 int d^3x' M^2_1 e^{ik.(x'-x)}
    'C27_operator': (1, 3, 'k**2/a**2'),
    'C27_prefactor': '-1/a**2',
    # C (28)-(33), p. 5:  u~1 -> Constant + ...
    'C28_33': {
        'a': A/(4*H**2),
        '1': L/(3*H**2),
        '1/a': -1/(2*H**2*A),
        'a ln a': A*L/(4*H**2) - A/(4*H**2),
        'ln a': L**2/(6*H**2) - L/(9*H**2),
        'ln(a)/a': -L/(2*H**2*A) - 1/(4*H**2*A),
    },
    # C (44), p. 6:  u~_local ~ (1/sqrt(2k)) {1 - kappa^2 H^2/(2^4 pi^2) (Delta c4 - 3/4) ln a}
    # stored as the bracket multiplying kappa^2 (i.e. u1 * sqrt(2k)), with 1/(2^4 pi^2) = eps:
    'C44_u1_bracket': -H**2*eps*(Dc4 - sp.Rational(3, 4))*L,
    # C (15)-(18), p. 3: printed with the argument "(x;x)" on the right-hand side (typo for (x;x')).
    'C15_18_arguments': '(x;x)',
    # C p. 4 text below (20): "The +- self-mass-squared iM^2_{+-}(x;x') can be obtained by the substitution rule
    # given in (16)."  (no sign reversal, no statement about local terms)
    'C20_pm_rule_text': {'sign': +1, 'local_terms': 'not stated'},
    # A (130), p. 18 = B (177), p. 29:  a^4 Box phi - (1/6) R phi - int deta' int d^3x' {M^2_{++} + M^2_{+-}} phi' = 0
    'A130_R_term_factor': 1,          # coefficient multiplying -(1/6) R phi (no a^4 = sqrt(-g))
    # A (133), p. 18:  u(t,k) = sqrt(hbar/(2ck)) exp[-ick int_t^{t_i} dt'/a(t')] / a(t)
    'A133_limits': ('t', 't_i'),
    # B (2), p. 1:     u0(t,k) = sqrt(1/(2k)) exp[-ik int_{t_i}^t dt'/a(t')] / a(t)
    'B2_limits': ('t_i', 't'),
    # A (131)-(132), B (178): y_{++}, y_{+-} with (x;x') and (|eta-eta'| - i delta)^2, (eta - eta' + i delta)^2
    'A131_132_B178': {'++': '(|eta-eta\'| - i delta)^2', '+-': '(eta-eta\' + i delta)^2'},
}

if __name__ == '__main__':
    for kk, v in PRINTED.items():
        print(kk, '=', v)
