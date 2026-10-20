"""verify_74_abstract.py -- verifier re-check: the bracket structures of (A.74) for an ABSTRACT y.

Purpose
    Symbolic (not pointwise) check of the chain-rule content of Paper A (74),
    independent of any coordinate choice and of the deriver's hand-expanded
    brackets.  The printed brackets of (74) are built by an explicit
    symmetrization operator, X_(ab) = (X_ab + X_ba)/2 per index pair, applied to
    the printed monomials (prefactors 1; 2,2,1,2; 4,1,1).

Equations checked
    d_rho d_sigma d'_alpha d'_beta G(y) = G'''' S4 + G''' S3 + G'' S2 + G' S1
    with S1 = line 1, S2 = line 2, S3 = line 3 of (74) (S4 = y_rho y_sigma
    y_alpha' y_beta'), for undefined functions G and y(x, x').  Together with the
    three integration-by-parts relations
        I[FA''''] = FA''' - I[F'A'''],  I^2[FA''''] = FA'' - I[F'A''] - I^2[F'A'''],
        I^3[FA''''] = FA' - I[F'A'] - I^2[F'A''] - I^3[F'A'''],
    (G = I^4[FA''''] versus G = A, multiplied by F) this proves (74) as a naive
    identity for arbitrary y, F, A and every D.

Method
    sympy differentiates G(y(x0..x2, x0'..x2')) four times; derivatives of G at y
    are replaced by symbols g1..g4 and the difference with the bracket form is
    expanded.  Only coincidences rho=sigma, alpha=beta matter for an abstract y
    (unprimed and primed variables are distinct), so 3 coordinates per point
    (81 index choices) cover all patterns.  Negative control: changing the
    prefactor 2 of the last term of line 2 to 1 must fail.  The IBP relations
    are checked on y^s with symbolic s (natural antiderivative).

Expected result
    difference identically zero for all 81 choices; negative control fails at
    3/3 choices; IBP relations hold identically in s.

Runtime
    about 5 s.
"""
import itertools
import sympy as sp

NC = 3
X = sp.symbols('x0:%d' % NC); Xp = sp.symbols('xp0:%d' % NC)
y = sp.Function('y')(*X, *Xp)
G = sp.Function('G')
g = sp.symbols('g1:5')  # g1..g4 = G', G'', G''', G''''


def var(ix):
    return X[ix[1]] if ix[0] == 'u' else Xp[ix[1]]


def yd(*ixs):
    e = y
    for ix in ixs:
        e = sp.diff(e, var(ix))
    return e


def sym2(f, a, b):
    """weight-1/2 symmetrization over the index pair (a, b)."""
    return sp.Rational(1, 2) * (f(a, b) + f(b, a))


def printed_brackets(r, s, al, be, two_last=2):
    R, S, A_, B_ = ('u', r), ('u', s), ('p', al), ('p', be)
    S1 = yd(R, S, A_, B_)
    S2 = (2 * sym2(lambda u, v: yd(u) * yd(v, A_, B_), R, S)
          + 2 * sym2(lambda u, v: yd(u) * yd(v, R, S), A_, B_)
          + yd(R, S) * yd(A_, B_)
          + two_last * sym2(lambda u, v: yd(R, u) * yd(v, S), A_, B_))
    S3 = (4 * sym2(lambda u, v: sym2(lambda p, q: yd(u) * yd(v, p) * yd(q), A_, B_), R, S)
          + yd(R) * yd(S) * yd(A_, B_) + yd(A_) * yd(B_) * yd(R, S))
    S4 = yd(R) * yd(S) * yd(A_) * yd(B_)
    return S1, S2, S3, S4


def to_symbols(expr):
    rep = {}
    for d in expr.atoms(sp.Subs):
        inner = d.expr
        if isinstance(inner, sp.Derivative) and inner.expr.func == G:
            rep[d] = g[sum(c for _, c in inner.variable_count) - 1]
    for d in expr.atoms(sp.Derivative):
        if d.expr.func == G:
            rep[d] = g[sum(c for _, c in d.variable_count) - 1]
    return expr.xreplace(rep)


if __name__ == '__main__':
    bad = 0
    combos = list(itertools.product(range(NC), repeat=4))
    for (r, s, al, be) in combos:
        lhs = to_symbols(sp.diff(G(y), X[r], X[s], Xp[al], Xp[be]))
        S1, S2, S3, S4 = printed_brackets(r, s, al, be)
        if sp.expand(lhs - (g[3] * S4 + g[2] * S3 + g[1] * S2 + g[0] * S1)) != 0:
            bad += 1
            print('MISMATCH', (r, s, al, be))
    print('(74) chain-rule brackets, abstract y: %d/%d index choices agree identically' % (len(combos) - bad, len(combos)))
    fails = 0
    for (r, s, al, be) in [(0, 1, 0, 1), (0, 0, 1, 2), (1, 2, 0, 0)]:
        lhs = to_symbols(sp.diff(G(y), X[r], X[s], Xp[al], Xp[be]))
        S1, S2, S3, S4 = printed_brackets(r, s, al, be, two_last=1)
        if sp.expand(lhs - (g[3] * S4 + g[2] * S3 + g[1] * S2 + g[0] * S1)) != 0:
            fails += 1
    print('negative control (prefactor 2 -> 1 in the last term of line 2): fails at %d/3 index choices' % fails)
    # IBP relations on F = y^p, A = y^q (natural antiderivative I[y^s] = y^(s+1)/(s+1), symbolic p, q)
    Y, p, q = sp.symbols('Y p q')
    ff = lambda x, n: sp.prod([x - j for j in range(n)])          # falling factorial
    FA = lambda k: (ff(q, k), p + q - k)                           # F A^(k)  = c Y^s  as (c, s)
    FpA = lambda k: (p * ff(q, k), p + q - k - 1)                  # F' A^(k)
    def I(mono, n):
        c, s_ = mono
        out = c * Y**(s_ + n)
        for k in range(1, n + 1):
            out = out / (s_ + k)
        return out
    ev = lambda mono: mono[0] * Y**mono[1]
    rel = [sp.simplify(I(FA(4), 1) - (ev(FA(3)) - I(FpA(3), 1))),
           sp.simplify(I(FA(4), 2) - (ev(FA(2)) - I(FpA(2), 1) - I(FpA(3), 2))),
           sp.simplify(I(FA(4), 3) - (ev(FA(1)) - I(FpA(1), 1) - I(FpA(2), 2) - I(FpA(3), 3)))]
    print('IBP relations for F=y^p, A=y^q (symbolic p, q), residuals:', rel)
    assert bad == 0 and fails == 3 and all(r_ == 0 for r_ in rel)
    print('PASS')
