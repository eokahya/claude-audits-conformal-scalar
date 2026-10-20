"""tensor_engine.py -- abstract contraction of tensors built from eta and u = delta^0, general D.

Purpose
    Helper module for task T03 (Paper A, conformal 4-point contribution).  It contracts
    products of the constant tensors that occur in the graviton propagator of Paper A,
    Eqs. (44)-(46), and in the coincidence limits of differentiated scalar propagators,
    symbolically in the dimension D.

Objects
    An expression is a list of terms (coef, factors).  coef is a SymPy expression; factors
    is a list of ('eta', i, j) [= eta_{ij}] or ('u', i) [= u_i = delta^0_i].  Index names
    are strings.  All slots are covariant; an index that occurs twice in a term is summed
    with the inverse metric eta^{ij}.  (In the paper every repeated index is one-up,
    one-down; raising with eta and contracting is the same as contracting two lower slots
    with eta^{-1}, so index positions need not be tracked.)

Contraction rules (diag eta = (-1, +1, ..., +1), D dimensions)
    eta_{ij} eta^{ij}            = D
    eta_{ij} X_{...j...} eta^..  -> X_{...i...}
    u_i u_j eta^{ij}             = eta^{00} = -1

Method
    Repeated application of the rules until no index occurs twice.  An index occurring
    more than twice raises an error.  Free-index results are put in a canonical form
    (sorted factors, eta indices sorted) so that they can be compared.

Expected result
    Library only.  A self-test is run by `python3 tensor_engine.py`; it prints the
    trace identities eta^i_i = D, u.u = -1, etabar^i_i = D-1 and etabar_ij u^j = 0.

Runtime
    < 1 s.
"""
import sympy as sp

D = sp.Symbol('D')


# ----------------------------------------------------------------------------- building
def eta(i, j):
    return [(sp.Integer(1), [('eta', i, j)])]


def u(i):
    return [(sp.Integer(1), [('u', i)])]


def scal(c):
    return [(sp.sympify(c), [])]


def add(*exprs):
    out = []
    for e in exprs:
        out.extend(e)
    return out


def scale(c, expr):
    return [(sp.sympify(c) * k, list(f)) for k, f in expr]


def mul(*exprs):
    out = [(sp.Integer(1), [])]
    for e in exprs:
        new = []
        for k1, f1 in out:
            for k2, f2 in e:
                new.append((k1 * k2, f1 + f2))
        out = new
    return out


def etabar(i, j):
    """etabar_{ij} = eta_{ij} + delta^0_i delta^0_j  (Paper A, Eq. (32))."""
    return add(eta(i, j), mul(u(i), u(j)))


def rename(expr, mapping):
    """Rename indices according to mapping (dict old -> new)."""
    out = []
    for k, fs in expr:
        nf = []
        for f in fs:
            if f[0] == 'eta':
                nf.append(('eta', mapping.get(f[1], f[1]), mapping.get(f[2], f[2])))
            else:
                nf.append(('u', mapping.get(f[1], f[1])))
        out.append((k, nf))
    return out


# ----------------------------------------------------------------------------- contracting
def _slots(factors):
    s = []
    for n, f in enumerate(factors):
        if f[0] == 'eta':
            s.append((f[1], n, 1))
            s.append((f[2], n, 2))
        else:
            s.append((f[1], n, 1))
    return s


def contract_term(coef, factors):
    factors = list(factors)
    while True:
        slots = _slots(factors)
        count = {}
        for name, n, p in slots:
            count.setdefault(name, []).append((n, p))
        rep = [nm for nm, v in count.items() if len(v) >= 2]
        if not rep:
            return coef, factors
        nm = rep[0]
        if len(count[nm]) > 2:
            raise ValueError(f"index {nm} occurs {len(count[nm])} times")
        (n1, p1), (n2, p2) = count[nm]
        f1, f2 = factors[n1], factors[n2]
        if n1 == n2:  # eta_{ii}
            assert f1[0] == 'eta'
            coef = coef * D
            factors.pop(n1)
            continue
        if f1[0] == 'eta' or f2[0] == 'eta':
            if f1[0] != 'eta':
                n1, n2, f1, f2, p1, p2 = n2, n1, f2, f1, p2, p1
            other = f1[2] if p1 == 1 else f1[1]   # the other index of the eta
            if f2[0] == 'eta':
                g = ('eta', other if f2[1] == nm else f2[1], other if f2[2] == nm else f2[2])
            else:
                g = ('u', other)
            factors[n2] = g
            factors.pop(n1)
            continue
        # both u
        coef = -coef
        for n in sorted([n1, n2], reverse=True):
            factors.pop(n)


def canon(expr):
    """Contract every term, canonicalise and collect.  Returns dict {key: coef}."""
    acc = {}
    for k, fs in expr:
        c, f = contract_term(k, fs)
        key = []
        for g in f:
            if g[0] == 'eta':
                key.append(('eta',) + tuple(sorted(g[1:])))
            else:
                key.append(g)
        key = tuple(sorted(key))
        acc[key] = acc.get(key, 0) + c
    return {kk: sp.factor(sp.simplify(v)) for kk, v in acc.items() if sp.simplify(v) != 0}


def scalar(expr):
    """Full contraction of an expression without free indices -> SymPy expression."""
    c = canon(expr)
    if not c:
        return sp.Integer(0)
    if list(c.keys()) != [()]:
        raise ValueError(f"free indices remain: {list(c.keys())}")
    return sp.factor(sp.simplify(c[()]))


def equal(e1, e2):
    c = canon(add(e1, scale(-1, e2)))
    return len(c) == 0


if __name__ == '__main__':
    print("eta^i_i               =", scalar(eta('i', 'i')))
    print("u.u                   =", scalar(mul(u('i'), u('i'))))
    print("etabar^i_i            =", scalar(etabar('i', 'i')))
    print("etabar_ij u^j == 0    :", canon(mul(etabar('i', 'j'), u('j'))) == {})
    print("etabar_ij etabar^jk == etabar_ik :", equal(mul(etabar('i', 'j'), etabar('j', 'k')), etabar('i', 'k')))
