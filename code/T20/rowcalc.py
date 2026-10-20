"""rowcalc.py -- symbolic calculus of table rows and the (u, y) reduction of the eleven operators (T20 helper).

A row is a dict {(l, n, j, k, m, X): coef} meaning  sum coef * y^l I^n[ y^j F^(k) X^(m) ]
(X = 'A', 'B' or 'C'; coef a sympy expression in D).  Operations: d/dy, multiplication by y,
I (integration by parts for the y^l prefactor, I[g'] = g convention of (B.84)), linear combos.

(u, y) reduction (derived in the T20 notes, Sec. "operator reduction lemma"):
with u = (a^2 + a'^2)/(aa'), every operator acting on f(y) equals
    (aa')^(D/2+1) H^4 [ P0(y) + u P1(y) + u^2 P2(y) ]
with the triples (L0 g = 4(y-2) g'' + 2(D-1) g',  L1 g = 4 g'',  Bh g = (4y-y^2) g'' + D(2-y) g'):
    gamma1: (f,0,0)          gamma2: (0,f,0)          gamma3: (2f, f, 0)
    beta1 : (Bh f,0,0)       beta2 : (0,Bh f,0)       alpha : (Bh Bh f,0,0)
    eps1  : (L0 f, L1 f, 0)  eps2  : (0, L0 f, L1 f)  eps3  : (2 L0 f, L0 f + 2 L1 f, L1 f)
    zeta  : (L0 L0 f, (L0 L1 + L1 L0) f, L1 L1 f)     delta : (0, L0 Bh f, L1 Bh f)
These follow from Lap g(y) = H^2 aa' [4 (y + c) g'' + 2 (D-1) g'], c = u - 2, and
Box g(y) = H^2 Bh g.
"""
import sympy as sp

D = sp.Symbol('D')


def clean(r):
    out = {}
    for key, c in r.items():
        c = sp.factor(sp.expand(c))
        if c != 0:
            out[key] = out.get(key, 0) + c
    return {k: v for k, v in out.items() if sp.simplify(v) != 0}


def add(*rs):
    out = {}
    for r in rs:
        for key, c in r.items():
            out[key] = out.get(key, 0) + c
    return clean(out)


def scale(r, s):
    return {k: s * c for k, c in r.items()}


def from_list(lst):
    out = {}
    for (coef, l, n, j, k, m, X) in lst:
        key = (l, n, j, k, m, X)
        out[key] = out.get(key, 0) + sp.sympify(coef)
    return clean(out)


def to_list(r):
    return [(c,) + key for key, c in sorted(r.items(), key=lambda kv: str(kv[0]))]


def ymul(r, p=1):
    return {(l + p, n, j, k, m, X): c for (l, n, j, k, m, X), c in r.items()}


def deriv(r, times=1):
    for _ in range(times):
        out = {}
        for (l, n, j, k, m, X), c in r.items():
            if l > 0:
                key = (l - 1, n, j, k, m, X)
                out[key] = out.get(key, 0) + l * c
            if n > 0:
                key = (l, n - 1, j, k, m, X)
                out[key] = out.get(key, 0) + c
            else:
                # d/dy [ y^(l+j) F^(k) X^(m) ]  (l already handled above when l>0: here treat j part)
                if j > 0:
                    key = (l, 0, j - 1, k, m, X)
                    out[key] = out.get(key, 0) + j * c
                key = (l, 0, j, k + 1, m, X)
                out[key] = out.get(key, 0) + c
                key = (l, 0, j, k, m + 1, X)
                out[key] = out.get(key, 0) + c
        r = clean(out)
    return r


def integ(r, times=1):
    for _ in range(times):
        out = {}
        for (l, n, j, k, m, X), c in r.items():
            for key, cc in _integ_term(l, n, j, k, m, X).items():
                out[key] = out.get(key, 0) + c * cc
        r = clean(out)
    return r


def _integ_term(l, n, j, k, m, X):
    """I[ y^l I^n[g] ] by parts:  = y^l I^(n+1)[g] - l I[ y^(l-1) I^(n+1)[g] ]"""
    if n == 0:
        return {(0, 1, j + l, k, m, X): 1}
    if l == 0:
        return {(0, n + 1, j, k, m, X): 1}
    res = {(l, n + 1, j, k, m, X): 1}
    for key, cc in _integ_term(l - 1, n + 1, j, k, m, X).items():
        res[key] = res.get(key, 0) - l * cc
    return res


def L0(r):
    return add(scale(ymul(deriv(r, 2)), 4), scale(deriv(r, 2), -8), scale(deriv(r, 1), 2 * (D - 1)))


def L1(r):
    return scale(deriv(r, 2), 4)


def Bh(r):
    d1, d2 = deriv(r, 1), deriv(r, 2)
    return add(scale(ymul(d2), 4), scale(ymul(d2, 2), -1), scale(d1, 2 * D), scale(ymul(d1), -D))


def triple(op, f):
    Z = {}
    if op == 'gamma1':
        return (f, Z, Z)
    if op == 'gamma2':
        return (Z, f, Z)
    if op == 'gamma3':
        return (scale(f, 2), f, Z)
    if op == 'beta1':
        return (Bh(f), Z, Z)
    if op == 'beta2':
        return (Z, Bh(f), Z)
    if op == 'alpha':
        return (Bh(Bh(f)), Z, Z)
    if op == 'eps1':
        return (L0(f), L1(f), Z)
    if op == 'eps2':
        return (Z, L0(f), L1(f))
    if op == 'eps3':
        return (scale(L0(f), 2), add(L0(f), scale(L1(f), 2)), L1(f))
    if op == 'zeta':
        return (L0(L0(f)), add(L0(L1(f)), L1(L0(f))), L1(L1(f)))
    if op == 'delta':
        b = Bh(f)
        return (Z, L0(b), L1(b))
    raise KeyError(op)


def total_triple(rows, head):
    """rows {op: row(dict)}, head {op: coef} -> triple of rows (sum head*op[row])"""
    T = [{}, {}, {}]
    for op, row in rows.items():
        t = triple(op, row)
        for i in range(3):
            T[i] = add(T[i], scale(t[i], head[op]))
    return T


def pretty(r, X=None):
    def fd(k):
        return 'F' + "'" * k if k <= 2 else 'F^(%d)' % k

    def xd(Xn, m):
        return Xn + ("'" * m if m <= 2 else '^(%d)' % m)
    parts = []
    for (l, n, j, k, m, Xn), c in sorted(r.items(), key=lambda kv: (kv[0][1], kv[0][0], kv[0][2], kv[0][3])):
        core = ('y^%d ' % j if j > 1 else ('y ' if j == 1 else '')) + fd(k) + ' ' + xd(Xn, m)
        s = ('I^%d[%s]' % (n, core) if n > 1 else ('I[%s]' % core if n == 1 else '[%s]' % core))
        pre = ('y^%d ' % l if l > 1 else ('y ' if l == 1 else ''))
        parts.append('(%s) %s%s' % (sp.factor(c), pre, s))
    return ' + '.join(parts) if parts else '0'


def canon(r):
    """normal form: only local terms y^j F^(k) X^(m) (n = 0, l = 0) and integral terms
    I^n[y^j F X^(m)] (l = 0, F undifferentiated inside).  Uses, for power sums with the
    zero-constant convention,  y I^n[h] = I^n[y h] + n I^(n+1)[h]  and integration by parts
    on F inside the innermost integral.  Two rows are equal as functions iff their normal
    forms agree (for generic F, X)."""
    out = {}
    stack = [(key, c) for key, c in r.items()]
    while stack:
        (l, n, j, k, m, X), c = stack.pop()
        if c == 0:
            continue
        if n == 0:
            key = (0, 0, j + l, k, m, X)
            out[key] = out.get(key, 0) + c
            continue
        if l > 0:
            stack.append(((l - 1, n, j + 1, k, m, X), c))
            stack.append(((l - 1, n + 1, j, k, m, X), n * c))
            continue
        if k > 0:
            stack.append(((0, n - 1, j, k - 1, m, X), c))
            if j > 0:
                stack.append(((0, n, j - 1, k - 1, m, X), -j * c))
            stack.append(((0, n, j, k - 1, m + 1, X), -c))
            continue
        key = (0, n, j, 0, m, X)
        out[key] = out.get(key, 0) + c
    return clean(out)


def equal(r1, r2):
    return canon(add(r1, scale(r2, -1))) == {}
