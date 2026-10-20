# PROVENANCE: unchanged copy of code/G10/g10_tables.py of the audit (copied for task E of the post-audit comparison,
# code/post_audit_glavan/E_evolution). Only these comment lines were added; the code below is byte-identical.
"""g10_tables.py -- G10 helper: assembly of C Tables VIII-X entries by the rule of (55)/(E2).

    entry (raw, nu = 1) = sum_f c_f sum_(p,K) a^(p-2) Dop^N S_K[f],
    (p, K) = (3, 3) for (aa')^3 and (4, 2) + (2, 4) for (aa')^2(a^2+a'^2); Dop = -(a^2 d_a^2 + 4 a d_a).
Series versions (through a^-2, La = ln a) and exact versions (closed forms, all orders) built on
g10_engine (route L).  No output when imported.
"""
import sympy as sp
import g10_engine as G

a, La = G.a, G.La
R = sp.Rational
M = 6

_S = {}


def S(K, f, lnap=False):
    key = (K, f, lnap)
    if key not in _S:
        _S[key] = G.S_series(K, f, M, lnaprime=lnap)
    return _S[key]


def DopN(expr, N):
    for _ in range(N):
        expr = G.Dop_series(expr)
    return expr


PK = {3: [(3, 3)], 22: [(4, 2), (2, 4)]}


def row_value(p, N, coef):
    """raw entry (nu = 1) through a^-2: sum_f c_f sum_(p,K) a^(p-2) Dop^N S_K[f]  (+ ln(aa') and 1/x^2 parts)"""
    tot = 0
    for f, c in coef.items():
        if c == 0:
            continue
        if f in ('L', 'W'):
            for pp, K in PK[p]:
                tot += c*a**(pp - 2)*DopN(S(K, f), N)
        elif f == 'G':                               # gamma ln(aa')/x (printed Table II row 4, N = 0)
            assert N == 0
            for pp, K in PK[p]:
                tot += c*a**(pp - 2)*S(K, 'W', lnap=True)
        elif f == 'W2':
            pass                                     # handled as a pair at table level
        else:
            raise ValueError(f)
    return G.truncate(sp.expand(tot), 2)


def pair_value(rows):
    """W2 entries: require c33 = -2 c22 (H^4 rows) and return c22 * [a^2 S2 - 2a S3 + S4](1/x^2)."""
    c33 = sum(r[3].get('W2', 0) for r in rows if r[1] == 3)
    c22 = sum(r[3].get('W2', 0) for r in rows if r[1] == 22)
    assert all(r[2] == 0 for r in rows if 'W2' in r[3])
    if c33 == 0 and c22 == 0:
        return 0, True
    return G.truncate(c22*G.pair_W2_series(M), 2), (c33 == -2*c22)


def paper_format(expr):
    """(A, B) of a[A ln a + B] and the remainder (non-falling and falling)"""
    e = sp.expand(expr)
    A = e.coeff(a, 1).coeff(La, 1)
    B = e.coeff(a, 1).subs(La, 0)
    rest = sp.expand(e - A*a*La - B*a)
    return sp.nsimplify(A), sp.nsimplify(B), rest


def nonfalling(expr):
    return sp.sympify(sum(t for t in sp.Add.make_args(sp.expand(expr)) if G.apower(t) >= 0))


def closed_formula(N, al, be):
    return (2**N*(-al), 2**N*((3 + R(N, 2))*al - be))


def printed_rows(tab):
    out = []
    for (lab, p, N, al, be, ga) in tab:
        coef = {'L': al, 'W': be}
        if ga:
            coef['G'] = ga
        out.append((lab, p, N, coef))
    return out




# ------------------------------------------------------------------ exact (all orders) versions
_SE = {}


def S_ex(K, f, lnap=False):
    key = (K, f, lnap)
    if key not in _SE:
        _SE[key] = G.S_exact(K, f, lnaprime=lnap)
    return _SE[key]


def DopN_exact(expr, N):
    for _ in range(N):
        expr = G.Dop(expr)
    return expr


def row_exact(p, N, coef):
    tot = 0
    for f, c in coef.items():
        if c == 0 or f == 'W2':
            continue
        for pp, K in PK[p]:
            if f in ('L', 'W'):
                tot += c*a**(pp - 2)*DopN_exact(S_ex(K, f), N)
            elif f == 'G':
                tot += c*a**(pp - 2)*S_ex(K, 'W', lnap=True)
    return tot


def table_exact(rows, nu):
    tot = sum(row_exact(p, N, coef) for (_, p, N, coef) in rows)
    c22 = sum(r[3].get('W2', 0) for r in rows if r[1] == 22)
    if c22:
        tot += c22*G.pair_W2_exact()
    return nu*tot


def table_series(rows, nu):
    tot = sum(row_value(p, N, coef) for (_, p, N, coef) in rows)
    pv, okp = pair_value(rows)
    assert okp
    return sp.expand(nu*(tot + pv))
