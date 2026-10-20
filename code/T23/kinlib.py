"""kinlib.py -- localization engine of T23 (identity route, uses the printed (148)-(150)).

Purpose
    Given the divergent part of a Total, t1 N (1/y)^(D-1) + t2 N (1/y)^(D-2), and an external operator
    X of (90)-(100), return the local part of X f_X as a combination of the structures
        B2 = a^2 Box^2, HB = H^2 a^2 Box, H4 = H^4 a^2, L = H^2 Lap, dB = H a d0 Box, H3d = H^3 a d0,
        LB = Lap Box,   Ld = H a^-1 Lap d0          (all acting on delta^D(x-x'))
    in units U = i H^(D-4) Gamma(D/2)/((4pi)^(D/2)(D-4)(D-3)), the unit of Tables III-V (without kappa^2).

Method (Sec. "Derivation" of notes/chapters/T23.tex)
    1. Local parts (145), (146) and N K = 4U/(D-2)^2 give
           f_X^loc = U [P + Q Box/H^2] (a^-D delta),  P = 64 t2/(D-2) - 32 t1/(D-2)^2,  Q = 32 t1/(D-2)^3
       (for general local coefficients C145, C146 the formulas in local_PQ are used).
    2. X = sum c a^p O a'^m.  The a'^m commutes with O and is moved onto delta: a'^m a^-D delta = a^(m-D) delta.
    3. O (a^n delta) with n = m - D is reduced with (148)/(149) (and Lap commuting with functions of eta);
       the prefactor a^p combines with a^n to a^2 (scalar operators) or a^0 (Lap operators).
    Any structure outside the eight above (Box^3, Lap Box^2, Lap^2) is reported under its own key.

Not independent of the paper's identities (148)-(149): the independent check is check_independent.py.
"""
import sympy as sp
from printed_inputs import D, id148, id149, OPS, LOCAL_145, LOCAL_146

def _add(d, k, v):
    d[k] = d.get(k, 0) + v

def local_PQ(t1, t2, c145=LOCAL_145, c146=LOCAL_146):
    """Coefficients P (of a^-D delta) and Q (of Box/H^2 a^-D delta) of f^loc in units U."""
    nk = 4/(D - 2)**2                     # N K / U
    P = nk*(c145*t2 + c146[1]*t1)
    Q = nk*(c146[0]*t1)
    return sp.simplify(P), sp.simplify(Q)

def reduce_op(op, n):
    """a^{s-n} O (a^n delta) in the structure basis (s = 2 for scalar O, s = 0 for Lap-type O).
    The H power of O is included (O*H^pow), so every output structure has the dimension of Box^2."""
    r = {}
    if op == '1':                        # H^4 a^2
        _add(r, 'H4', 1)
    elif op == 'B':                      # H^2 a^{2-n} Box a^n delta, (148)
        c = id148(n)
        _add(r, 'HB', c['Box']); _add(r, 'H4', c['H2']); _add(r, 'H3d', c['Hd0'])
    elif op == 'BB':                     # a^{2-n} Box^2 a^n delta, (149)
        c = id149(n)
        _add(r, 'B2', c['Box2']); _add(r, 'HB', c['H2Box']); _add(r, 'dB', c['Hd0Box'])
        _add(r, 'H3d', c['H3d0']); _add(r, 'L', c['H2Lap']); _add(r, 'H4', c['H4'])
    elif op == 'BBB':
        _add(r, 'B3', 1)                 # not a counterterm structure
    elif op == 'L':                      # H^2 a^{-n} Lap a^n delta = H^2 Lap delta
        _add(r, 'L', 1)
    elif op == 'LB':                     # a^{-n} Lap Box a^n delta, (148) with Lap commuting
        c = id148(n)
        _add(r, 'LB', c['Box']); _add(r, 'L', c['H2']); _add(r, 'Ld', c['Hd0'])
    elif op == 'LBB':
        _add(r, 'LBB', 1)
    elif op == 'LL':
        _add(r, 'LL', 1)
    elif op == 'LLB':
        _add(r, 'LLB', 1)
    else:
        raise ValueError(op)
    return r

NEXT = {'1': 'B', 'B': 'BB', 'BB': 'BBB', 'L': 'LB', 'LB': 'LBB', 'LL': 'LLB'}

def localize(X, t1, t2, c145=LOCAL_145, c146=LOCAL_146):
    """Local part of X f_X in units U, as {structure: coefficient}."""
    P, Q = local_PQ(t1, t2, c145, c146)
    out = {}
    for c, p, op, m in OPS[X]:
        n = m - D
        if P != 0:
            for k, v in reduce_op(op, n).items():
                _add(out, k, c*P*v)
        if Q != 0:
            for k, v in reduce_op(NEXT[op], n).items():
                _add(out, k, c*Q*v)
    res = {}
    for k, v in out.items():
        v = sp.factor(sp.simplify(v))
        if v != 0:
            res[k] = v
    return res

def localize_all(totals, c145=LOCAL_145, c146=LOCAL_146, operators=None):
    ops = operators or [X for X in totals]
    return {X: localize(X, totals[X][0], totals[X][1], c145, c146) for X in ops}

def column_sum(rows, keys=None):
    out = {}
    for X, r in rows.items():
        if keys is not None and X not in keys:
            continue
        for k, v in r.items():
            _add(out, k, v)
    return {k: sp.factor(sp.simplify(v)) for k, v in out.items()}

def fold_gamma3_eps3(totals, fold_g=True, fold_e=False):
    """Totals with gamma3 = 2 gamma1 + gamma2 (and optionally eps3 = 2 eps1 + eps2) eliminated."""
    t = {X: tuple(v) for X, v in totals.items()}
    if fold_g:
        g1, g2, g3 = t['gamma1'], t['gamma2'], t['gamma3']
        t['gamma1'] = (g1[0] + 2*g3[0], g1[1] + 2*g3[1])
        t['gamma2'] = (g2[0] + g3[0], g2[1] + g3[1])
        t['gamma3'] = (0, 0)
    if fold_e:
        e1, e2, e3 = t['eps1'], t['eps2'], t['eps3']
        t['eps1'] = (e1[0] + 2*e3[0], e1[1] + 2*e3[1])
        t['eps2'] = (e2[0] + e3[0], e2[1] + e3[1])
        t['eps3'] = (0, 0)
    return t
