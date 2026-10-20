"""
check_02_combination_scan.py  --  T28: which combination rule reproduces Paper C's d1-d5?

Purpose
    Test combination rules  d_i^C = s_A d_i^A + d_i^K + w d_i^X  against the printed C (35)-(39)
    (= Erratum (1)-(5)), separately for the pole, the finite rational part and the gamma coefficient.

Scan
    s_A in {-1, 0, +1};  w in {1, 8(D-1)/(D-2), (8(D-1)/(D-2))^2, 12, 144, 4(D-1), (D-2)/(8(D-1))};
    A forms {closed, expansion};  B kinetic forms {closed, expansion};  B cross forms {closed, expansion};
    also the B totals T_i in place of K_i + X_i:  s_A A + T + (w-1) X.

Method  exact SymPy Laurent coefficients at D = 4.

Expected result
    d1, d5: all three components are reproduced only by w = 8(D-1)/(D-2) (exact in D); w = 12 or 4(D-1)
            reproduce the pole and gamma but not the finite part.  (A and B-kinetic contribute 0.)
    d2: only the pole (-70/9) is reproduced (any rule with K + 12 X at the pole).
    d3: only the gamma coefficient 2163/80 is reproduced, by s_A = -1, w(4) = 12, B-kinetic expansion,
        B-cross CLOSED form (gamma -17/36, not the printed -17/9).  No rule gives the pole -563/80.
    d4: no rule reproduces any component.

Runtime  ~ 25 s.
"""
import itertools
import sympy as sp
import printed_inputs as P
from derived import laurent, D

W = {'1': 1, 'w8': 8*(D-1)/(D-2), 'w8^2': (8*(D-1)/(D-2))**2, '12': 12, '144': 144,
     '4(D-1)': 4*(D-1), '1/w8': (D-2)/(8*(D-1))}
S = {'-A': -1, '0A': 0, '+A': 1}
FORMS = ('first', 'second')


def get(tab, i, form):
    rec = tab[i]
    if form == 'first' and rec['first'] is not None:
        return rec['first']
    return rec['second']


def lmul(w, X):
    """Laurent triple of w(D) * X where X is given as a Laurent triple."""
    e = sp.series(sp.sympify(w).subs(D, 4 + sp.Symbol('e')), sp.Symbol('e'), 0, 2).removeO()
    w0, w1 = e.coeff(sp.Symbol('e'), 0), e.coeff(sp.Symbol('e'), 1)
    return (w0 * X[0], w0 * X[1] + w1 * X[0], w0 * X[2])


def add(*ts):
    return tuple(sp.nsimplify(sum(t[j] for t in ts)) for j in range(3))


LA = {(i, f): laurent(get(P.A_d, i, f)) for i in range(1, 6) for f in FORMS}
LK = {(i, f): laurent(get(P.B_K, i, f)) for i in range(1, 6) for f in FORMS}
LX = {(i, f): laurent(get(P.B_X, i, f)) for i in range(1, 6) for f in FORMS}
LT = {(i, f): laurent(get(P.B_T, i, f)) for i in range(1, 6) for f in FORMS}
LC = {i: laurent(P.TARGETS_C_d[i]) for i in range(1, 6)}
COMP = ('pole', 'finite', 'gamma')

for i in range(1, 6):
    print('==== d%d   C printed (pole, finite, gamma) = %s' % (i, LC[i]))
    hits = {c: set() for c in COMP}
    full = []
    for (sn, s), (wn, w), fa, fk, fx in itertools.product(S.items(), W.items(), FORMS, FORMS, FORMS):
        cand = add(tuple(s * c for c in LA[(i, fa)]), LK[(i, fk)], lmul(w, LX[(i, fx)]))
        m = [sp.simplify(cand[j] - LC[i][j]) == 0 for j in range(3)]
        tag = '%s w=%s A:%s K:%s X:%s' % (sn, wn, fa, fk, fx)
        for j, c in enumerate(COMP):
            if m[j]:
                hits[c].add(tag)
        if all(m):
            full.append(tag)
    for (sn, s), (wn, w), fa, ft, fx in itertools.product(S.items(), W.items(), FORMS, FORMS, FORMS):
        cand = add(tuple(s * c for c in LA[(i, fa)]), LT[(i, ft)], lmul(sp.sympify(w) - 1, LX[(i, fx)]))
        m = [sp.simplify(cand[j] - LC[i][j]) == 0 for j in range(3)]
        tag = '%s + Btotal:%s + (w-1)X, w=%s A:%s X:%s' % (sn, ft, wn, fa, fx)
        for j, c in enumerate(COMP):
            if m[j]:
                hits[c].add(tag)
        if all(m):
            full.append(tag)
    print('  rules reproducing ALL three components (%d):' % len(full))
    ws = sorted(set(t.split('w=')[1].split(' ')[0] for t in full))
    print('     weights occurring:', ws)
    for c in COMP:
        ws = sorted(set(t.split('w=')[1].split(' ')[0] for t in hits[c]))
        sa = sorted(set(t.split(' ')[0] for t in hits[c]))
        print('  %-6s reproduced by %3d rules; weights %s; A-signs %s' % (c, len(hits[c]), ws, sa))
    if i in (3,):
        print('  rules giving the gamma coefficient:')
        for t in sorted(hits['gamma']):
            print('     ', t)
