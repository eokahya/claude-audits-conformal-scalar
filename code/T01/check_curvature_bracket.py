"""check_curvature_bracket.py -- T01 code check (1): R~ and sqrt(-g~) R~ to O(kappa^2).

Purpose
    Independent check of the pointwise O(kappa^2) expansions of R~ and of
    sqrt(-g~) R~ for g~ = eta + kappa h, and of the printed brackets
    A (12) = B (12) (labelled R~) and A (15) = B (15) (phi~^2 R~ sqrt(-g~)).
    No integration by parts is allowed anywhere (the bracket of (15)
    multiplies phi~^2), so the comparison is pointwise.

Equations checked
    A (12), A (15), B (12), B (15) (linear and quadratic parts); the derived
    R^(2) (8 terms) and (sqrt(-g)R)^(2) (10 terms) of the T01 notes.

Method
    (0) Validation of the curvature routine of jetcurv.py:
        (a) de Sitter g = a^2 eta, a = -1/(H eta), by direct symbolic
            differentiation (D = 3, 4, 5): R = D(D-1) H^2;
        (b) the jet routine against direct symbolic differentiation of a full
            random polynomial metric g = eta + kappa h(x), D = 3, kappa = 1/3,
            at x = 0 (exact rationals).
    (1) Exact R and sqrt(-g) R at a point from the 2-jet of h (exact inverse
        via adjugate/determinant, exact sqrt(-det g)), Taylor-expanded in kappa:
        D = 3 fully symbolic jet (60 independent symbols, truncated-series mode);
        D = 4, 5, 6 random rational jets (3 seeds each at D = 4, 5; 1 at D = 6),
        exact mode.  Each O(kappa^1), O(kappa^2) coefficient is compared with
        the derived and the printed brackets.
    (2) Coefficient fit: the ten coefficients of the O(kappa^2) part of R and of
        sqrt(-g) R are determined from exact data alone (random jets at D = 4
        and 5, more equations than unknowns); the solution must be unique and
        must reproduce fresh jets with zero residual.
    (3) The difference 'printed (12) minus exact R^(2)' is identified with
        (1/2) h R^(1) = (1/2)(S10 - S9).

Expected result
    All lines 'True'; fit for R^(2): (-2, 1, 1, 3/4, 1, -1, -1/2, -1/4, 0, 0);
    fit for (sqrt(-g)R)^(2): (-2, 1, 1, 3/4, 1, -1, -1/2, -1/4, -1/2, 1/2);
    printed (12) minus R^(2) = S10/2 - S9/2.

Runtime
    About 2 minutes (sympy 1.14, Apple silicon).

Run
    python3 check_curvature_bracket.py
"""
import random
import time

import sympy as sp

from jetcurv import (R, eta, random_jets, symbolic_jets, exact_series, tps_series,
                     structures, _curvature)
from printed_inputs import PRINTED

kappa = sp.Symbol('kappa')
STR = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8', 'S9', 'S10']
DER_R2 = {'S1': -2, 'S2': 1, 'S3': 1, 'S4': R(3, 4), 'S5': 1, 'S6': -1, 'S7': R(-1, 2), 'S8': R(-1, 4), 'S9': 0, 'S10': 0}
DER_SR2 = dict(DER_R2); DER_SR2['S9'] = R(-1, 2); DER_SR2['S10'] = R(1, 2)
PR_QUAD = PRINTED['A12']['value']['quadratic']           # = A (15) = B (12) = B (15) bracket


def comb(coeffs, S):
    return sp.expand(sum(sp.sympify(coeffs[k]) * S[k] for k in STR))


def ricci_direct(g, X):
    """Ricci scalar by direct symbolic differentiation (textbook formulas, MTW signs)."""
    Dm = len(X)
    gi = g.inv()
    Gam = [[[sp.Rational(1, 2) * sum(gi[r, s] * (sp.diff(g[s, n], X[m]) + sp.diff(g[s, m], X[n]) - sp.diff(g[m, n], X[s]))
                                    for s in range(Dm)) for n in range(Dm)] for m in range(Dm)] for r in range(Dm)]
    Ric = sp.zeros(Dm, Dm)
    for m in range(Dm):
        for n in range(Dm):
            t = sum(sp.diff(Gam[r][m][n], X[r]) for r in range(Dm)) - sum(sp.diff(Gam[r][r][m], X[n]) for r in range(Dm))
            t += sum(Gam[r][r][l] * Gam[l][m][n] for r in range(Dm) for l in range(Dm))
            t -= sum(Gam[r][n][l] * Gam[l][r][m] for r in range(Dm) for l in range(Dm))
            Ric[m, n] = t
    return sum(gi[m, n] * Ric[m, n] for m in range(Dm) for n in range(Dm))


t0 = time.time()
print('== (0a) curvature routine on de Sitter, g = a^2 eta, a = -1/(H eta) ==')
Hs = sp.Symbol('H', positive=True)
for Dm in (3, 4, 5):
    X = sp.symbols(f'x0:{Dm}')
    a = -1 / (Hs * X[0])
    g = sp.diag(*([-a ** 2] + [a ** 2] * (Dm - 1)))
    Rv = sp.simplify(ricci_direct(g, X))
    print(f'  D={Dm}: R = {Rv}   == D(D-1)H^2: {sp.simplify(Rv - Dm * (Dm - 1) * Hs ** 2) == 0}')

print('== (0b) jet routine versus direct differentiation, random polynomial h(x), D=3, kappa=1/3, x=0 ==')
rng = random.Random(11)
Dm = 3
X = sp.symbols('x0:3')
hpoly = sp.zeros(Dm, Dm)
for m in range(Dm):
    for n in range(m, Dm):
        p = R(rng.randint(-5, 5), rng.randint(1, 4))
        p += sum(R(rng.randint(-5, 5), rng.randint(1, 4)) * X[l] for l in range(Dm))
        p += sum(R(rng.randint(-5, 5), rng.randint(1, 4)) * X[l] * X[r] for l in range(Dm) for r in range(l, Dm))
        hpoly[m, n] = p; hpoly[n, m] = p
kv = R(1, 3)
gfull = eta(Dm) + kv * hpoly
Rdir = ricci_direct(gfull, X)
Rdir0 = sp.nsimplify(sp.simplify(Rdir.subs({x: 0 for x in X})))
h0 = [[hpoly[m, n].subs({x: 0 for x in X}) for n in range(Dm)] for m in range(Dm)]
h1 = [[[sp.diff(hpoly[m, n], X[l]).subs({x: 0 for x in X}) for l in range(Dm)] for n in range(Dm)] for m in range(Dm)]
h2 = [[[[sp.diff(hpoly[m, n], X[l], X[r]).subs({x: 0 for x in X}) for r in range(Dm)] for l in range(Dm)]
       for n in range(Dm)] for m in range(Dm)]
gl = sp.Matrix(Dm, Dm, lambda m, n: eta(Dm)[m, n] + kv * h0[m][n])
gl1 = [[[kv * h1[m][n][l] for l in range(Dm)] for n in range(Dm)] for m in range(Dm)]
gl2 = [[[[kv * h2[m][n][l][r] for r in range(Dm)] for l in range(Dm)] for n in range(Dm)] for m in range(Dm)]
Rjet = sp.nsimplify(sp.simplify(_curvature(gl, gl1, gl2, gl.inv(), Dm)))
print(f'  R(direct) = {Rdir0}\n  R(jets)   = {Rjet}\n  equal: {sp.simplify(Rdir0 - Rjet) == 0}')
print(f'  [{time.time() - t0:.1f} s]')


def compare(series, S, tag):
    R1 = S['R1']
    ok = {}
    ok['R^(0) = 0'] = series['R'][0] == 0
    ok['R^(1) = R1'] = sp.expand(series['R'][1] - R1) == 0
    ok['R^(2) = derived R2 (8 terms)'] = sp.expand(series['R'][2] - comb(DER_R2, S)) == 0
    ok['(sqrt(-g)R)^(1) = R1'] = sp.expand(series['sqrtgR'][1] - R1) == 0
    ok['(sqrt(-g)R)^(2) = derived SR2 (10 terms)'] = sp.expand(series['sqrtgR'][2] - comb(DER_SR2, S)) == 0
    ok['printed (12)/(15) bracket = (sqrt(-g)R)^(2)'] = sp.expand(series['sqrtgR'][2] - comb(PR_QUAD, S)) == 0
    ok['printed (12) bracket = R^(2) [label R~]'] = sp.expand(series['R'][2] - comb(PR_QUAD, S)) == 0
    diff = sp.expand(comb(PR_QUAD, S) - series['R'][2])
    ok['printed (12) - R^(2) == (1/2)(S10 - S9)'] = sp.expand(diff - R(1, 2) * (S['S10'] - S['S9'])) == 0
    print(f'  {tag}:')
    for k_, v_ in ok.items():
        print(f'      {k_:48s} {v_}')
    return ok


print('== (1) exact expansion versus derived and printed brackets ==')
t1 = time.time()
(jets, syms) = symbolic_jets(3)
ser = tps_series(*jets, 3, kappa)
S = structures(*jets, 3)
compare(ser, S, f'D=3, fully symbolic 2-jet ({len(syms)} symbols)')
print(f'  [{time.time() - t1:.1f} s]')
for Dm, seeds in ((4, (1, 2, 3)), (5, (4, 5, 6)), (6, (7,))):
    for sd in seeds:
        t1 = time.time()
        rng = random.Random(sd)
        jets = random_jets(Dm, rng)
        ser = exact_series(*jets, Dm, kappa)
        S = structures(*jets, Dm)
        compare(ser, S, f'D={Dm}, random rational jet, seed {sd} [{time.time() - t1:.1f} s]')

print('== (2) coefficient fit from exact data alone (D = 4 and 5) ==')
c = sp.symbols('c1:11')
eqR, eqSR = [], []
fresh = []
for Dm, seeds in ((4, range(100, 108)), (5, range(200, 206))):
    for sd in seeds:
        rng = random.Random(sd)
        jets = random_jets(Dm, rng)
        ser = exact_series(*jets, Dm, kappa)
        S = structures(*jets, Dm)
        row = sum(ci * S[k] for ci, k in zip(c, STR))
        eqR.append(sp.expand(row - ser['R'][2]))
        eqSR.append(sp.expand(row - ser['sqrtgR'][2]))
for Dm, sd in ((4, 999), (5, 998)):
    rng = random.Random(sd)
    jets = random_jets(Dm, rng)
    fresh.append((exact_series(*jets, Dm, kappa), structures(*jets, Dm)))
for name, eqs, key in (('R^(2)', eqR, 'R'), ('(sqrt(-g)R)^(2)', eqSR, 'sqrtgR')):
    A, bvec = sp.linear_eq_to_matrix(eqs, c)
    sol = sp.linsolve((A, bvec), c)
    print(f'  {name}: {len(eqs)} equations, rank {A.rank()} -> solution {list(sol)}')
    (vals,) = list(sol)
    resid = [sp.expand(sum(v * S_[k] for v, k in zip(vals, STR)) - ser_[key][2]) for ser_, S_ in fresh]
    print(f'      residual on two fresh jets (D=4, D=5): {resid}')

print(f'total runtime {time.time() - t0:.1f} s')
