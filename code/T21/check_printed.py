"""check_printed.py -- T21: pointwise test of the PRINTED rows (3A), (3C), (4A), (4C) of Tables XXI-XXXI.

Purpose / equations checked
  For each label L, the printed rows f_op(L) with the printed header coefficients h_op(L) must give
      Sum_op h_op(L) op[f_op(L)] = c104(L) * T_L      (convention -iM^2 = +kappa~^2 Sum op f)
  with T_3A = T34[A], T_3C = T34[C], T_4A = T56[A], T_4C = T56[C] and c104 = (-C2, C3, C4, -C4)
  read from (B 104).  Since h_op(L)/c104(L) = +-1 or 0, the test is Sum_op sigma_op op[f_op] = T_L.
  Variants test the suspected typos: header +C2 f_eps1(3A) (XXVIII), missing +C4 f_eps3(4A) (XXX),
  I^3[FA^(2)] -> I^3[FA^(3)] in f_zeta(4A), f_zeta(4C) (XXXI), the A'' inside f_eps1(4C) (XXVIII),
  and a sign flip of f_alpha(4A).  Controls: rows (1A) and (7A) (purely spatial terms of (104),
  outside the T21 scope), which test the conventions of the machinery.
Method
  Exact: generic powers F = y^p, A = y^q, C = y^s with p, q, s, D symbolic; both sides reduced to the
  structure functions (P, Q, R) (t21lib.struct / AB engine); the residual (printed - true) is printed
  by power offset k (coefficient of y^(p+q+k)).  The residual is also evaluated at the physical
  leading powers p = q = 1 - D/2 and at D = 4.  The overall sign is tested by the most singular offset.
Expected result: the controls pass; the printed (3A), (3C), (4A), (4C) sets FAIL (see the notes).
Runtime: about 30 s.
"""
import sympy as sp
from t21lib import D, PS, brute_T34_T56, struct_sum, gen_FX, evaluate, OPNAMES, a, b, y, lap, d0, d0p, OPS
import printed_targets as PT
import derived as DV

p, q, s, q2 = sp.symbols('p q s q2')
F, A = gen_FX(p, q)
_, Cf = gen_FX(p, s)
_, A2 = gen_FX(p, q2)          # an independent function, for the literal A'' in f_eps1(4C)
b34A, b56A = brute_T34_T56(F, A, D)
b34C, b56C = brute_T34_T56(F, Cf, D)
C104 = {'3A': -PT.C2s, '3C': PT.C3s, '4A': PT.C4s, '4C': -PT.C4s}


def sigmas(lab):
    tabs = [t for t in PT.ROWS_A if lab.replace('C', 'A') in PT.ROWS_A[t]]
    out = {}
    for t in tabs:
        h = PT.HEADERS[t].get(lab)
        out[t] = 0 if h is None else sp.simplify(h / C104[lab])
    return out


def residual(lab, sig, rows, X, brute):
    rowsP = {t: evaluate(rows[t], F, X, D, XA=A2) for t in sig}
    S = struct_sum(rowsP, sig, D)
    return [(S[i] - brute[i]).simplify() for i in range(3)]


def show(name, res, base):
    ok = all(r.is_zero() for r in res)
    print('  %-58s %s' % (name, 'EXACT' if ok else 'FAILS'))
    if not ok:
        for nm, r in zip('PQR', res):
            ks = sorted([sp.nsimplify(k - base) for k in r.t], key=str)
            print('      %s: residual at offsets %s' % (nm, ks))
    return ok


def lead(res, base, offs):
    out = {}
    for nm, r in zip('PQR', res):
        for k, c in r.t.items():
            kk = sp.simplify(k - base)
            if kk in offs:
                out[(nm, kk)] = sp.factor(c)
    return out


def physical(res, X0):
    """residual at p = 1 - D/2 and X = y^(1-D/2):  coefficients of y^(2-D+k), and at D = 4."""
    out = {}
    for nm, r in zip('PQR', res):
        rr = r.subs({p: 1 - D / 2, X0: 1 - D / 2}).simplify()
        for k, c in rr.t.items():
            kk = sp.simplify(k - (2 - D))
            out[(nm, kk)] = (sp.factor(c), sp.nsimplify(sp.limit(c, D, 4)))
    return out


print('=== controls (outside T21 scope): rows (1A), (7A) of Tables XXVIII, XXXI ===')
F_, A_ = F, A
G_rows = {
    '1A': {'eps1': "4*(D-1)*I(F1*A1) - 4*(D+1)*I(F1*A2,2)", 'zeta': "-2*(I(F*A3,3)-I(F*A2,2))"},
    '7A': {'eps1': "4*I(F1*A1) - 4*(D+1)*I(F1*A2,2)", 'zeta': "-2*(I(F*A3,3)-I(F*A2,2))"}}
# brute force of the spatial terms at D generic via the sympy representation, numeric (D = 4, 5)
R = sp.Rational
for DD in (sp.Integer(4), sp.Integer(5)):
    Fp, Xp = gen_FX(R(-7, 5), R(3, 7))
    m = DD / 2 - 1
    G = (a * b)**m * Fp.expr()
    Ae = Xp.expr()
    Qf = a * b * (y - 2) + a**2 + b**2
    div = lambda h: h * 2 * (DD - 1) * a * b + sp.diff(h, y) * 4 * Qf
    Gy = sp.diff(G, y)
    t1 = 2 * div(Gy * lap(Ae, DD))                                     # (1/C1) x 1st term of (104)
    t7 = 2 * div(Gy * (4 * Qf * sp.diff(Ae, y, 2) + 2 * a * b * sp.diff(Ae, y)))   # (1/C1) x (11th+12th)
    O = OPS(DD)
    pt = {a: R(3, 2), b: R(5, 7), y: R(13, 10)}
    for lab, T in (('1A', t1), ('7A', t7)):
        Ssum = sum(O[t](evaluate(rw, Fp, Xp, DD).expr()) for t, rw in G_rows[lab].items())
        v1, v2 = sp.N(T.subs(pt), 25), sp.N(Ssum.subs(pt), 25)
        print('  D=%s (%s): term %s   rows %s   %s' % (DD, lab, v1, v2, 'OK' if abs(v1 - v2) < 1e-20 else 'FAIL'))

print('\n=== printed (3A), (3C): T34 ===')
sig3A = sigmas('3A')
print('  sigma (h/c104) as printed, (3A):', sig3A)
rowsA3 = {t: PT.ROWS_A[t]['3A'] for t in sig3A}
rowsC3 = {t: PT.ROWS_C[t]['3C'] for t in sig3A}
baseA, baseC = p + q, p + s
r3A0 = residual('3A', sig3A, rowsA3, A, b34A)
show('(3A) printed', r3A0, baseA)
print('      most singular offsets:', lead(r3A0, baseA, (-3,)))
sig3Af = dict(sig3A); sig3Af['eps1'] = 1
r3A1 = residual('3A', sig3Af, rowsA3, A, b34A)
show('(3A) with header -C2 f_eps1(3A)', r3A1, baseA)
print('      residual (3A, corrected header), by offset:')
for kk, c in sorted(lead(r3A1, baseA, (-3, -2, -1, 0)).items(), key=str):
    print('        ', kk, c)
print('      at p = q = 1-D/2 (coefficient of y^(2-D+k); value at D=4):')
for kk, c in sorted(physical(r3A1, q).items(), key=str):
    print('        ', kk, c)
r3Am = residual('3A', {t: -v for t, v in sig3Af.items()}, rowsA3, A, b34A)
print('      overall sign test: with -kappa~^2 (130) the residual has offsets',
      sorted({sp.simplify(k - baseA) for rr in r3Am for k in rr.t}, key=float))
sig3C = sigmas('3C')
print('  sigma as printed, (3C):', sig3C)
r3C = residual('3C', sig3C, rowsC3, Cf, b34C)
show('(3C) printed', r3C, baseC)
same = all((r3C[i] - r3A1[i].subs({q: s})).is_zero() for i in range(3))
print('  (3C) residual = (3A, corrected header) residual with A -> C :', same)

print('\n=== printed (4A), (4C): T56 ===')
sig4A = sigmas('4A')
print('  sigma as printed, (4A):', sig4A)
rowsA4 = {t: PT.ROWS_A[t]['4A'] for t in sig4A}
r = residual('4A', sig4A, rowsA4, A, b56A)
show('(4A) printed (eps3 row omitted from header)', r, baseA)
print('      leading offsets:', lead(r, baseA, (-4,)))
sigE = dict(sig4A); sigE['eps3'] = 1
r = residual('4A', sigE, rowsA4, A, b56A)
show('(4A) with +C4 f_eps3(4A)', r, baseA)
rowsZ = dict(rowsA4); rowsZ['zeta'] = PT.VARIANTS[('zeta', '4A', 'I3[FA(3)]')]
r = residual('4A', sig4A, rowsZ, A, b56A)
show('(4A) with I^3[FA^(3)] in f_zeta(4A)', r, baseA)
r4A2 = residual('4A', sigE, rowsZ, A, b56A)
show('(4A) with both corrections', r4A2, baseA)
print('      residual (4A, both corrections), offsets -3, -2:')
for kk, c in sorted(lead(r4A2, baseA, (-3, -2)).items(), key=str):
    print('        ', kk, c)
print('      at p = q = 1-D/2 (coefficient of y^(2-D+k); value at D=4):')
for kk, c in sorted(physical(r4A2, q).items(), key=str):
    print('        ', kk, c)
sigAl = dict(sigE); sigAl['alpha'] = -1
r = residual('4A', sigAl, rowsZ, A, b56A)
show('(4A) both corrections + sign flip of f_alpha(4A)', r, baseA)
r4Am = residual('4A', {t: -v for t, v in sigE.items()}, rowsZ, A, b56A)
print('      overall sign test: with -kappa~^2 (130) the residual has offsets',
      sorted({sp.simplify(k - baseA) for rr in r4Am for k in rr.t}, key=float))

sig4C = sigmas('4C')
print('  sigma as printed, (4C):', sig4C)
rowsC4 = {t: PT.ROWS_C[t]['4C'] for t in sig4C}
r = residual('4C', sig4C, rowsC4, Cf, b56C)
show('(4C) printed (literal A\'\' in f_eps1(4C) kept)', r, baseC)
rowsC4f = dict(rowsC4)
rowsC4f['eps1'] = PT.ROWS_A['eps1']['4A']                    # A'' -> C''
rowsC4f['zeta'] = PT.VARIANTS[('zeta', '4A', 'I3[FA(3)]')]
sigCE = dict(sig4C); sigCE['eps3'] = 1
r4C = residual('4C', sigCE, rowsC4f, Cf, b56C)
show('(4C) with A\'\'->C\'\', +C4 f_eps3, zeta fix', r4C, baseC)
same = all((r4C[i] - r4A2[i].subs({q: s})).is_zero() for i in range(3))
print('  (4C) residual = (4A) residual with A -> C :', same)
