"""check_G09_engine.py -- G09 (a): validation of the contact-content engine g09lib.py.

Purpose
    G09 computes the delta-function content of D = 4 distributions  sum_r O_r[g_r]  built from the rows of
    A Table IV, B Table VI and B Table X (operators Box, Lap with a, a' factors acting on ln x/x, 1/x, ln x).
    This script checks every ingredient of the engine against independent results before it is used.

Checks
  (E1) Residues: Res_{s=s0} x^-s from the Taylor/E-recursion engine (a'^gamma expanded about eta, recursion for
       Deta^j (Dx^2)^-s) equals the de Sitter-invariant recursion obtained from the pointwise identity
       Box/H^2 y^-p = 4p(p-1) y^-p-1 + p(3-p) y^-p  (D = 4 case of the y-calculus of A (105)), s0 = 2..6.
  (E2) Transposition: Res a^b a'^a x^-s is the transpose of Res a^a a'^b x^-s (x is symmetric), all
       a, b <= 4, s0 = 2..5.  Tests the a'-Taylor expansion against the a-side placement.
  (E3) A (105)/(109) at D = 4: Box(1/x) = 2 H^2/x + 16 pi^2 i H^-2 a^-4 delta^4, i.e. the delta coefficient of
       (109) evaluated at D = 4 (and Res[y^(D/2-2) f] (105) with f = 4/y).
  (E4) T10 invariant images: the contact content of (aa')^3 H^(4-2k) Box^k [1/x], k = 1, 2, 3, equals
       16 pi^2 i H^-4 sum_m (2)^(k-1-m) J_m with J_0 = S3, J_1 = V[I2], J_2 = V[I1] of T10 corrected output (3)
       at D = 4 (V[I1] = S1 + 4 S3 + 8 S4 + 4 S5 - 4 S6, V[I2] = S2 + 2 S3 + 2 S6).
  (E5) Pole cancellation: for every row type that occurs in the tables (Box^0..4 with p3, p2s; Lap Box^0..2 with
       p2, p1s; Lap^2 with p1; on 1/x, ln x/x, ln x; the (a-a')^2/x^2 pair) the residues of the pointwise
       expansion cancel at nu0: sum_M C_M(nu0) R_M = 0.  (Required because x^-nu is locally integrable.)
  (E6) Pointwise engine against explicit coordinates: Lap^j Box^k [x^-nu] times a-structure, from the engine,
       versus direct sympy differentiation in conformal coordinates (eta, r), Box = -a^-2 d_eta^2 - 2H a^-1 d_eta
       + a^-2 Lap, at nu = 7/10 and two sample points.
  (E7) S basis: the transposition matrix reproduces T10's symmetric subspace s5 = 4 s1, s6 = 2 s2 - 4 s1, s9 = 4 s7.
Method: exact sympy (E1-E5, E7); mpmath at 30 digits for (E6).
Expected: all checks True.  Runtime: about 15 s.
Run: cd code/G09 && python3 check_G09_engine.py
"""
import mpmath as mp
import sympy as sp

from g09lib import (a, ap, H, nu, I, PI2, DELTA, S, SNAMES, SIGMA_UNIT, residue, ladd, lmul, lbox, row_content,
                    pointwise, decompose, transpose)

mp.mp.dps = 30
R = sp.Rational
ALL = True


def report(label, ok):
    global ALL
    ALL &= bool(ok)
    print('   %-96s %s' % (label, 'OK' if ok else 'FAIL'))


# (E1) --------------------------------------------------------------------------------------------------
print('(E1) residues of x^-s: Taylor/E-recursion engine vs de Sitter-invariant recursion')


def res_y(s0):
    if s0 == 2:
        return lmul(I*PI2/H**4*a**-4, DELTA)                 # Res_2 y^-s = (i pi^2/H^4) a^-4 delta^4
    n = s0 - 3
    prev = res_y(s0 - 1)
    t = ladd(lmul(1/H**2, lbox(prev)), prev, -(n + 2)*(1 - n))
    return lmul(R(1, 4*(n + 2)*(n + 1)), t)


for s0 in range(2, 7):
    d = ladd(residue(0, 0, s0), lmul(4**s0, res_y(s0)), -1)
    report('Res_{s=%d} x^-s: engine - 4^s (dS recursion) = 0' % s0, d == {})

# (E2) --------------------------------------------------------------------------------------------------
print('(E2) transposition of residues')
bad = 0
for s0 in range(2, 6):
    for al in range(5):
        for be in range(5):
            if ladd(residue(be, al, s0), transpose(residue(al, be, s0)), -1) != {}:
                bad += 1
report('Res a^b a\'^a x^-s = transpose(Res a^a a\'^b x^-s) for a, b <= 4, s0 = 2..5 (failures: %d)' % bad, bad == 0)

# (E3) --------------------------------------------------------------------------------------------------
print('(E3) A (105)/(109) at D = 4')
Dsym = sp.Symbol('D')
c109 = (4*sp.pi)**(Dsym/2)*H**(-Dsym)/sp.gamma(Dsym/2 - 1)            # (109): Box/H^2 (4/y)^(D/2-1) > c109 i delta/a^D
c105 = 4*4*sp.pi**(Dsym/2)*H**(2 - Dsym)/sp.gamma(Dsym/2 - 1)        # (105) with f = 4/y: Res[y^(D/2-2) f] = 4
L = row_content((1, sp.Integer(1), 0, 1, 0, 'om'))                     # Box [1/x]
expected = 16*I*PI2/(H**2*a**4)
print('   engine: Box[1/x] contact content =', L)
report('engine = 16 pi^2 i H^-2 a^-4 delta^4', ladd(L, {(0, 0): expected}, -1) == {})
report('(109) at D = 4: H^2 * c109 * i a^-4 = engine', sp.simplify((H**2*c109*I/a**4).subs(Dsym, 4) - expected) == 0)
report('(105) at D = 4 with f = 4/y gives the same', sp.simplify((c105*I/a**4).subs(Dsym, 4) - expected) == 0)

# (E4) --------------------------------------------------------------------------------------------------
print('(E4) T10 invariant images V[I1], V[I2], S3 from (aa\')^3 Box^k [1/x]')
VI1 = {'S1': 1, 'S3': 4, 'S4': 8, 'S5': 4, 'S6': -4}
VI2 = {'S2': 1, 'S3': 2, 'S6': 2}
J = {0: {'S3': 1}, 1: VI2, 2: VI1}
for k in (1, 2, 3):
    L = row_content((1, (a*ap)**3, 4 - 2*k, k, 0, 'om'))
    s, _ = decompose(L, SIGMA_UNIT)
    exp = {}
    for m in range(k):
        for nm, v in J[m].items():
            exp[nm] = exp.get(nm, 0) + 16*2**(k - 1 - m)*v
    ok = all(sp.simplify(s[nm] - exp.get(nm, 0)) == 0 for nm in SNAMES)
    report('k = %d: %s' % (k, {n: v for n, v in s.items() if v != 0}), ok)

# (E5) --------------------------------------------------------------------------------------------------
print('(E5) pole cancellation for every row type (exception raised inside row_content if it fails)')
p3, p2s, p2, p1s, p1 = (a*ap)**3, (a*ap)**2*(a**2 + ap**2), (a*ap)**2, a*ap*(a**2 + ap**2), a*ap
types = []
for astr in (p3, p2s):
    for k in range(5):
        for g in ('om', 'lam'):
            types.append((1, astr, 4 - 2*k, k, 0, g))
for astr in (p2, p1s):
    for k in range(3):
        for g in ('om', 'lam', 'ell'):
            types.append((1, astr, 2 - 2*k, k, 1, g))
for g in ('om', 'lam', 'ell'):
    types.append((1, p1, 0, 0, 2, g))
types.append((1, p2*(a - ap)**2, 4, 0, 0, 'w2'))
nfail = 0
for row in types:
    try:
        row_content(row)
    except ValueError:
        nfail += 1
report('%d row types, pole check failures: %d' % (len(types), nfail), nfail == 0)

# (E6) --------------------------------------------------------------------------------------------------
print('(E6) pointwise engine vs explicit coordinates (nu = 7/10)')
eta, etap, r = sp.symbols('eta etap r', real=True)
Hs = sp.Symbol('Hs', positive=True)
A_ = -1/(Hs*eta)
Ap_ = -1/(Hs*etap)
X_ = A_*Ap_*Hs**2*(r**2 - (eta - etap)**2)/4


def box(F):
    return -A_**-2*sp.diff(F, eta, 2) - 2*Hs/A_*sp.diff(F, eta) + A_**-2*(sp.diff(F, r, 2) + 2/r*sp.diff(F, r))


def lap(F):
    return sp.diff(F, r, 2) + 2/r*sp.diff(F, r)


nuv = R(7, 10)
pts = [{Hs: R(13, 10), eta: -R(5, 4), etap: -R(9, 2), r: R(109, 20)},
       {Hs: R(7, 10), eta: -R(3, 2), etap: -R(7, 2), r: R(21, 5)}]
for astr_s, astr_c, k, j, lab in [(p3, (A_*Ap_)**3, 3, 0, "(aa')^3 Box^3"), (p2s, (A_*Ap_)**2*(A_**2 + Ap_**2), 2, 0,
                                   "(aa')^2 s Box^2"), (p2, (A_*Ap_)**2, 2, 1, "(aa')^2 Lap Box^2"),
                                  (p1s, A_*Ap_*(A_**2 + Ap_**2), 1, 1, "(aa') s Lap Box"), (p1, A_*Ap_, 0, 2, "aa' Lap^2")]:
    F = X_**(-nuv)
    for _ in range(k):
        F = box(F)
    for _ in range(j):
        F = lap(F)
    direct = astr_c*F
    pw = pointwise(astr_s, 0, k, j)
    eng = sum(C.subs(nu, nuv)*a**al*ap**be*sp.Symbol('xx')**(-nuv - i) for (al, be, i), C in pw.items())
    worst = 0
    for pt in pts:
        av, apv = A_.subs(pt), Ap_.subs(pt)
        dv = mp.mpf(sp.N(direct.subs(pt), 40))
        ev = mp.mpf(sp.N(eng.subs({a: av, ap: apv, H: pt[Hs], sp.Symbol('xx'): X_.subs(pt)}), 40))
        worst = max(worst, abs(dv - ev)/abs(dv))
    report('%-22s relative difference %s' % (lab, mp.nstr(worst, 3)), worst < mp.mpf(10)**-25)

# (E7) --------------------------------------------------------------------------------------------------
print('(E7) S basis: symmetric subspace from the transposition matrix')
k_ = sp.symbols('k1:10')
gen = {}
for nm, kk in zip(SNAMES, k_):
    gen = ladd(gen, S[nm], kk)
diffK = ladd(gen, transpose(gen), -1)
eqs = []
for key, v in diffK.items():
    num, _ = sp.fraction(sp.together(v))
    eqs += sp.Poly(sp.expand(num), a).coeffs()
sol = sp.solve(eqs, k_, dict=True)[0]
print('   K = K^T  <=>', sol)
rel = [k_[4] - 4*k_[0], k_[5] - 2*k_[1] + 4*k_[0], k_[8] - 4*k_[6]]
ok = all(sp.simplify(e.subs(sol)) == 0 for e in rel) and len(sol) == 3
report('symmetric kernels: k5 = 4 k1, k6 = 2 k2 - 4 k1, k9 = 4 k7 (T10, D = 4), 6-dimensional', ok)

print('\nALL ENGINE CHECKS PASSED:', ALL)
