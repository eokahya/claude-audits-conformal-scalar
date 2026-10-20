"""check_cc_kernel_vanishes.py -- key check 1 (Paper A): the conformal-conformal 3-point kernel vanishes at D = 4.

Paper A = S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 90, 124054 (2014), arXiv:1409.7753.  Findings S5 and S1.

The claim.  In the rescaled frame the conformal-conformal (CC-CC) 3-point part of the self-mass-squared is
    -i M~^2_3pt(x;x') = -4 kappa~^2 * iDelta_cf(x;x') * < R1(x) R1(x') >_0 ,
with R1 = d_mu d_nu h^{mu nu} - d^2 h the linearized Ricci scalar (-4 kappa~^2 is the corrected normalization, S1).
So for x != x' the kernel vanishes exactly when
    <R1 R1'> = Pi_{mu nu}(d) Pi_{rho sigma}(d') <h^{mu nu}(x) h^{rho sigma}(x')>_0 = 0,
    Pi_{mu nu}(d) = d_mu d_nu - eta_{mu nu} d^2 .
The graviton propagator of Papers A, B is sum_{I=A,B,C} T^I_{mu nu rho sigma} iDelta_I (A (42)-(46)).  At D = 4, in
units N = H^2/(16 pi^2) with H = 1:  iDelta_A = 4/y - 2 ln y + 2 ln(aa') + const,  iDelta_B = iDelta_C = 4/y,
y = aa'[|x - x'|^2 - (eta - eta')^2],  a = -1/eta.

Part 1  Pointwise, straight from the definition: the full sum over (mu, nu, rho, sigma) in exact rational arithmetic
        at three spacelike points and one timelike point.  Controls: each propagator type alone, or T^C changed by
        1 %, gives a nonzero result.
Part 2  Exact for every x != x': with d_mu -> p_mu the same contraction collapses to seven structures in d_0, d_0'
        and nabla^2 (the bracket of A (66) with the coefficients of A (60)); on the D = 4 propagators it is 0.
Consequence: Paper A's Table IV (its claimed finite nonlocal physical result) must vanish; the printed one does not
(global test G02).  Limits: Part 2 is exact in the reduced form; Part 1 tests the unreduced sum at sample points.
Audit code: ../T08/check_RR_D4.py, ../T11/check_bracket_D4.py, ../T12/, ../G02/.   Runtime: about 5 s (sympy).
Each output line states a claim of the audit; PASS means that this script reproduces it.
"""
import itertools
import sympy as sp

ETA = (-1, 1, 1, 1)                                   # eta_{mu nu} = diag(-1, 1, 1, 1)
eta, etap, x1, x2, x3, r = sp.symbols('eta etap x1 x2 x3 r', real=True)
X = (eta, x1, x2, x3)                                 # the point x;  x' = (eta', 0, 0, 0)
R_ = sp.Rational
ok_all = True

def report(ok, text):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(('PASS  ' if ok else 'FAIL  ') + text)

ebar = lambda m, n: 1 if (m == n and m > 0) else 0    # spatial metric eta-bar_{mu nu}
d0 = lambda m: 1 if m == 0 else 0                     # delta^0_mu

def T_up(I, m, n, s, t, c_C=1):
    """Tensor factors A (44)-(46) at D = 4 with all four indices raised (eta is diagonal)."""
    if I == 'A':      # 2 ebar_mu(rho ebar_sigma)nu - 2/(D-3) ebar_mu nu ebar_rho sigma
        v = ebar(m, s)*ebar(t, n) + ebar(m, t)*ebar(s, n) - 2*ebar(m, n)*ebar(s, t)
    elif I == 'B':    # -4 delta^0_(mu ebar_nu)(rho delta^0_sigma), unit-weight symmetrization
        v = -sum(d0(i)*ebar(j, k)*d0(l) for i, j in ((m, n), (n, m)) for k, l in ((s, t), (t, s)))
    else:             # 2/((D-2)(D-3)) [(D-3) d0 d0 + ebar]_{mu nu} [(D-3) d0 d0 + ebar]_{rho sigma}
        v = c_C*(d0(m)*d0(n) + ebar(m, n))*(d0(s)*d0(t) + ebar(s, t))
    return ETA[m]*ETA[n]*ETA[s]*ETA[t]*v

# ------------------------------------------------------------------ Part 1: pointwise, from the definition
a, ap = -1/eta, -1/etap
y = a*ap*(x1**2 + x2**2 + x3**2 - (eta - etap)**2)
PROP = {'A': 4/y - 2*sp.log(y) + 2*sp.log(a*ap), 'B': 4/y, 'C': 4/y}
PAIRS = [(m, n) for m in range(4) for n in range(m, 4)]
dp = lambda f, m: sp.diff(f, etap) if m == 0 else -sp.diff(f, X[m])   # d'_mu (f depends on x - x' in space)

def fourth_derivatives(G):
    """d_m d_n d'_s d'_t G for m <= n, s <= t (four derivatives each, so no logarithm survives)."""
    return {(m, n, s, t): sp.diff(dp(dp(G, s), t), X[m], X[n]) for s, t in PAIRS for m, n in PAIRS}

DER = {I: fourth_derivatives(G) for I, G in PROP.items()}

def contraction_terms(I, pt, c_C=1):
    """The nonzero products T^{mu nu rho sigma} [Pi_{mu nu}(d) Pi_{rho sigma}(d') iDelta_I] at the point pt."""
    val = {k: v.subs(pt) for k, v in DER[I].items()}
    V = lambda m, n, s, t: val[(min(m, n), max(m, n), min(s, t), max(s, t))]
    e = lambda m, n: ETA[m] if m == n else 0
    terms = []
    for m, n, s, t in itertools.product(range(4), repeat=4):
        c = T_up(I, m, n, s, t, c_C)
        if c:
            pipi = (V(m, n, s, t) - e(s, t)*sum(ETA[k]*V(m, n, k, k) for k in range(4))
                    - e(m, n)*sum(ETA[k]*V(k, k, s, t) for k in range(4))
                    + e(m, n)*e(s, t)*sum(ETA[k]*ETA[l]*V(k, k, l, l) for k in range(4) for l in range(4)))
            terms.append(c*pipi)
    return terms

POINTS = {'P1 spacelike': (R_(-7, 10), R_(-13, 10), R_(1, 2), R_(3, 5), R_(1, 3)),
          'P2 spacelike': (R_(-1), R_(-2), R_(1), R_(1, 7), R_(1, 2)),
          'P3 spacelike': (R_(-3, 2), R_(-2, 5), R_(2), R_(-1, 3), R_(5, 4)),
          'P4 timelike ': (R_(-1, 2), R_(-2), R_(1, 3), R_(1, 4), R_(1, 5))}
print('Part 1: <R1 R1\'> from the full index sum, exact (units N^2 = (H^2/16pi^2)^2, H = 1)')
zero, ctrl = True, True
for name, vals in POINTS.items():
    pt = dict(zip((eta, etap, x1, x2, x3), vals))
    per = {I: contraction_terms(I, pt) for I in 'ABC'}
    tot = sum(sum(v) for v in per.values())
    big = max(abs(t) for v in per.values() for t in v)
    alone = [sum(per[I]) for I in 'ABC']
    pert = sum(per['A']) + sum(per['B']) + sum(contraction_terms('C', pt, R_(101, 100)))
    print(f'   {name}: y = {float(y.subs(pt)):9.5f}   <R1R1\'> = {tot}   largest single term = {float(big):.4e}')
    print(f'      controls: A alone {float(alone[0]):.4e}, B alone {float(alone[1]):.4e}, '
          f'C alone {float(alone[2]):.4e}, T^C x 1.01: {float(pert):.4e}')
    zero = zero and tot == 0
    ctrl = ctrl and all(v != 0 for v in alone) and pert != 0
report(zero, '<R1 R1\'> = 0 exactly at all four points, although single terms of the sum are large')
report(ctrl, 'controls: each propagator type alone and the 1 % deformed T^C are nonzero (the test is sharp)')

# ------------------------------------------------------------------ Part 2: reduced form, exact for all x != x'
p0, q0, k1, k2, k3, K = sp.symbols('p0 q0 k1 k2 k3 K')
P, PP = (p0, k1, k2, k3), (q0, -k1, -k2, -k3)          # d_mu -> p_mu at x;  d'_mu -> (q0, -k) at x'
Pi_mom = lambda v, m, n: v[m]*v[n] - (ETA[m] if m == n else 0)*sum(ETA[i]*v[i]**2 for i in range(4))

def reduced(I):
    poly = sp.expand(sum(T_up(I, m, n, s, t)*Pi_mom(P, m, n)*Pi_mom(PP, s, t)
                         for m, n, s, t in itertools.product(range(4), repeat=4)))
    poly = sp.expand(poly.subs(k1**2, K - k2**2 - k3**2))   # rotational invariance: only K = k^2 (-> nabla^2) is left
    assert not poly.has(k1, k2, k3)
    return poly

POLY = {I: reduced(I) for I in 'ABC'}
print('\nPart 2: the contraction as an operator (p0 = d_0, q0 = d_0\', K = nabla^2):')
for I in 'ABC':
    print(f'   T^{I} part: {POLY[I]}')
c7 = [POLY['A'].coeff(p0, 2).coeff(q0, 2), POLY['A'].coeff(K, 2), POLY['A'].coeff(K, 1).coeff(p0, 2),
      POLY['B'].coeff(K, 1).coeff(p0, 1).coeff(q0, 1),
      POLY['C'].coeff(p0, 2).coeff(q0, 2), POLY['C'].coeff(K, 2), POLY['C'].coeff(K, 1).coeff(p0, 2)]
report(c7 == [-12, -4, 8, 4, 9, 1, -3],
       f'(C1a, C2a, C3a, Cb, C1c, C2c, C3c) = {tuple(c7)}, the A (60) coefficients at D = 4')

yr = a*ap*(r**2 - (eta - etap)**2)                    # the same propagators as functions of r = |x - x'|
lap = lambda f: sp.diff(f, r, 2) + 2/r*sp.diff(f, r)  # nabla^2 on functions of r

def apply(poly, f):
    """Act with the polynomial in (p0, q0, K) = (d_0, d_0', nabla^2) on f(eta, eta', r)."""
    out = 0
    for (i, j, l), c in sp.Poly(poly, p0, q0, K).terms():
        g = f
        for _ in range(l):
            g = lap(g)
        for var, nd in ((eta, i), (etap, j)):
            g = sp.diff(g, var, nd) if nd else g
        out += c*g
    return out

log_part = apply(POLY['A'], -2*sp.log(yr))
pow_part = apply(POLY['A'], 4/yr) + apply(POLY['B'], 4/yr) + apply(POLY['C'], 4/yr)
total = sp.cancel(sp.together(log_part + pow_part))
pt = {eta: R_(-1), etap: R_(-2), r: R_(3, 2)}
print(f'   at (eta, eta\', r) = (-1, -2, 3/2): ln y part = {log_part.subs(pt)},  1/y parts = {pow_part.subs(pt)}')
report(total == 0, 'the bracket vanishes identically for x != x\' (exact sympy identity in eta, eta\', r); '
       'the ln y part of iDelta_A cancels the 1/y parts of all three types')
print('\nConclusion: at D = 4 and x != x\' the CC-CC 3-point kernel -4 kappa~^2 iDelta_cf <R1 R1\'> is zero.' if ok_all
      else '\nSOME CHECK FAILED')
print('ALL CHECKS PASS' if ok_all else 'NOT ALL CHECKS PASS')
