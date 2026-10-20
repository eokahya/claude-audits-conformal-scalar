"""check_G07_formal.py -- G07 part E1: exact Weyl-mode and gauge Ward identities for the printed formal 3-point
expressions A (26) = B (20), B (22) and B (28), in symbolic dimension D.

Purpose
    The rescaled matter action is Weyl and diffeomorphism invariant.  For h_{mn} = sigma eta_{mn} + d_m xi_n + d_n xi_m
    the cubic vertex is, up to a total derivative (derived in check_G07_vertices.py),
        L_3 + L_K3 = (d^2 phi~) delta phi~ ,   delta phi~ = kappa (a sigma - xi.d) phi~ ,   a = (D-2)/4  (c = a kappa).
    Hence the sum CC + cross(3K) + cross(K3) + KK of the 3-point self-mass, with an arbitrary two-point function of
    (sigma, xi), must equal the self-mass of this simple vertex:
        off shell:  -kappa^2 < (d^2 Phi + Psi)(x) (d'^2 Phi' + Psi')(x') >,
                    Phi = (a sigma - xi.d) phi~,  Psi = a sigma d^2 phi~ + d_n (xi^n d^2 phi~);
        x != x'  :  -kappa^2 d^2 d'^2 [ a^2 G S - a K^s d'_s S - a L^n d_n S + G^{ns} d_n d'_s S ]   (EOM form),
    with G = <sigma sigma'>, K^s = <sigma xi'^s>, L^n = <xi^n sigma'>, G^{ns} = <xi^n xi'^s>, S = i Delta_cf.
    Five independent channels: WW (pure trace), K and L (mixed trace-gauge), M and E (pure gauge; E is the plan's
    d_(m d'_(r [eta_n)s) G]).

Equations checked
    A (26) = B (20) (prefactor -kappa~^2 printed; -4 kappa~^2 ledger T04-1; middle-bracket slots T04-3),
    B (22) (kappa^2, as printed; T14),
    B (28) (prefactor kappa~^2 printed; kappa kappa~ ledger T18-1; slots of the first half T18-4; both orderings),
    A (29) (one ordering only; T18-3).

Method
    Formal commuting derivative vectors with the Leibniz rule and abstract index contraction in symbolic D
    (g07_abstract.py).  Every statement 'holds' below is an exact polynomial identity in the inner products of the
    vectors q, qp, r, rp, k, l, m, n with coefficients rational in D, i.e. valid for every D, every function and
    every point x != x' (on shell) or for an arbitrary scalar line S (off shell).

Expected result
    * Ledger prefactors with the contraction placements: all five channels hold, off shell and on shell.
    * The Ward identities fix the prefactors uniquely; relative to the printed ones the multipliers are
      CC: 4, 3K = K3: 8(D-1)/(D-2), KK: 1.  Channels E, M (pure gauge) fix KK alone, K fixes 3K, L fixes K3, WW fixes CC.
    * Printed prefactors fail in WW, K, L.  The literal A (20)/B (18) slot reading of the printed A (26) middle term
      (channels K, L, M) and of the first half of B (28) (channels K, L, M, E) fails even with the ledger prefactors;
      it is invisible in the pure-trace channel WW.
    * A (29) (3K only) has no solution.
    * All 16 internal coefficients of the three expressions are fixed uniquely by the Ward identities (off shell).
Runtime
    About 10 seconds.
"""
import time
import sympy as sp

import g07_abstract as G

D = G.Dsym
kt = G.kt_of(D)
a = G.a_weyl(D)
t0 = time.time()


def coeff_equations(poly, gens):
    """All coefficients of a polynomial in the inner-product symbols."""
    poly = sp.expand(poly)
    if poly == 0:
        return []
    return [sp.together(c) for c in sp.Poly(poly, *gens).coeffs()]


def gens_of(*polys):
    s = set()
    for p in polys:
        s |= {x for x in sp.sympify(p).free_symbols if '.' in x.name}
    return sorted(s, key=lambda x: x.name)


def is_zero(poly):
    poly = sp.expand(poly)
    if poly == 0:
        return True
    gens = gens_of(poly)
    return all(sp.simplify(c) == 0 for c in coeff_equations(poly, gens))




def solve_linear(eqs, unknowns, Dtests=(4, 5, 7, sp.Rational(11, 3), sp.Rational(13, 2))):
    """Robust exact solve of a linear system whose coefficients are rational in D.
    sympy's solve silently drops equations free of the unknowns (e.g. (D-2)/2 = 0), so consistency is decided here
    by comparing rank(A) and rank(A|b) at several generic values of D, and any symbolic solution is verified by
    substitution into every equation.  Returns (status, solution) with status 'unique', 'family' or 'none'."""
    eqs = [sp.together(e) for e in eqs if sp.simplify(e) != 0]
    if not eqs:
        return 'family', {}
    A, b = sp.linear_eq_to_matrix(eqs, unknowns)
    rA, rAb = set(), set()
    for Dv in Dtests:
        As = A.subs(D, Dv)
        bs = b.subs(D, Dv)
        rA.add(As.rank())
        rAb.add(As.row_join(bs).rank())
    if max(rAb) > max(rA):
        return 'none', None
    sol = sp.solve(eqs, unknowns, dict=True)
    if not sol:
        return 'none', None
    s = sol[0]
    ok = all(sp.simplify(e.subs(s)) == 0 for e in eqs)
    if not ok:
        return 'none', None
    status = 'unique' if max(rA) == len(unknowns) else 'family'
    return status, {k: sp.factor(v) for k, v in s.items()}


print('== G07 E1: exact Ward identities in symbolic D (formal Leibniz vectors, abstract contraction) ==')

# ------------------------------------------------------------------ build everything once
parts = {}      # (reading, ch) -> {'CC','3K','K3','KK'} polys (printed internal coefficients, no prefactor)
terms = {}      # (reading, ch) -> 16 individual term polys
pred = {}       # ch -> off-shell prediction (kappa = 1)
for ch in G.CHANNELS:
    pred[ch] = G.evaluate(G.prediction(ch))
    for rd in ('contraction', 'eq18'):
        parts[(rd, ch)] = G.part_polys(ch, rd)
        terms[(rd, ch)] = G.term_polys(ch, rd)
print('built all parts, terms and predictions [%.1f s]' % (time.time() - t0))

# ------------------------------------------------------------------ (0) channel content
print('\n(0) Which parts respond in which channel (contraction placements; nonzero off shell / on shell):')
for ch in G.CHANNELS:
    row = []
    for p in ('CC', '3K', 'K3', 'KK'):
        off = not is_zero(parts[('contraction', ch)][p])
        on = not is_zero(G.onshell(parts[('contraction', ch)][p]))
        row.append('%s:%s/%s' % (p, 'y' if off else '0', 'y' if on else '0'))
    print('  %-2s  %s' % (ch, '  '.join(row)))

# ------------------------------------------------------------------ (1) pure-trace reduced forms (cf. T18)
print('\n(1) Pure-trace channel WW, reduced forms of the four printed brackets (q,qp on S; r,rp on G):')
for p in ('CC', '3K', 'K3', 'KK'):
    print('  %-2s: %s' % (p, sp.factor(parts[('contraction', 'WW')][p])))
print('  prediction (off shell)  : %s' % sp.factor(pred['WW']))
print('  prediction (on shell)   : %s   [= -c^2 d^2 d\'^2 (G S), c = (D-2) kappa/4]' % sp.factor(G.onshell(pred['WW'])))


def total(rd, pf, ch, lam=None):
    lam = lam or {}
    return sp.expand(sum(pf[p] * lam.get(p, 1) * parts[(rd, ch)][p] for p in ('CC', '3K', 'K3', 'KK')))


# ------------------------------------------------------------------ (2) ledger and printed variants
print('\n(2) Ward identity  sum of parts - prediction = 0 ?   (exact in D; off shell | on shell)')
variants = [('ledger prefactors, contraction slots  [baseline]', 'ledger', 'contraction'),
            ('printed prefactors, printed slots read by A (20)/B (18)  [printed, literal]', 'printed', 'eq18'),
            ('printed prefactors, contraction slots', 'printed', 'contraction'),
            ('ledger prefactors, printed slots read by A (20)/B (18)', 'ledger', 'eq18')]
for label, pfn, rd in variants:
    pf = G.prefactors(pfn)
    res = []
    for ch in G.CHANNELS:
        r = total(rd, pf, ch) - pred[ch]
        res.append('%s:%s|%s' % (ch, 'ok' if is_zero(r) else 'FAIL', 'ok' if is_zero(G.onshell(r)) else 'FAIL'))
    print('  %-80s %s' % (label, '  '.join(res)))

# ------------------------------------------------------------------ (3) multipliers
print('\n(3) Multipliers lambda_P of the PRINTED prefactors that satisfy the identity (contraction slots):')
lam = {p: sp.Symbol('lam_' + p) for p in ('CC', '3K', 'K3', 'KK')}
pf_pr = G.prefactors('printed')


def channel_eqs(rd, ch, shell, use=('CC', '3K', 'K3', 'KK'), pf=None, lamd=None):
    pf = pf or pf_pr
    lamd = lam if lamd is None else lamd
    r = sp.expand(sum(pf[p] * lamd[p] * parts[(rd, ch)][p] for p in use) - pred[ch])
    if shell == 'on shell':
        r = G.onshell(r)
    return coeff_equations(r, gens_of(r))


def fmt(status, s):
    return status if s is None else '%s %s' % (status, s)


for shell in ('off shell', 'on shell'):
    eqs = []
    per = {}
    for ch in G.CHANNELS:
        ce = channel_eqs('contraction', ch, shell)
        eqs += ce
        unk = [lam[p] for p in ('CC', '3K', 'K3', 'KK') if any(lam[p] in e.free_symbols for e in ce)]
        per[ch] = solve_linear(ce, unk)
    st, s = solve_linear(eqs, list(lam.values()))
    print('  %s, all channels together: %s' % (shell, fmt(st, s)))
    for ch in G.CHANNELS:
        print('     channel %-2s alone: %s' % (ch, fmt(*per[ch])))
print('  expected: lam_CC = 4 (T04-1), lam_3K = lam_K3 = 8(D-1)/(D-2) = kappa/kappa~ (T18-1), lam_KK = 1 (B (22) as printed)')

print('\n    the same with the literal A (20)/B (18) slot reading (no solution expected):')
for shell in ('off shell', 'on shell'):
    eqs = []
    for ch in G.CHANNELS:
        eqs += channel_eqs('eq18', ch, shell)
    print('  %s: %s' % (shell, fmt(*solve_linear(eqs, list(lam.values())))))
    for ch in G.CHANNELS:
        ce = channel_eqs('eq18', ch, shell)
        print('     channel %-2s alone: %s' % (ch, fmt(*solve_linear(ce, list(lam.values())))))

# which channels fail with the eq18 reading, and the failing part
print('\n    printed slots read by A (20)/B (18) versus contraction slots: where do the brackets differ?')
for ch in G.CHANNELS:
    bad = []
    for p in ('CC', '3K'):
        d_ = sp.expand(parts[('eq18', ch)][p] - parts[('contraction', ch)][p])
        if not is_zero(d_):
            bad.append('%s (on shell: %s)' % (p, 'nonzero' if not is_zero(G.onshell(d_)) else 'zero'))
    print('  %-2s: %s' % (ch, ', '.join(bad) if bad else 'none'))
d3K = sp.factor(G.onshell(parts[('eq18', 'E')]['3K']))
print('  literal first half of B (28), pure-gauge channel E (on shell, bracket only): %s' % d3K)
print('  contraction reading of the same: %s' % sp.factor(G.onshell(parts[('contraction', 'E')]['3K'])))
dCC = sp.factor(parts[('eq18', 'K')]['CC'])
print('  literal A (26) middle term, mixed channel K (bracket * S): %s   (contraction reading: %s)'
      % (dCC, sp.factor(parts[('contraction', 'K')]['CC'])))

# ------------------------------------------------------------------ (4) A (29): one ordering only
print('\n(4) A (29): only the 3K ordering (K3 dropped), free multipliers for CC, 3K, KK:')
for shell in ('off shell', 'on shell'):
    eqs = []
    for ch in G.CHANNELS:
        eqs += channel_eqs('contraction', ch, shell, use=('CC', '3K', 'KK'))
    print('  %s: %s' % (shell, fmt(*solve_linear(eqs, [lam['CC'], lam['3K'], lam['KK']]))))
    ce = channel_eqs('contraction', 'L', shell, use=('CC', '3K', 'KK'))
    print('     channel L alone: %s' % fmt(*solve_linear(ce, [lam['CC'], lam['3K'], lam['KK']])))
for ch in ('WW', 'L'):
    r = sp.expand(-4 * kt**2 * parts[('contraction', ch)]['CC']
                  + 2 * kt * parts[('contraction', ch)]['3K'] + parts[('contraction', ch)]['KK'] - pred[ch])
    print('  %s with the 3K half doubled instead of 3K + K3 (ledger weights): off shell %s, on shell %s'
          % (ch, 'ok' if is_zero(r) else 'FAIL', 'ok' if is_zero(G.onshell(r)) else 'FAIL'))

# ------------------------------------------------------------------ (5) all 16 internal coefficients
print('\n(5) All 16 internal coefficients free (c_P,j multiplies term j of part P, contraction slots):')
cs = {k: sp.Symbol('c_%s_%d' % k) for k in G.PRINTED_COEFS}
pf_l = G.prefactors('ledger')
expected = {cs[k]: pf_l[k[0]] * G.PRINTED_COEFS[k] for k in cs}
for shell in ('off shell', 'on shell'):
    for chans in (G.CHANNELS, ('WW',), ('WW', 'E')):
        eqs = []
        for ch in chans:
            r = sp.expand(sum(cs[k] * terms[('contraction', ch)][k] for k in cs) - pred[ch])
            if shell == 'on shell':
                r = G.onshell(r)
            eqs += coeff_equations(r, gens_of(r))
        st, s = solve_linear(eqs, list(cs.values()))
        if st == 'none':
            print('  %s, channels %s: no solution' % (shell, '+'.join(chans)))
            continue
        fixed = [c for c in cs.values() if c in s and not (s[c].free_symbols & set(cs.values()))]
        agree = all(sp.simplify(s[c] - expected[c]) == 0 for c in fixed)
        print('  %s, channels %s: %s; %d of 16 coefficients fixed; fixed ones = ledger prefactor x printed coefficient: %s'
              % (shell, '+'.join(chans), st, len(fixed), agree))
        if st != 'unique':
            # dimension of the solution space
            A, b = sp.linear_eq_to_matrix([sp.together(e) for e in eqs], list(cs.values()))
            print('     rank of the constraints (generic D): %d of 16' % A.subs(D, 7).rank())
print('  (a unique off-shell solution means the Ward identities alone fix every internal coefficient of A (26), B (22)')
print('   and B (28), given their tensor structures)')

print('\ntotal runtime %.1f s' % (time.time() - t0))
