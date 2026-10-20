"""check_seq_distributional.py -- sequential pass: exponent bookkeeping behind the
dimensional-regularization (distributional) validity of the extraction identity A (74).

Purpose
    The first draft verified A (74) only as a naive (pointwise) identity.  Tables
    VI-VIII need it with time derivatives, where contact terms could arise.  The
    notes (Section "Distributional reading in dimensional regularization") give a
    by-hand argument that A (74) holds as an identity between dim-reg distributions:
      * the only contact terms are those of the derivatives of A, B, C on the
        left-hand side; they multiply F(y) and vanish in dim reg;
      * the right-hand side contains no contact terms for generic D.
    This script does the bookkeeping that the argument rests on.

Method
    Near coincidence y = a a' H^2 Dx^2 (Feynman, Dx^2 + i0), with a, a' smooth.
    For the Feynman power (Dx^2 + i0)^lam the distributional derivatives are the
    analytic continuation in lam of the naive ones; contact terms (delta and
    derivatives) appear exactly when an intermediate exponent lam - j hits a pole
    of the family, lam - j = -D/2 - k, k = 0, 1, 2, ... (Gel'fand-Shilov).  For each
    function that is differentiated in A (74) we compute e = lam - j + D/2:
    if e is a D-dependent expression, there is no pole for generic D; if it is a
    constant integer <= 0, a contact term occurs.
      powers of A, B, C (A (48)-(50), (63)):  D-tower lam = 1 - D/2 + n, analytic tower lam = m
      F = const * y^(1 - D/2)
      right-hand side: G = I^4[F X''''] has lam = (1 - D/2) + lam_X  (if X'''' != 0)
    j runs over 1..4 (the four external derivatives).

Expected result
    LHS (X itself differentiated): pole hits only for the D-tower, at j >= n+1;
    by dimension counting they carry j-2-2n >= 0 derivatives of delta (at most 2,
    for n = 0, j = 4: the propagator equation differentiated twice); they multiply F.  F is C^2 with vanishing derivatives at coincidence for Re D < 0,
    so F times (delta, d delta, d d delta) = 0 there and, by continuation, in dim reg.
    RHS: e is D-dependent in every case -> no contact terms for generic D.

Runtime
    < 2 s.
"""
import sympy as sp

D = sp.Symbol('D')
N = 6  # number of terms of each tower that are examined


def contact(lam, jmax=4):
    """list of (j, k) with lam - j = -D/2 - k, k integer >= 0, holding identically in D."""
    hits = []
    for j in range(1, jmax + 1):
        e = sp.simplify(lam - j + D / 2)
        if e.free_symbols:          # D-dependent: no pole for generic D
            continue
        if e.is_integer and e <= 0:
            hits.append((j, int(-e)))
    return hits


sF = 1 - D / 2
print('LHS: derivatives of X in F d^4 X')
lhs_hits = {}
for n in range(N):
    h = contact(1 - D / 2 + n)
    lhs_hits[('Dtower', n)] = h
    print('   X ~ y^(1-D/2+%d): pole hits at (j, k) = %s' % (n, h))
for m in range(N):
    h = contact(sp.Integer(m))
    lhs_hits[('analytic', m)] = h
    print('   X ~ y^%d:         pole hits at (j, k) = %s' % (m, h))
assert all(h == [(j, j - 1 - n) for j in range(n + 1, 5)] for (t, n), h in lhs_hits.items() if t == 'Dtower')
assert all(h == [] for (t, m), h in lhs_hits.items() if t == 'analytic')

print('F times contact terms: the highest contact term from d^4 X is a second derivative of delta (see the count below).')
print('   F ~ |Dx|^(2-D): C^2 with vanishing value and first two derivatives at Dx = 0 iff Re(2-D) > 2, i.e. Re D < 0.')
# dimension count: d^j y^(1-D/2+n) ~ |Dx|^(2-D+2n-j) and delta^D ~ |Dx|^-D, so a contact term at step j
# carries j-2-2n derivatives of delta; a pole hit with j-2-2n < 0 cannot produce a contact term.
nder = {(n, j): j - 2 - 2 * n for (t, n), h in lhs_hits.items() if t == 'Dtower' for (j, k) in h}
real = {key: v for key, v in nder.items() if v >= 0}
print('   pole hits (n, j) that can carry a contact term, with the number of derivatives on delta:', real)
maxder = max(real.values())
print('   largest number of derivatives on delta in the LHS contact terms:', maxder)
assert maxder == 2

print('RHS: G = I^4[F X\'\'\'\'] differentiated up to four times')
rhs_ok = True
for n in range(N):
    lamG = sF + (1 - D / 2 + n)
    h = contact(lamG)
    rhs_ok &= (h == [])
    print('   X = y^(1-D/2+%d):  G ~ y^(%s): contact terms %s' % (n, sp.simplify(lamG), h))
for m in range(4, N + 4):
    lamG = sF + m
    h = contact(lamG)
    rhs_ok &= (h == [])
    print('   X = y^%d:          G ~ y^(%s): contact terms %s' % (m, sp.simplify(lamG), h))
print('   (X = y^m with m < 4 has X\'\'\'\' = 0 and gives G = 0.)')
assert rhs_ok
print('RHS free of contact terms for generic D: True')
print('PASS')
