"""check_freefit.py -- T21 (sequential pass): can the printed (3A)/(4A) row sets be repaired by
changing coefficients only?

Purpose
    check_printed.py shows that the printed (3A) and (4A) row sets fail the pointwise test, also
    after the header/label typos are corrected.  This script asks whether ANY change of the numerical
    coefficients of the printed terms can repair them, i.e. whether the error is a set of
    coefficient/sign typos or involves functional structures absent from the printed rows.
Method
    Every printed row is expanded into atomic functionals (I and d are distributed over sums,
    constants pulled out), e.g. ('gamma1', 'I(A2*F1, 2)') = gamma1[I^2[F'A'']].  Each atom gets a free
    coefficient change delta_j.  Requirement: printed + Sum_j delta_j atom_j = exact term (brute force,
    T34[A] for (3A), T56[A] for (4A)), in the structure functions (P, Q, R) of t21lib, identically in
    y.  Exact rational arithmetic at D = 5 with F = y^p, A = y^q at 14 (3A) / 20 (4A) generic rational
    (p, q) pairs; consistency is decided by rank[M] = rank[M | b] (DomainMatrix over QQ).
    Headers: corrected (-C2 f_eps1(3A), +C4 f_eps3(4A)); (4A) with I^3[FA^(3)] in f_zeta(4A).
    Inconsistency at one D value already proves that no D-dependent coefficient change exists.
Expected result
    (3A): inconsistent (rank 27 vs 28): no coefficient change of the printed atoms repairs the set.
          Adding the two atoms gamma2[y F'A''] and gamma2[y^2 F'A''] makes it consistent, but then at
          least five printed coefficients must change as well.
    (4A): consistent (rank 68 = 68), but no repair changes three or fewer atoms (k <= 2 by default;
          k = 3 with --full, about 3 min).
Runtime: about 1 min (default).
"""
import sys
import itertools
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy import QQ
from t21lib import brute_T34_T56, struct_sum, gen_FX, evaluate
import printed_targets as PT

FULL = '--full' in sys.argv
Dd = sp.Symbol('D', positive=True)
y = sp.Symbol('y')
If, df = sp.Function('I'), sp.Function('d')
FN = {k: sp.Symbol(k) for k in ('F', 'F1', 'F2', 'A', 'A1', 'A2', 'A3')}
LOC = dict(FN, y=y, D=Dd, R=sp.Rational, I=If, d=df)


def _lin(e):
    def rule(f):
        n = f.args[1] if len(f.args) > 1 else 1
        out = 0
        for t in sp.Add.make_args(sp.expand(f.args[0])):
            c, rest = t.as_independent(y, *FN.values(), as_Add=False)
            out += c * f.func(rest, n)
        return out
    prev = None
    while prev != e:
        prev = e
        e = sp.expand(e.replace(lambda x: isinstance(x, (If, df)), rule))
    return e


def atoms_of(s):
    out = []
    for t in sp.Add.make_args(sp.expand(_lin(sp.sympify(s, locals=LOC)))):
        _, rest = t.as_independent(y, *FN.values(), If, df, as_Add=False)
        out.append(str(rest))
    return out


def rows(key):
    r = {}
    for op in PT.ROWS_A:
        s = PT.ROWS_A[op].get(key)
        if s is None:
            continue
        if op == 'zeta' and key == '4A':
            s = PT.VARIANTS[('zeta', '4A', 'I3[FA(3)]')]
        r[op] = s
    return r


PRIMES = [3, 7, 5, 11, -2, 13, 7, 17, 9, 19, -4, 23, 11, 29, 13, 31, -6, 37, -8, 41, 15, 43, 2, 47, 1, 53,
          19, 59, 23, 61, -17, 67, -29, 71, 31, 73, 37, 79, -41, 83, 43, 89, 47, 97, -5, 101, 53, 103, 59,
          107, -61, 109, 67, 113, 7, 127, 71, 131, -73, 137, 79, 139, 83, 149, -89, 151, 97, 157, 101,
          163, -103, 167, 107, 173, 109, 179, -113, 181, 127, 191]
PTS = [(sp.Rational(PRIMES[4 * i], PRIMES[4 * i + 1]), sp.Rational(PRIMES[4 * i + 2], PRIMES[4 * i + 3]))
       for i in range(len(PRIMES) // 4)]


def vec(structs):
    v = {}
    for i, S in enumerate(structs):
        for k, c in S.t.items():
            kk = (i, sp.Rational(k))
            v[kk] = v.get(kk, 0) + sp.Rational(sp.simplify(c))
    return v


def system(key, extra=(), npts=14, Dv=sp.Integer(5)):
    R = rows(key)
    basis = sorted({(op, a) for op, s in R.items() for a in atoms_of(s)})
    allb = basis + [c for c in extra if c not in basis]
    eqs, rhs = [], []
    for pv, qv in PTS[:npts]:
        F, A = gen_FX(pv, qv)
        b34, b56 = brute_T34_T56(F, A, Dv)
        Ss = [vec(struct_sum({op: evaluate(a, F, A, Dv)}, {op: 1}, Dv)) for op, a in allb]
        tot = vec(struct_sum({op: evaluate(s, F, A, Dv) for op, s in R.items()}, {op: 1 for op in R}, Dv))
        bv = vec(b34 if key == '3A' else b56)
        for kk in set(tot) | set(bv) | set().union(*[set(S) for S in Ss]):
            eqs.append([S.get(kk, 0) for S in Ss])
            rhs.append(bv.get(kk, 0) - tot.get(kk, 0))
    q = lambda x: QQ(int(sp.numer(x)), int(sp.denom(x)))
    cols = [[q(r[j]) for r in eqs] for j in range(len(allb))]
    return basis, allb, cols, [q(x) for x in rhs], len(eqs)


def rk(cs, n):
    return DomainMatrix([list(t) for t in zip(*cs)], (n, len(cs)), QQ).rank()


# ---- (3A) ------------------------------------------------------------------------------------
cand = [('gamma1', 'F1*A1'), ('gamma1', 'y*F1*A2'), ('gamma1', 'F1*A2'), ('gamma1', 'I(F1*A2,3)'),
        ('gamma1', 'I(F1*A1,2)'), ('gamma2', 'F1*A2'), ('gamma2', 'y*F1*A2'), ('gamma2', 'y**2*F1*A2'),
        ('gamma2', 'y*F1*A1'), ('gamma2', 'F1*A1'), ('gamma2', 'I(F1*A2)'), ('gamma2', 'y*I(F1*A1)'),
        ('gamma3', 'y*F1*A1'), ('gamma3', 'F1*A1'), ('eps1', 'I(F1*A1,2)'), ('eps1', 'I(F1*A1,3)'),
        ('eps2', 'y*I(F1*A2,2)'), ('eps2', 'I(F1*A2,2)'), ('eps2', 'I(F1*A1,2)'), ('eps3', 'y*I(A3*F,2)'),
        ('zeta', 'I(F1*A1,3)'), ('beta2', 'F*A'), ('delta', 'I(F1*A2,3)')]
basis, allb, cols, b, n = system('3A', cand, 14)
nb = len(basis)
print('(3A): printed atoms %d, equations %d, rank M = %d, rank [M|b] = %d'
      % (nb, n, rk(cols[:nb], n), rk(cols[:nb] + [b], n)))
print('      with %d candidate atoms added (from the derived rows): rank %d, %d'
      % (len(allb) - nb, rk(cols, n), rk(cols + [b], n)))
for k in (1, 2):
    sols = [[allb[j] for j in c] for c in itertools.combinations(range(nb, len(allb)), k)
            if rk(cols[:nb] + [cols[j] for j in c], n) == rk(cols[:nb] + [cols[j] for j in c] + [b], n)]
    print('      added atoms needed, k = %d: %s' % (k, sols if sols else 'none'))
    if sols:
        break
add = [allb.index(('gamma2', 'y*F1*A2')), allb.index(('gamma2', 'y**2*F1*A2'))]
for k in range(0, 5):
    ok = [c for c in itertools.combinations(range(nb), k)
          if rk([cols[j] for j in add + list(c)], n) == rk([cols[j] for j in add + list(c)] + [b], n)]
    print('      with these two atoms, printed coefficients changed k = %d: %s' % (k, 'repair found' if ok else 'none'))
    if ok:
        break

# ---- (4A) ------------------------------------------------------------------------------------
basis, allb, cols, b, n = system('4A', (), 20)
nb = len(basis)
print('(4A): printed atoms %d, equations %d, rank M = %d, rank [M|b] = %d'
      % (nb, n, rk(cols, n), rk(cols + [b], n)))
for k in ((1, 2, 3) if FULL else (1, 2)):
    sols = [[allb[j] for j in c] for c in itertools.combinations(range(nb), k)
            if rk([cols[j] for j in c], n) == rk([cols[j] for j in c] + [b], n)]
    print('      repair by changing k = %d atoms: %s' % (k, sols if sols else 'none'))
if not FULL:
    print('      (k = 3 not run; use --full; result of the full run: none)')
