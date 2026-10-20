"""verify_exponential_numdiff.py -- verifier re-check of (A.69)-(A.74), (A.77)-(A.79) by a different route.

Purpose
    Independent re-check (verification pass) of the identities of task T05 with
    a route that shares nothing with check_74_pointwise.py /
    check_reused_identities.py except the definition of y:
      * test functions F = exp(-mu y), A = exp(-lam y) instead of powers; the
        natural antiderivative I[exp(-k y)] = -exp(-k y)/k satisfies
        I[g'] = g exactly (integration-by-parts consistent, convention (iv));
      * every x- and x'-derivative, including the derivatives of y that build the
        brackets of (74), is computed by mpmath numerical differentiation
        (mp.diff at 60 working digits), not symbolically and not from formulas;
      * D = 3 and D = 6 (the deriver used 4 and 5);
      * two spacelike AND two timelike points (y < 0 is harmless here).

Equations checked
    (74) all D^4 index choices (81 at D=3, 1296 at D=6); (69) all index pairs;
    (70)-(73); (79); (77) last line printed [8(D^2-1), must fail] and corrected
    [4(D^2-1)]; (78) with a numerical Cartesian nabla^4.  Negative controls:
    each of the four structures of (74) scaled by 1.01 must fail.

Method
    y = a a' H^2 (|dx|^2 - deta^2), a = -1/(H eta) (A (33), i*delta dropped,
    naive derivatives).  Brackets of (74) with weight-1/2 symmetrization written
    out.  Relative residual = |LHS - RHS| / max(|terms|).

Expected result
    all identities: relative residual < 1e-50; printed (77) last line: O(1);
    perturbed (74): >= 1e-3.

Runtime
    about 30 s.
"""
import itertools, random
import mpmath as mp

mp.mp.dps = 60
H = mp.mpf('1.37'); MU = mp.mpf('0.613'); LAM = mp.mpf('0.871'); KAP = MU + LAM


def Iexp(c, n):
    """I^n[c exp(-KAP y)] = c (-1/KAP)^n exp(-KAP y); returns the coefficient."""
    return c * (-1 / KAP)**n


FA4 = LAM**4                                        # F A''''
FpA = {k: (-MU) * (-LAM)**k for k in range(1, 4)}   # F' A^(k)
COEF = {'I4': Iexp(FA4, 4),
        'K1': Iexp(FpA[1], 1) + Iexp(FpA[2], 2) + Iexp(FpA[3], 3),   # I[F'A']+I^2[F'A'']+I^3[F'A''']
        'K2': Iexp(FpA[2], 1) + Iexp(FpA[3], 2),                     # I[F'A'']+I^2[F'A''']
        'K3': Iexp(FpA[3], 1)}                                       # I[F'A''']


def make_y(D):
    def yfun(*v):
        eta, x = v[0], v[1:D]
        etap, xp = v[D], v[D + 1:]
        a, ap = -1 / (H * eta), -1 / (H * etap)
        r2 = mp.fsum((u - w)**2 for u, w in zip(x, xp))
        return a * ap * H**2 * (r2 - (eta - etap)**2)
    return yfun


def pd(f, pt, idx):
    """mixed partial of f at pt; idx = list of variable positions (repeats allowed)."""
    n = [0] * len(pt)
    for i in idx:
        n[i] += 1
    return mp.diff(f, tuple(pt), tuple(n))


def points(D, rnd, kind, n=2):
    out = []
    while len(out) < n:
        eta, etap = -rnd.uniform(0.5, 2.0), -rnd.uniform(0.5, 2.0)
        x = [rnd.uniform(-1, 1) for _ in range(D - 1)]; xp = [rnd.uniform(-1, 1) for _ in range(D - 1)]
        r2 = sum((u - w)**2 for u, w in zip(x, xp)); t2 = (eta - etap)**2
        ok = (r2 > 1.3 * t2 and r2 > 0.1) if kind == 'space' else (t2 > 1.3 * r2 and t2 > 0.1)
        if ok:
            out.append([mp.mpf(repr(v)) for v in [eta] + x + [etap] + xp])
    return out


def check74(D, pts, coef=COEF, combos=None):
    yf = make_y(D)
    Af = lambda *v: mp.exp(-LAM * yf(*v))
    Gf = lambda *v: coef['I4'] * mp.exp(-KAP * yf(*v))
    if combos is None:
        combos = list(itertools.product(range(D), repeat=4))
    worst = mp.mpf(0)
    for pt in pts:
        yv = yf(*pt); E = mp.exp(-KAP * yv); Fv = mp.exp(-MU * yv)
        cache = {}
        def Y(*idx):
            key = tuple(sorted(idx))
            if key not in cache:
                cache[key] = pd(yf, pt, list(key))
            return cache[key]
        for (r, s, al, be) in combos:
            R, S, A_, B_ = r, s, D + al, D + be
            lhs = Fv * pd(Af, pt, [R, S, A_, B_])
            ext = pd(Gf, pt, [R, S, A_, B_])
            S1 = Y(R, S, A_, B_)
            S2 = (Y(R) * Y(S, A_, B_) + Y(S) * Y(R, A_, B_) + Y(A_) * Y(B_, R, S) + Y(B_) * Y(A_, R, S)
                  + Y(R, S) * Y(A_, B_) + Y(R, A_) * Y(S, B_) + Y(R, B_) * Y(S, A_))
            S3 = (Y(R) * Y(S, A_) * Y(B_) + Y(R) * Y(S, B_) * Y(A_) + Y(S) * Y(R, A_) * Y(B_) + Y(S) * Y(R, B_) * Y(A_)
                  + Y(R) * Y(S) * Y(A_, B_) + Y(A_) * Y(B_) * Y(R, S))
            t1, t2, t3 = E * S1 * coef['K1'], E * S2 * coef['K2'], E * S3 * coef['K3']
            rhs = ext + t1 + t2 + t3
            scale = max(abs(lhs), abs(ext), abs(t1), abs(t2), abs(t3), mp.mpf(10)**-40)
            worst = max(worst, abs(lhs - rhs) / scale)
    return len(combos), worst


def check_others(D, pts):
    yf = make_y(D)
    res = {}
    def rec(name, l, r):
        v = abs(l - r) / max(abs(l), abs(r), mp.mpf(10)**-40)
        res[name] = max(res.get(name, mp.mpf(0)), v)
    fA2 = LAM**2; fpA1 = (-MU) * (-LAM)            # f A'', f' A' (f = F)
    I2fA2 = lambda *v: Iexp(fA2, 2) * mp.exp(-KAP * yf(*v))
    J = {n: (lambda n: (lambda *v: Iexp(fpA1, n) * mp.exp(-KAP * yf(*v))))(n) for n in (1, 2, 3)}
    Af = lambda *v: mp.exp(-LAM * yf(*v))
    G4 = lambda *v: COEF['I4'] * mp.exp(-KAP * yf(*v))
    J33 = lambda *v: Iexp(FpA[3], 3) * mp.exp(-KAP * yf(*v))
    I2 = lambda *v: Iexp(1, 2) * mp.exp(-KAP * yf(*v))
    for pt in pts:
        yv = yf(*pt); E = mp.exp(-KAP * yv); fv = mp.exp(-MU * yv)
        a, ap = -1 / (H * pt[0]), -1 / (H * pt[D])
        r2 = mp.fsum((pt[i] - pt[D + i])**2 for i in range(1, D))
        for rr, ss in itertools.product(range(D), repeat=2):
            rec('(69) all rho,sigma', fv * pd(Af, pt, [rr, D + ss]),
                pd(I2fA2, pt, [rr, D + ss]) + pd(yf, pt, [rr, D + ss]) * Iexp(fpA1, 1) * E)
        gdg = lambda fun: mp.fsum(pd(fun, pt, [i, D + i]) for i in range(1, D))
        rec('(70)', fv * pd(Af, pt, [0, D]),
            pd(I2fA2, pt, [0, D]) - gdg(J[3]) / 2 + H**2 * a * ap * ((2 - yv) * Iexp(fpA1, 1) - (D - 1) * Iexp(fpA1, 2)) * E)
        for j in range(1, D):
            rec('(71)', fv * pd(Af, pt, [0, D + j]), pd(I2fA2, pt, [0, D + j]) + H * a * pd(J[2], pt, [D + j]))
            rec('(72)', fv * pd(Af, pt, [j, D]), pd(I2fA2, pt, [j, D]) + H * ap * pd(J[2], pt, [j]))
            for i in range(1, D):
                rec('(73)', fv * pd(Af, pt, [i, D + j]),
                    pd(I2fA2, pt, [i, D + j]) - 2 * H**2 * a * ap * (1 if i == j else 0) * Iexp(fpA1, 1) * E)
        rec('(79)', a * ap * H**2 * r2 * E, -(D - 1) * Iexp(1, 1) * E / 2 - gdg(I2) / (4 * a * ap * H**2))
        lap2 = lambda fun: mp.fsum(pd(fun, pt, [i, i, j, j]) for i in range(1, D) for j in range(1, D))
        lap1 = lambda fun: mp.fsum(pd(fun, pt, [i, i]) for i in range(1, D))
        lhs = fv * lap2(Af)
        c = H**2 * a * ap
        K2 = COEF['K2'] * E; K3 = COEF['K3'] * E
        rec('(77) with 4(D^2-1) [= line 1]', lhs, lap2(G4) + 4 * (D**2 - 1) * c**2 * K2 + 16 * (D + 1) * c**3 * r2 * K3)
        bad = abs(lhs - (lap2(G4) + 8 * (D**2 - 1) * c**2 * K2 + 16 * (D + 1) * c**3 * r2 * K3)) / abs(lhs)
        key = '(77) last line AS PRINTED 8(D^2-1) [must fail]'
        res[key] = max(res.get(key, mp.mpf(0)), bad)
        g1 = (Iexp(FpA[2], 1) - Iexp(FpA[3], 2)) * E
        rec('(78)', lhs, lap2(G4) + 4 * (D**2 - 1) * c**2 * g1 + 4 * (D + 1) * c * lap1(J33))
    return res


if __name__ == '__main__':
    rnd = random.Random(2026)
    ok = True
    for D in (3, 6):
        pts = points(D, rnd, 'space') + points(D, rnd, 'time')
        n, w = check74(D, pts)
        print('D=%d (74): all %d index choices x 4 points (2 spacelike, 2 timelike): max rel. residual %s'
              % (D, n, mp.nstr(w, 4)))
        ok &= w < mp.mpf(10)**-50
        for k, v in check_others(D, pts).items():
            print('D=%d %-46s max rel. residual %s' % (D, k, mp.nstr(v, 4)))
            ok &= (v > mp.mpf('0.1')) if 'must fail' in k else (v < mp.mpf(10)**-50)
    # negative controls on (74): scale one structure by 1.01 (D=4, 40 random index choices)
    pts4 = points(4, rnd, 'space') + points(4, rnd, 'time')
    combos = random.Random(7).sample(list(itertools.product(range(4), repeat=4)), 40)
    for name in ('I4', 'K1', 'K2', 'K3'):
        pert = dict(COEF); pert[name] = COEF[name] * mp.mpf('1.01')
        n, w = check74(4, pts4, coef=pert, combos=combos)
        print('negative control: %s x 1.01 -> max rel. residual %s (D=4, %d index choices)' % (name, mp.nstr(w, 4), n))
        ok &= w > mp.mpf(10)**-3
    n, w = check74(4, pts4, combos=combos)
    print('unperturbed, same D=4 sample: max rel. residual %s' % mp.nstr(w, 4))
    ok &= w < mp.mpf(10)**-50
    print('PASS' if ok else 'FAILURE')
    assert ok
