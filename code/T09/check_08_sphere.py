"""check_08_sphere.py -- verifier's distributional test of A (105)-(114) = B (138)-(147) on the Euclidean
de Sitter sphere S^D (local AND nonlocal parts together, including the subleading local terms).

Equations checked: normalization of A (34); A (106)-(110) = B (139)-(143) exactly in D; A (111)-(113) = B (144)-(146)
and the derived (114') = (147') in the limit D -> 4 (pole and finite part); the printed nonlocal part of
A (114) = B (147); the printed local term Box^2/H^2 of A (114).

Method.  Euclidean continuation: sphere of radius 1/H, x' = north pole, t = sin^2(theta/2), y = 4t, c = cos(theta) = 1-2t:
  int_{S^D} F dV = H^-D S_{D-1} 2^(D-1) int_0^1 F (t(1-t))^(D/2-1) dt,   S_{D-1} = 2 pi^(D/2)/Gamma(D/2);
  zonal Laplacian/H^2:  B_E phi = t(1-t) phi'' + (D/2)(1-2t) phi'   (this is L of A (105) in the variable y = 4t);
  powers y^-p are distributions by analytic continuation (Beta functions, exact in D);
  operators act on test functions by parts:  int (B^k g) phi dV = int g (B_E^k phi) dV;
  Wick map of the local terms: delta^D(x-x')/a^D -> i delta_E/sqrt(g)  [d^Dx_L = -i d^Dx_E; this is the same map
  that turns the Feynman normalization d^2 (dx^2)^(1-D/2) = i 4 pi^(D/2) delta/Gamma(D/2-1) into
  Lap_E r^(2-D) = -(D-2) Omega_D delta_E].  A local term X P(B) delta/a^D therefore contributes i X (P(B_E) phi)(0).
Test functions phi = c^k, k = 0..5 (smooth on S^D; they contain harmonics up to l = 5, so B_E^3 phi != 0).
  Part 1 (mpmath, 40 digits, D = 3.37, 4.61, 5.23, 4.0007): int G (-Lap + xi R) phi dV = phi(0) for G = A (34)
         [i.e. (Box - xi R) i Delta_cf = i delta/sqrt(-g) after the Wick map], and the Euclidean forms of (106)-(110).
  Part 2 (SymPy, exact series in eps = D - 4): for (111)-(114) the pole of [int LHS phi - local] must vanish and its
         finite part must equal int (nonlocal part at D = 4) phi dV.
Expected: Part 1 residuals < 1e-30 and the control (doubled delta coefficient) O(1); Part 2 all zero for (111), (112),
(113) and the derived (114'); nonzero finite differences for the printed nonlocal part of A (114) = B (147) (for every
phi, including phi = 1); an uncancelled pole proportional to (H^2 - 1) for the printed A (114) local term Box^2/H^2.
Note: this tests the Euclidean forms; the Lorentzian forms follow by the Wick map stated above (the convention of (105)).
Runtime: about 35 s.
"""
import time
import sympy as sp
import mpmath as mp
from printed_inputs import D as Dsym, H, B as Bs, Lg as Lgs, Z as Zs
from printed_targets import P
import derived

t0 = time.time()
mp.mp.dps = 40
t = sp.Symbol('t', positive=True)
eps = sp.Symbol('epsilon')


def BE(phi, Dv):
    return sp.expand(t*(1 - t)*sp.diff(phi, t, 2) + sp.Rational(1, 2)*Dv*(1 - 2*t)*sp.diff(phi, t))


def coeffs_t(phi):
    p = sp.Poly(sp.expand(phi), t)
    return {m[0]: c for m, c in zip(p.monoms(), p.coeffs())}


# ----------------------------------------------------------------------------------------------- Part 1
def Inum(q, phi, Dv, Hv):
    """int_{S^D} z^q phi dV with z = 4/y = 1/t (analytic continuation; phi has rational coefficients)."""
    pref = Hv**(-Dv)*2*mp.pi**(Dv/2)/mp.gamma(Dv/2)*mp.mpf(2)**(Dv - 1)
    tot = mp.mpf(0)
    for j, cj in coeffs_t(phi).items():
        cj = sp.Rational(cj)
        tot += mp.mpf(cj.p)/cj.q*mp.gamma(j - q + Dv/2)*mp.gamma(Dv/2)*mp.rgamma(j - q + Dv)
    return pref*tot


def rel(u, v, scale=None):
    sc = scale if scale is not None else max(abs(u), abs(v))
    return mp.mpf(0) if sc == 0 else abs(u - v)/sc


num = lambda e, Dv, Hv: mp.mpf(sp.N(e.subs({Dsym: sp.Float(str(Dv), 60), H: sp.Float(str(Hv), 60)}), 60))
print('Part 1: exact-in-D identities on S^D (max relative residual over phi = c^0..c^5)')
ok1 = True
Hv = mp.mpf('1.3')
for Dstr in ('3.37', '4.61', '5.23', '4.0007'):
    Dv, Dr = mp.mpf(Dstr), sp.Rational(Dstr)
    NF = num(H**(Dsym - 2)*sp.gamma(Dsym/2 - 1)/(4*sp.pi)**(Dsym/2), Dv, Hv)      # A (34)
    C109 = num(P['109']['cdelta'], Dv, Hv)
    beta = num(P['109']['beta'], Dv, Hv)
    worst = {}
    for k in range(6):
        phi = sp.expand((1 - 2*t)**k); b1 = BE(phi, Dr); p0 = phi.subs(t, 0)
        r = {}
        r['norm A34'] = rel(NF*(-Hv**2*Inum(Dv/2 - 1, b1, Dv, Hv) + Dv*(Dv - 2)/4*Hv**2*Inum(Dv/2 - 1, phi, Dv, Hv)), p0, scale=1)
        r['106'] = rel(Inum(Dv, phi, Dv, Hv), num(P['106']['c'], Dv, Hv)*Inum(Dv - 1, b1, Dv, Hv), scale=abs(Inum(Dv - 1, phi, Dv, Hv)))
        r['107'] = rel(Inum(Dv - 1, phi, Dv, Hv), num(P['107']['c1'], Dv, Hv)*Inum(Dv - 2, b1, Dv, Hv) + num(P['107']['c2'], Dv, Hv)*Inum(Dv - 2, phi, Dv, Hv))
        r['108'] = rel(Inum(Dv - 2, phi, Dv, Hv), num(P['108']['c1'], Dv, Hv)*Inum(Dv - 3, b1, Dv, Hv) + num(P['108']['c2'], Dv, Hv)*Inum(Dv - 3, phi, Dv, Hv))
        # (109): 0 = B z^h - beta z^h - C i delta/a^D ;  Wick: -C i (i phi(0)) = +C phi(0)
        r['109'] = rel(Inum(Dv/2 - 1, b1, Dv, Hv) - beta*Inum(Dv/2 - 1, phi, Dv, Hv) + C109*p0, 0, scale=C109)
        c1, c2, mix = num(P['110']['c1'], Dv, Hv), num(P['110']['c2'], Dv, Hv), num(P['110']['mix'], Dv, Hv)
        rhs110 = (c1*(-num(P['110']['cdelta'], Dv, Hv)*p0 + Inum(Dv - 3, b1, Dv, Hv) - Inum(Dv/2 - 1, b1, Dv, Hv))
                  + c2*(Inum(Dv - 3, phi, Dv, Hv) - mix*Inum(Dv/2 - 1, phi, Dv, Hv)))
        r['110'] = rel(Inum(Dv - 2, phi, Dv, Hv), rhs110)
        for kk, v in r.items():
            worst[kk] = max(worst.get(kk, 0), v)
    ok = all(v < mp.mpf('1e-30') for v in worst.values())
    ok1 &= ok
    print(f'  D = {Dstr:7s}' + '  '.join(f'{kk}: {mp.nstr(v, 2)}' for kk, v in worst.items()) + ('  OK' if ok else '  FAIL'))
Dv = mp.mpf('4.61'); C109 = num(P['109']['cdelta'], Dv, Hv); beta = num(P['109']['beta'], Dv, Hv)
ctrl = rel(-beta*Inum(Dv/2 - 1, sp.Integer(1), Dv, Hv) + 2*C109, 0, scale=C109)
print(f'  control: (109) with the delta coefficient doubled, phi = 1: residual = {mp.nstr(ctrl, 3)} (must be O(1))')
ok1 &= ctrl > 0.5

# ----------------------------------------------------------------------------------------------- Part 2
Dd = 4 + eps
Kc = sp.I*H**(-Dsym)*sp.pi**(Dsym/2)/((Dsym - 4)*(Dsym - 3)*sp.gamma(Dsym/2)*4**(Dsym/2))   # common K of (112)-(114)


def Ipow(p, phi):
    """int_{S^D} y^-p phi dV, exact, D = 4 + eps."""
    pref = H**(-Dd)*2*sp.pi**(Dd/2)/sp.gamma(Dd/2)*2**(Dd - 1)*4**(-p)
    tot = 0
    for j, cj in coeffs_t(phi).items():
        den = sp.simplify(j - p + Dd)
        if den.is_integer and den <= 0:
            continue                                   # 1/Gamma(non-positive integer) = 0
        tot += cj*sp.gamma(j - p + Dd/2)*sp.gamma(Dd/2)/sp.gamma(den)
    return pref*tot


def INL(g, psi):
    """int_{S^4} g psi dV (D = 4); g = Lg -> ln(t)/t, Z -> 1/t."""
    return H**-4*2*sp.pi**2*8*sp.integrate(sp.expand(g*psi*t*(1 - t)), (t, 0, 1))


FUN = {Lgs: sp.log(t)/t, Zs: 1/t}


def nonlocal_pairing(Q, phi):
    """int (Q(B; Lg, Z)) phi dV at D = 4, B acting on phi by parts."""
    Q = sp.expand(Q); tot = 0
    for k in range(4):
        part = Q.coeff(Bs, k) if k else Q.subs(Bs, 0)
        psi = phi
        for _ in range(k):
            psi = BE(psi, 4)
        for s, g in FUN.items():
            c = part.coeff(s)
            if c != 0:
                tot += c*INL(g, psi)
    return sp.simplify(tot)


def local_pairing(X, Ppoly, phi):
    """Euclidean pairing of the Lorentzian local term X * P(B) delta/a^D with phi: i X (P(B_E) phi)(0), D = 4 + eps."""
    Ppoly = sp.expand(Ppoly.subs(Dsym, Dd)); tot = 0; psi = phi
    for k in range(4):
        c = Ppoly.coeff(Bs, k) if k else Ppoly.subs(Bs, 0)
        tot += c*psi.subs(t, 0)
        psi = BE(psi, Dd)
    return sp.I*X.subs(Dsym, Dd)*tot


def test(p, X, Ppoly, Q, qnorm, phi):
    ser = sp.series(Ipow(p, phi) - local_pairing(X, Ppoly, phi), eps, 0, 1).removeO()
    pole = sp.simplify(ser.coeff(eps, -1)); fin = sp.simplify(ser.coeff(eps, 0))
    return pole, sp.simplify(fin - qnorm*nonlocal_pairing(Q, phi))


der = derived.assemble(with_commutators=False)
q4 = sp.Rational(1, 4**4)
X111 = sp.I*P['111']['loc']                                # (111) local term = X111 * delta/a^D, printed with the i
cases = [('(111) printed [(4/y)^(D-2)]', None, X111, sp.Integer(1), P['111']['nonloc'], sp.Integer(1)),
         ('(112) printed', Dsym - 2, Kc, P['112']['locP'], P['112']['nonlocQ'], q4),
         ('(113) printed', Dsym - 1, Kc, P['113']['locP'], P['113']['nonlocQ'], q4),
         ("(114') derived", Dsym, Kc, der['114']['locP'], der['114']['nonlocQ'], q4),
         ('(147) printed (local ok, nonlocal printed)', Dsym, Kc, P['147B']['locP'], P['147B']['nonlocQ'], q4),
         ('A(114) printed local + derived nonlocal', Dsym, Kc, P['114A']['locP'], der['114']['nonlocQ'], q4)]
print('\nPart 2: D -> 4 on S^D; entries are (pole, finite part - nonlocal part) for phi = c^0 .. c^5')
ok2 = True
for name, p, X, Ppoly, Q, qn in cases:
    outs = []
    for k in range(6):
        phi = sp.expand((1 - 2*t)**k)
        if p is None:     # (111) is written for (4/y)^(D-2) = 4^(D-2) y^(2-D)
            ser = sp.series(4**(Dd - 2)*Ipow(Dd - 2, phi) - local_pairing(X, Ppoly, phi), eps, 0, 1).removeO()
            pole = sp.simplify(ser.coeff(eps, -1)); fin = sp.simplify(ser.coeff(eps, 0))
            outs.append((pole, sp.simplify(fin - nonlocal_pairing(Q, phi))))
        else:
            outs.append(test(p.subs(Dsym, Dd), X, Ppoly, Q, qn, phi))
    allzero = all(a == 0 and b == 0 for a, b in outs)
    print(f'  {name:44s} all zero: {allzero}')
    if not allzero:
        for k, (a, b) in enumerate(outs):
            print(f'      phi = c^{k}: pole = {sp.factor(a)},  finite difference = {sp.factor(b)}')
    if name.startswith(('(111)', '(112)', '(113)', "(114')")):
        ok2 &= allzero
print('\nPart 1 OK:', ok1, '| Part 2 (111)-(113) and derived (114\') OK:', ok2)
print(f'runtime {time.time() - t0:.1f} s')
