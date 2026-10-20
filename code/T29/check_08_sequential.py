"""check_08_sequential.py -- T29 sequential pass: independent checks of the local one-loop correction C (44) with
the CORRECTED inputs (corrected_inputs.py; T28's corrected C (43') = C (11')).

Part A  (independent of the structure decomposition used by derived.py)
    The renormalized counterterm part of -iM~^2 is obtained directly from the Lagrangian C (10),
        DL~ = 1/2 c1 k^2 Box phi~ Box phi~ a^2 - 1/2 c2 k^2 H^2 d_mu phi~ d^mu phi~ + 1/2 c3 k^2 H^4 phi~^2 a^2
              - 1/2 c4 k^2 H^2 grad phi~ . grad phi~ ,
    with the de Sitter Box of C (12) acting on phi~, the flat measure and eta^{mu nu} = diag(-1,1,1,1), and with the
    insertion rule of T10 (1) (vertices ADDED, c_i -> Delta c_i after the divergences cancel):
        int d^4x' (-iM~^2_ct)(x;x') F(x') = i E[F](x),   E = Euler-Lagrange operator of DL~ (sympy euler_equations).
    With C (9) (M~^2 = i (-iM~^2)) and (C.27'), the source per u~0 is  Q_ct = E[Phi~0]/(kappa^2 a^2 Phi~0).
    The 4-point term (T03: -iM~^2_4pt = 2 i kappa^2 H^4 a^2/(16 pi^2) delta^4) adds 2 eps H^4.
    Expected: Q = H^4 (Delta c3 + 2 eps) + (k^2 H^2/a^2)(8 Delta c1 - Delta c4) = derived.local_source_Q(corrected),
    in particular the c2 vertex (= H^2 d^2, T10-4) annihilates the tree mode exactly.
Part B  (exact solution; independent of the late-time series machinery of derived.py)
    [d_t^2 + c H d_t + k^2/a^2] u~1 = Q u~0 with zero data at eta_i = -1/H is solved by Green-function quadrature
    (mpmath, 45 digits; routine fit_late of check_local_source.py) at s = ln a = 25, 30, 35 and sqrt(2k) u~1 is
    fitted to A s^2 + B s + C.  Sample values Delta c1 = 0.3, Delta c2 = -0.2, Delta c3 = 0.01, Delta c4 = 0.7,
    eps = 1/(16 pi^2), H = 1, k = 0.5.
    Expected: c = 1 (derived operator): A = 0, B = Delta c3 + 2 eps;  c = 3 (printed operator): A = 0,
    B = (Delta c3 + 2 eps)/3.  Variants (c = 1): R2 bookkeeping (d7, d9 terms) -> same A, B (only a^-3 sources);
    Paper A's L_hidden with h2 = 0.4, h3 = -1.5, h4 = 0.9 -> B shifted by h3 eps only.
Runtime: ~40 s (quadratures run one after another).
"""
import sympy as sp
import mpmath as mp
from sympy.calculus.euler import euler_equations
import derived as dv
from printed_inputs import H, k, eps, Dc1, Dc2, Dc3, Dc4
from corrected_inputs import VARIANTS, h2, h3, h4
from check_local_source import fit_late

mp.mp.dps = 45   # the c = 3 Green function cancels terms ~ e^{3 s}: needs > 40 digits at s = 35


def part_A():
    print('Part A: counterterm vertices from the Lagrangian C (10) (Euler-Lagrange, flat measure, vertices added)')
    eta, x, y, z = sp.symbols('eta x y z', real=True)
    Hs, ks, kap = sp.symbols('H k kappa', positive=True)
    c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4', real=True)
    f = sp.Function('phi')(eta, x, y, z)
    a = -1/(Hs*eta)
    box = lambda F: (-sp.diff(F, eta, 2) - 2*a*Hs*sp.diff(F, eta) + sp.diff(F, x, 2) + sp.diff(F, y, 2)
                     + sp.diff(F, z, 2))/a**2                                     # C (12)
    dmu_dmu = -sp.diff(f, eta)**2 + sp.diff(f, x)**2 + sp.diff(f, y)**2 + sp.diff(f, z)**2
    gradgrad = sp.diff(f, x)**2 + sp.diff(f, y)**2 + sp.diff(f, z)**2
    dL = (sp.Rational(1, 2)*c1*kap**2*box(f)**2*a**2 - sp.Rational(1, 2)*c2*kap**2*Hs**2*dmu_dmu
          + sp.Rational(1, 2)*c3*kap**2*Hs**4*f**2*a**2 - sp.Rational(1, 2)*c4*kap**2*Hs**2*gradgrad)   # C (10)
    EL = euler_equations(dL, [f], [eta, x, y, z])[0].lhs                          # delta DS / delta phi~
    phi0 = sp.exp(-sp.I*ks*eta + sp.I*ks*x)                                       # Phi~0 (k along x), C (23)
    E0 = sp.simplify(EL.subs(f, phi0).doit()/phi0)
    Q_ct = sp.simplify(sp.expand(E0/(kap**2*a**2)))
    # in late-time variables
    A, L = dv.A, dv.L
    Q_ct_late = sp.expand(sp.simplify(Q_ct.subs(eta, -1/(Hs*A))))
    Q_ct_late = Q_ct_late.subs({c1: Dc1, c2: Dc2, c3: Dc3, c4: Dc4, Hs: H, ks: k})
    Q_total = sp.expand(Q_ct_late + 2*eps*H**4)                                   # + 4-point term (T03)
    Q_der = sp.expand(dv.to_late(dv.local_source_Q(VARIANTS['corrected'], 'L')))
    ok = sp.simplify(Q_total - Q_der) == 0
    expected = H**4*(Dc3 + 2*eps) + k**2*H**2*(8*Dc1 - Dc4)/A**2
    ok2 = sp.simplify(Q_total - expected) == 0
    print('   Q_ct (Euler-Lagrange of C (10)) =', sp.collect(Q_ct_late, A))
    print('   Q_ct + 2 eps H^4                =', sp.collect(Q_total, A))
    print('   derived.local_source_Q(corrected)=', sp.collect(Q_der, A))
    print('   equal:', ok, '; equals H^4 (Dc3 + 2 eps) + (k^2 H^2/a^2)(8 Dc1 - Dc4):', ok2)
    # separate vertices on the tree mode
    for nm, cc in (('c1', c1), ('c2', c2), ('c3', c3), ('c4', c4)):
        part = sp.simplify(sp.diff(Q_ct, cc))
        print('   vertex %s on Phi~0 / (kappa^2 a^2 Phi~0) = %s' % (nm, sp.simplify(part.subs(eta, -1/(Hs*A)))))
    print('   (the c2 vertex H^2 d^2 annihilates the on-shell tree mode; c1 gives only k^2/a^2)')
    return ok and ok2


def part_B():
    print('Part B: exact solution with the corrected local source, fit sqrt(2k) u~1 = A s^2 + B s + C at s = 25, 30, 35')
    kk = mp.mpf('0.5')
    vals = {H: 1, k: sp.Rational(1, 2), Dc1: sp.Rational(3, 10), Dc2: sp.Rational(-1, 5), Dc3: sp.Rational(1, 100),
            Dc4: sp.Rational(7, 10), eps: 1/(16*sp.pi**2), h2: sp.Rational(2, 5), h3: sp.Rational(-3, 2),
            h4: sp.Rational(9, 10)}
    epsn = mp.mpf(1)/(16*mp.pi**2)
    B1 = mp.mpf('0.01') + 2*epsn
    cases = [('corrected', 1, 0, B1), ('corrected', 3, 0, B1/3),
             ('corrected_R2_bookkeeping', 1, 0, B1),
             ('corrected_with_A_Lhidden', 1, 0, B1 + mp.mpf('-1.5')*epsn),
             ('corrected_4pt_absorbed', 1, 0, mp.mpf('0.01'))]
    allok = True
    for nm, c, Aexp, Bexp in cases:
        Q = dv.local_source_Q(VARIANTS[nm], 'L')
        sol = fit_late(Q, vals, c, kk, s_list=(25, 30, 35))
        dA, dB = abs(sol[0] - Aexp), abs(sol[1] - Bexp)
        ok = dA < mp.mpf('1e-9') and dB < mp.mpf('1e-9')
        allok &= ok
        print('   %-26s c=%d : fit A = %-22s B = %-22s expected B = %-16s |dA| = %.1e |dB| = %.1e %s'
              % (nm, c, mp.nstr(sol[0], 10), mp.nstr(sol[1], 14), mp.nstr(Bexp, 12), float(dA), float(dB),
                 'OK' if ok else 'MISMATCH'))
    return allok


if __name__ == '__main__':
    import time
    t0 = time.time()
    rA = part_A()
    t1 = time.time()
    print('   (Part A: %.1f s)' % (t1 - t0))
    rB = part_B()
    print('   (Part B: %.1f s)' % (time.time() - t1))
    print('ALL OK' if (rA and rB) else 'SOME CHECK FAILED', ' runtime %.1f s' % (time.time() - t0))
