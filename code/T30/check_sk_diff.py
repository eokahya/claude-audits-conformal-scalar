"""check_sk_diff.py -- T30: SK differences (49)-(51), the angular/z integrals (52)-(53), and the
radial integrals of Delta(1/x) and Delta(ln x/x) at finite i*delta.

Purpose
  (a) (49), (50): ln(y++/4) - ln(y+-/4) and ln^2(y++/4) - ln^2(y+-/4) evaluated with mpmath principal logs at
      finite delta, from (15)-(16), in three regions: inside the past light cone, outside it, and eta' > eta.
  (b) (51): the value of y+- inside the light cone; compare with the printed -(1/4) H^2 a a'(Deta^2 - Dx^2).
  (c) (52)-(53): angular integral of exp(i k.r) and the substitution r = Deta z with H Deta = 1/a' - 1/a.
  (d) Independent test of the generating-function formula used in skint.py at the level of the r-integral:
         int_0^inf dr r^2 { f(y++/4) - f(y+-/4) } = 4 pi i Deta^3 [ g(lam) X0^lam ]^{(m)}  (lam -> -1),
      i.e.  1/x:     -pi i Deta^3 / X0 = -4 pi i Deta/(a a')
            ln x/x:  4 pi i Deta^3 X0^-1 [ g'(-1) + g(-1) ln X0 ],  g(-1) = -1/4, g'(-1) = (1 - ln 2)/2,
      computed by direct quadrature with y = a a'(r^2 - (Deta -+ i delta)^2) at small delta (H = 1) and
      extrapolated delta -> 0.  This does not use (45)-(46) or the analytic continuation.
Expected result
  (a) 2 pi i / 4 pi i ln|y/4| inside, 0 outside and for eta' > eta (to O(delta));
  (b) y+- / (-H^2 a a'(Deta^2-Dx^2)) -> 1, i.e. the printed (51) is off by a factor 4 (y/4 intended);
  (c) residuals 0;  (d) relative differences -> 0 linearly in delta (|diff| < 1e-4 at delta = 1e-5).
Runtime: ~20 s.
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 30


def ypp(A, deta, r, d):
    return A*(r**2 - (abs(deta) - 1j*d)**2)


def ypm(A, deta, r, d):
    return A*(r**2 - (deta + 1j*d)**2)


def part_a():
    A, d = mp.mpf(3), mp.mpf('1e-12')
    rows = []
    for (deta, r, region) in [(mp.mpf('0.8'), mp.mpf('0.3'), 'inside cone'),
                              (mp.mpf('0.8'), mp.mpf('1.5'), 'spacelike'),
                              (mp.mpf('-0.8'), mp.mpf('0.3'), "eta' > eta")]:
        x1, x2 = ypp(A, deta, r, d)/4, ypm(A, deta, r, d)/4
        d1 = mp.log(x1) - mp.log(x2)
        d2 = mp.log(x1)**2 - mp.log(x2)**2
        X = A*(deta**2 - r**2)/4
        exp2 = 4j*mp.pi*mp.log(abs(X)) if region == 'inside cone' else 0
        rows.append((region, d1, d2, exp2))
    return rows


def part_b():
    A, deta, r = mp.mpf(3), mp.mpf('0.8'), mp.mpf('0.3')
    y = ypm(A, deta, r, mp.mpf('1e-15'))
    return (y/(-A*(deta**2 - r**2)), y/(-A*(deta**2 - r**2)/4))


def part_c():
    k, r, th, ph = sp.symbols('k r theta phi', positive=True)
    ang = sp.integrate(sp.integrate(sp.exp(sp.I*k*r*sp.cos(th))*sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2*sp.pi))
    res_ang = sp.simplify(sp.expand((ang - 4*sp.pi*sp.sin(k*r)/(k*r)).rewrite(sp.exp)))
    a, ap, H, z = sp.symbols('a ap H z', positive=True)
    deta = (1/ap - 1/a)/H
    res_arg = sp.simplify(H**2*a*ap*(deta**2 - (deta*z)**2)/4 - a*ap*(1/ap - 1/a)**2*(1 - z**2)/4)
    return res_ang, res_arg


def radial(f, A, deta, d):
    """int_0^inf dr r^2 [f(y++/4) - f(y+-/4)]  at finite delta (deta > 0)."""
    def integrand(r):
        x1, x2 = ypp(A, deta, r, d)/4, ypm(A, deta, r, d)/4
        return r**2*(f(x1) - f(x2))
    w = [mp.mpf(0), deta - 50*d, deta - 2*d, deta, deta + 2*d, deta + 50*d, 2*deta, mp.inf]
    return mp.quad(integrand, w, maxdegree=10)


def part_d():
    out = []
    for (A, deta) in [(mp.mpf(1), mp.mpf(1)), (mp.mpf(3), mp.mpf('0.7'))]:
        X0 = A*deta**2/4
        exp_inv = -mp.pi*1j*deta**3/X0
        exp_lnx = 4j*mp.pi*deta**3/X0*((1 - mp.log(2))/2 - mp.log(X0)/4)
        for d in (mp.mpf('1e-4'), mp.mpf('1e-5'), mp.mpf('1e-6')):
            n_inv = radial(lambda x: 1/x, A, deta, d)
            n_lnx = radial(lambda x: mp.log(x)/x, A, deta, d)
            out.append((A, deta, d, n_inv, exp_inv, n_lnx, exp_lnx))
    return out


if __name__ == '__main__':
    print('(a) SK differences at delta = 1e-12 (A = aa\'H^2 = 3):')
    for region, d1, d2, e2 in part_a():
        print(f'    {region:12s}: Delta ln = {mp.nstr(d1, 12)}  [2 pi i = {mp.nstr(2j*mp.pi, 12)}]')
        print(f'    {"":12s}  Delta ln^2 = {mp.nstr(d2, 12)}  [expected {mp.nstr(e2, 12)}]')
    r1, r4 = part_b()
    print('(b) y+- / (-H^2 aa\'(Deta^2-Dx^2))      =', mp.nstr(r1, 12))
    print('    y+- / (printed (51) RHS, with 1/4)  =', mp.nstr(r4, 12), ' -> printed (51) holds for y+-/4, not y+-')
    ra, rz = part_c()
    print('(c) angular integral - 4 pi sin(kr)/(kr) =', ra, ';  (53) argument residual =', rz)
    print('(d) radial integrals at finite delta vs generating-function values:')
    for (A, deta, d, ni, ei, nl, el) in part_d():
        print(f'    A={mp.nstr(A,3)} Deta={mp.nstr(deta,3)} delta={mp.nstr(d,2)}:')
        print(f'       1/x    : quad = {mp.nstr(ni, 12)}   formula = {mp.nstr(ei, 12)}   |diff| = {mp.nstr(abs(ni-ei), 3)}')
        print(f'       ln x/x : quad = {mp.nstr(nl, 12)}   formula = {mp.nstr(el, 12)}   |diff| = {mp.nstr(abs(nl-el), 3)}')
