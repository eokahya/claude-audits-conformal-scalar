"""
check_G08_pointwise.py -- G08 part (c): the nonlocal ln(aa') sector, brute force in position space.

Purpose
  Independent of the mixed-representation engine: evaluate the 3-point kernel at x != x'
  directly from the definition (13) (A (13) = B (13)),
       -iM^2_3pt(x;x') = < i dS/dphi~(x)  i dS/dphi~(x') >_0 ,
  with the O(kappa) vertex obtained by sympy's euler_equations from the linear terms of
  B (14) + (15) (kinetic + conformal, rescaled frame), all components, and with the graviton
  propagator replaced by its ln part  <h_ij(x) h_kl(x')> = k [T^A]_ijkl [ln a + ln a']  (B (42), (45)),
  B and C parts set to zero.  All four vertex orderings (KK, KC, CK, CC) are included.
  Compared with the canonical nonlocal formula of check_G08_sector.py (= ledger T14 (8) + T19 (1)):
     N = kappa^2 k { -2(D-4)/(D-3) ln(aa') Lap^2 G + 2/(D-3) H(a-a') d0 Lap G
                     + (D-2)/((D-1)(D-3)) H^2 (a^2+a'^2) Lap G } ,     G = i Delta_cf (flat).
Method: exact rational arithmetic (sympy); ln a, ln a' kept as symbols; D = 4 (three spacelike
  points and one timelike point) and D = 5 (three spacelike points).
Expected: difference exactly 0 at every point, separately for the ln a, ln a' and ln-free parts;
  the CC-CC ordering contributes exactly 0.
Runtime: ~2 s.
"""
import itertools
import sympy as sp
from sympy.calculus.euler import euler_equations

H = sp.Rational(3, 2)
kap = sp.Symbol('kappa')
Lx, Lxp = sp.symbols('Lx Lxp')      # ln a(eta), ln a(eta')


def run(Dv, points):
    n = Dv - 1
    X = sp.symbols(f'x0:{Dv}')
    etam = sp.diag(-1, *([1] * n))
    xi = sp.Rational(Dv - 2, 4 * (Dv - 1))
    phi = sp.Function('phi')(*X)
    hf = {}
    hm = sp.zeros(Dv, Dv)
    for i in range(1, Dv):
        for j in range(i, Dv):
            f = sp.Function(f'h{i}{j}')(*X)
            hf[(i, j)] = f
            hm[i, j] = hm[j, i] = f
    hup = etam * hm * etam
    htr = sum(etam[m, m] * hm[m, m] for m in range(Dv))
    d = lambda e, m: sp.diff(e, X[m])
    # B (14), O(kappa): -1/2 d phi d phi kappa (1/2 eta h - h^{mu nu});  B (15), O(kappa)
    L1 = -sp.Rational(1, 2) * kap * sum((etam[m, m] * (1 if m == nn else 0) * htr / 2 - hup[m, nn]) * d(phi, m) * d(phi, nn)
                                        for m in range(Dv) for nn in range(Dv))
    R1 = (-sum(etam[l, l] * d(d(htr, l), l) for l in range(Dv))
          + sum(d(d(hup[m, nn], m), nn) for m in range(Dv) for nn in range(Dv)))
    L1 += -xi / 2 * kap * phi**2 * R1
    E = euler_equations(L1, [phi], X)[0].lhs   # dS/dphi
    E = sp.expand(E)
    # parse E = sum c * (d^alpha h_ij) * (d^beta phi)
    atoms_h = [a for a in E.atoms(sp.Derivative, sp.Function) if any(a.has(f) for f in hf.values())]
    atoms_p = [a for a in E.atoms(sp.Derivative, sp.Function) if a.has(phi) and not any(a.has(f) for f in hf.values())]
    sym = {a: sp.Dummy() for a in atoms_h + atoms_p}
    Ep = sp.Poly(E.xreplace(sym), *[sym[a] for a in atoms_h + atoms_p])
    inv = {v: k for k, v in sym.items()}
    terms = []
    for mon, c in Ep.terms():
        fac = [inv[s] for s, e in zip(Ep.gens, mon) if e]
        assert len(fac) == 2 and all(e <= 1 for e in mon)
        ah = [f for f in fac if f in atoms_h][0]
        ap = [f for f in fac if f in atoms_p][0]

        def decode(atom):
            if isinstance(atom, sp.Derivative):
                base = atom.expr
                ords = [0] * Dv
                for v, k in atom.variable_count:
                    ords[X.index(v)] += k
            else:
                base, ords = atom, [0] * Dv
            return base, tuple(ords)
        hb, ho = decode(ah)
        _, po = decode(ap)
        ij = [key for key, f in hf.items() if f == hb][0]
        cc = sp.expand(c)
        terms.append((cc, ij, ho, po))
    print(f"  D = {Dv}: vertex dS/dphi has {len(terms)} terms (h derivative orders 0..2, phi orders 0..2)")

    def T(i, j, k, l):
        dl = lambda a, b: 1 if a == b else 0
        return dl(i, k) * dl(j, l) + dl(i, l) * dl(j, k) - sp.Rational(2, Dv - 3) * dl(i, j) * dl(k, l)

    # explicit: d/dt ln(-1/(H t)) = -1/t ; d^n = (-1)^n (n-1)! / t^n
    def dlog(nd, t, Lsym):
        return Lsym if nd == 0 else (-1)**nd * sp.factorial(nd - 1) / t**nd

    Dl = sp.symbols(f'D0:{Dv}')
    s2 = -Dl[0]**2 + sum(q**2 for q in Dl[1:])
    if Dv == 4:
        Gexpr = 1 / (4 * sp.pi**2 * s2)
    else:
        Gexpr = sp.gamma(sp.Rational(Dv, 2) - 1) / (4 * sp.pi**sp.Rational(Dv, 2)) * s2**(1 - sp.Rational(Dv, 2))
    cache = {}

    def Gd(ords, Dval):
        if ords not in cache:
            e = Gexpr
            for m, k in enumerate(ords):
                if k:
                    e = sp.diff(e, Dl[m], k)
            cache[ords] = e
        return sp.radsimp(cache[ords].xreplace(dict(zip(Dl, Dval))))

    for (t, tp, dx) in points:
        Dval = (t - tp,) + tuple(dx)
        tot = {'KK': 0, 'cross': 0, 'CC': 0}
        for (c1, ij, ho1, po1), (c2, kl, ho2, po2) in itertools.product(terms, repeat=2):
            Tv = T(ij[0] - 1, ij[1] - 1, kl[0] - 1, kl[1] - 1)
            if Tv == 0:
                continue
            # graviton: d^ho1_x d^ho2_x' [ln a + ln a']
            sp1, sp2 = any(ho1[1:]), any(ho2[1:])
            g = 0
            if not sp1 and not sp2:
                if sum(ho2) == 0:
                    g += dlog(ho1[0], t, Lx)
                if sum(ho1) == 0:
                    g += dlog(ho2[0], tp, Lxp)
            if g == 0:
                continue
            # scalar: d^po1_x d^po2_x' G(x - x') = (-1)^{|po2|} d^{po1+po2} G
            ords = tuple(a + b for a, b in zip(po1, po2))
            gv = (-1)**sum(po2) * Gd(ords, Dval)
            val = -c1 * c2 * Tv * g * gv         # (i)(i) = -1 ; k = 1
            # conformal vertex terms: phi undifferentiated, two derivatives on h; kinetic: <= 1 on h
            k1 = 'C' if sum(ho1) == 2 and sum(po1) == 0 else 'K'
            k2 = 'C' if sum(ho2) == 2 and sum(po2) == 0 else 'K'
            key = 'CC' if k1 == k2 == 'C' else ('KK' if k1 == k2 == 'K' else 'cross')
            tot[key] += val
        direct = sp.expand(tot['KK'] + tot['cross'] + tot['CC'])
        # prediction (ledger T14 (8) + T19 (1) = check_G08_sector.py canonical normal part)
        a, ap = -1 / (H * t), -1 / (H * tp)
        lapG = sum(Gd(tuple(2 if m == j else 0 for m in range(Dv)), Dval) for j in range(1, Dv))
        lap2G = sum(Gd(tuple((2 if m == j else 0) + (2 if m == l else 0) for m in range(Dv)), Dval)
                    for j in range(1, Dv) for l in range(1, Dv))
        d0lapG = sum(Gd(tuple((1 if m == 0 else 0) + (2 if m == j else 0) for m in range(Dv)), Dval)
                     for j in range(1, Dv))
        Dd = sp.Integer(Dv)
        pred = kap**2 * (-2 * (Dd - 4) / (Dd - 3) * (Lx + Lxp) * lap2G + 2 / (Dd - 3) * H * (a - ap) * d0lapG
                         + (Dd - 2) / ((Dd - 1) * (Dd - 3)) * H**2 * (a**2 + ap**2) * lapG)
        diff = sp.expand(direct - pred)
        parts = [sp.simplify(diff.coeff(Lx)), sp.simplify(diff.coeff(Lxp)), sp.simplify(diff.subs({Lx: 0, Lxp: 0}))]
        kind = 'spacelike' if Dval[0]**2 < sum(q**2 for q in Dval[1:]) else 'timelike'
        print(f"   point t={t}, t'={tp}, dx={dx} ({kind}):")
        print(f"      direct = {sp.simplify(direct / kap**2)}  [x kappa^2 k]")
        print(f"      CC-CC ordering = {sp.simplify(tot['CC'])};  cross = {sp.simplify(tot['cross'] / kap**2)}")
        print(f"      direct - prediction: (ln a part, ln a' part, ln-free part) = {parts}")


print("(c) direct position-space evaluation of the ln sector of -iM^2_3pt at x != x'")
run(4, [(sp.Integer(-1), sp.Rational(-3, 2), (sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(1, 5))),
        (sp.Integer(-2), sp.Rational(-1, 2), (sp.Integer(2), sp.Integer(1), sp.Rational(1, 2))),
        (sp.Rational(-1, 3), sp.Rational(-1, 4), (sp.Rational(1, 7), sp.Rational(1, 11), sp.Rational(1, 13))),
        (sp.Integer(-1), sp.Integer(-2), (sp.Rational(1, 3), sp.Rational(1, 4), sp.Integer(0)))])
run(5, [(sp.Integer(-1), sp.Rational(-3, 2), (sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(1, 5), sp.Rational(1, 4))),
        (sp.Integer(-2), sp.Rational(-1, 2), (sp.Integer(2), sp.Integer(1), sp.Rational(1, 2), sp.Integer(1))),
        (sp.Rational(-1, 3), sp.Rational(-1, 4), (sp.Rational(1, 7), sp.Rational(1, 11), sp.Rational(1, 13), sp.Rational(1, 9)))])
