"""check_beta2_local_diagnostic.py -- T24 DIAGNOSTIC (not used for any T24 target): which value of the
(1/y)^(D-2) coefficient c2 of the beta2 Total (Table XII) does Paper B (arXiv:1704.05880v3) itself use in
its LOCAL tables?  Printed rows 6 and 7 of Table VI are reproduced only with c2(beta2; D=4) = -1/64,
while the printed Table XII Total gives +1/64.  The beta2 entries of Tables III-V depend on c2(D) for
general D and therefore discriminate between
   printed:  c2 = -(D-2)(D(D-4)-4)/512      and      sign-flipped:  c2 = +(D-2)(D(D-4)-4)/512.
(Tables III-V are targets of T23; here they are read only for this comparison.)

Method (all D general):
  * local parts of (1/y)^(D-2), (1/y)^(D-1) from the printed (145), (146):
      Pf*16(D-2) delta/a^D  and  Pf*{8/(D-2) Box/H^2 - 8} delta/a^D,  Pf = i H^-D pi^(D/2)/((D-4)(D-3)Gamma(D/2)4^(D/2));
    with Nfac*Pf = (4/(D-2)^2) U/kappa^2, U = i kappa^2 H^(D-4) Gamma(D/2)/((4 pi)^(D/2)(D-4)(D-3)) (table unit);
  * a' -> a under delta (primed factors moved inside the unprimed derivatives), then every power of a is
    moved to the left with Box(a^n G) = a^n Box G - n(n+D-1)H^2 a^n G - 2nH a^(n-1) d0 G (derived below
    in explicit coordinates for a generic G), d0 Box = Box d0 - 2Ha Box - (D-2)H^2 d0 and
    d0^2 = -a^2 Box - (D-2)H a d0 + Lap (definition of Box);
  * cross-check of the algebra: alpha acting on the Table XI Total, compared with (149) applied by hand
    (agreement), with the printed local part of (151) and with the alpha entries of Tables III-V.
Result: the derived alpha local part agrees with (149) applied by hand and with the alpha entries of
Tables III and IV and the Ha d0 Box entry of Table V, but NOT with the printed (151) coefficients of H^2 Lap,
H^3 a d0 and H^4 a^2, nor with the alpha H^2 Lap entry D/(D-1) of Table V (side observation for T23, not a
T24 target).  The c1-only beta2 entries (a^2 Box^2,
H^2 Lap, H a d0 Box) agree with the printed ones; the c2-dependent entries (H^2 a^2 Box, H^4 a^2) agree with
neither c2 value, and the c2 values they imply are mutually inconsistent, so Tables III-V cannot decide the
beta2 sign.  Runtime: a few seconds.
Status (sequential pass): first-draft diagnostic only, superseded by T23 (local parts; T23-1, T23-2).
The beta2 sign question is settled by T17-1 (the printed Table XII Total is -1 times its rows' Total).
"""
import sympy as sp

D, H = sp.symbols('D H', positive=True)
R = sp.Rational


# ---------------------------------------------------------------- derive the commutation rule
def derive_rule():
    eta = sp.Symbol('eta', negative=True)
    n = sp.Symbol('n')
    xs = sp.symbols('x1:4')
    G = sp.Function('G')(eta, *xs)
    a = -1/(H*eta)
    lap = lambda F: sum(sp.diff(F, xi, 2) for xi in xs)       # D-1 = 3 here; the rule is D-general below
    # general-D Box acting on functions of eta and x: a^-2(-d0^2 - (D-2)Ha d0 + Lap)
    box = lambda F: (-sp.diff(F, eta, 2) - (D - 2)*H*a*sp.diff(F, eta) + lap(F))/a**2
    lhs = box(a**n*G)
    rhs = a**n*box(G) - n*(n + D - 1)*H**2*a**n*G - 2*n*H*a**(n - 1)*sp.diff(G, eta)
    ok1 = sp.simplify(sp.expand(lhs - rhs)) == 0
    comm = sp.diff(box(G), eta) - (box(sp.diff(G, eta)) - 2*H*a*box(G) - (D - 2)*H**2*sp.diff(G, eta))
    ok2 = sp.simplify(sp.expand(comm)) == 0
    return ok1, ok2


# ---------------------------------------------------------------- local operator algebra
# term key (m, i, j, k):  a^m d0^i Box^j Lap^k delta^D(x-x'),  i in {0,1}
def add(d, k, v):
    d[k] = sp.expand(d.get(k, 0) + v)


def d0_on(m, i, j, k, c, out):
    """d0 applied to G = d0^i Box^j Lap^k delta (no a^m prefactor handled here: a^m is passed along)."""
    if i == 0:
        add(out, (m, 1, j, k), c)
    else:  # d0^2 = -a^2 Box - (D-2) H a d0 + Lap
        add(out, (m + 2, 0, j + 1, k), -c)
        add(out, (m + 1, 1, j, k), -(D - 2)*H*c)
        add(out, (m, 0, j, k + 1), c)


def box_on(terms):
    out = {}
    for (m, i, j, k), c in terms.items():
        # a^m Box G
        if i == 0:
            add(out, (m, 0, j + 1, k), c)
        else:  # Box d0 X = d0 Box X + 2 H a Box X + (D-2) H^2 d0 X
            add(out, (m, 1, j + 1, k), c)
            add(out, (m + 1, 0, j + 1, k), 2*H*c)
            add(out, (m, 1, j, k), (D - 2)*H**2*c)
        # - m(m+D-1) H^2 a^m G
        add(out, (m, i, j, k), -m*(m + D - 1)*H**2*c)
        # - 2 m H a^(m-1) d0 G
        d0_on(m - 1, i, j, k, -2*m*H*c, out)
    return {k: v for k, v in out.items() if v != 0}


def apply_op(pref_out, pref_in, nbox, nlap, terms):
    """a^pref_out * Box^nbox Lap^nlap [ a^pref_in * terms ]."""
    t = {(m + pref_in, i, j, k): c for (m, i, j, k), c in terms.items()}
    for _ in range(nbox):
        t = box_on(t)
    t = {(m, i, j, k + nlap): c for (m, i, j, k), c in t.items()}
    return {(m + pref_out, i, j, k): c for (m, i, j, k), c in t.items()}


def local_part(c1, c2, ops):
    """Local part of sum over (weight, outer a-power, inner a-power, nBox, nLap, H-power) of the operator
    acting on f = Nfac[c1 y^(1-D) + c2 y^(2-D)]; in units of U (kappa^2 and i stripped).
    Nfac*[c1*loc(y^(1-D)) + c2*loc(y^(2-D))] = K U { c1 (8/(D-2) Box/H^2 - 8) + 16(D-2) c2 } [a^-D delta],
    K = 4/(D-2)^2, where the Box of (146) acts on a^-D delta; the primed prefactor a'^pi is moved inside
    every unprimed derivative, i.e. it multiplies a^-D delta before any Box acts."""
    K = 4/(D - 2)**2
    out = {}
    for (w, po, pi, nb, nl, hp) in ops:
        T0 = {(pi - D, 0, 0, 0): sp.Integer(1)}
        T1 = box_on(T0)
        base = {}
        for k, v in T1.items():
            add(base, k, K*c1*8/(D - 2)/H**2*v)
        add(base, (pi - D, 0, 0, 0), K*(-8*c1 + 16*(D - 2)*c2))
        res = apply_op(po, 0, nb, nl, base)
        for k, v in res.items():
            add(out, k, w*H**hp*v)
    return {k: sp.factor(sp.simplify(v)) for k, v in out.items() if sp.simplify(v) != 0}


def show(res, label):
    print(f"  {label}:")
    for (m, i, j, k), v in sorted(res.items(), key=lambda t: (-t[0][2], t[0][1], t[0][3])):
        name = f"a^({sp.simplify(m)}) " + ('d0 ' if i else '') + (f'Box^{j} ' if j else '') + (f'Lap^{k}' if k else '')
        print(f"      {name:28s}: {v}")


if __name__ == '__main__':
    ok1, ok2 = derive_rule()
    print(f"== commutation rules derived in explicit coordinates: (148)-type rule {ok1}, [d0, Box] rule {ok2} ==")
    # alpha: (aa')^{D/2+1} Box^2 : outer a^{D/2+1}, inner a'^{D/2+1} -> a^{D/2+1}
    ca2 = -D/(64*(D - 1))
    resA = local_part(0, ca2, [(1, D/2 + 1, D/2 + 1, 2, 0, 0)])
    show(resA, "alpha f_alpha local part (units U), cf. printed (151)")
    printed151 = {(2, 0, 2, 0): -D/(D**2 - 3*D + 2), (2, 0, 1, 0): D*(D - 4)/(2*(D - 1))*H**2,
                  (1, 1, 1, 0): -2*D/(D - 1)*H, (0, 0, 0, 1): D/(D - 1)*H**2,
                  (1, 1, 0, 0): -D*(D - 2)/(D - 1)*H**3, (2, 0, 0, 0): H**4}
    diffs = {k: sp.simplify(resA.get(k, 0) - v) for k, v in printed151.items()}
    extra = [k for k in resA if k not in printed151]
    print(f"  alpha vs printed (151) local part (with a^2 Box^2 without the misprinted H^2): diffs {diffs}; extra keys {extra}")
    tabA = {(2, 0, 0, 0): (-D**3*(D - 2)/(16*(D - 1))*H**4, 'Table III H^4 a^2'),
            (2, 0, 2, 0): (-D/(D**2 - 3*D + 2), 'Table IV a^2 Box^2'),
            (2, 0, 1, 0): (D*(D - 4)/(2*(D - 1))*H**2, 'Table IV H^2 a^2 Box'),
            (0, 0, 0, 1): (D/(D - 1)*H**2, 'Table V H^2 Lap'),
            (1, 1, 1, 0): (-2*D/(D - 1)*H, 'Table V H a d0 Box')}
    for k, (v, nm) in tabA.items():
        print(f"  alpha vs printed {nm:22s}: derived - printed = {sp.factor(sp.simplify(resA.get(k, 0) - v))}")

    # beta2 = (aa')^{D/2}(a^2+a'^2) H^2 Box : two pieces: outer a^{D/2+2}, inner a^{D/2}; outer a^{D/2}, inner a^{D/2+2}
    b2ops = [(1, D/2 + 2, D/2, 1, 0, 2), (1, D/2, D/2 + 2, 1, 0, 2)]
    c1b = (D - 2)**2*D/(64*(D - 1))
    printed_b2 = {(2, 0, 2, 0): D/(D**2 - 3*D + 2),
                  (2, 0, 1, 0): (D**5 - 6*D**4 + 5*D**3 + 34*D**2 - 12*D + 8)/(4*(D - 2)*(D - 1)**2)*H**2,
                  (2, 0, 0, 0): (D**6 - 9*D**5 + 16*D**4 + 36*D**3 - 72*D**2 + 16*D + 32)/(16*(D**2 - 3*D + 2))*H**4,
                  (0, 0, 0, 1): D*(D**2 - 2*D + 4)/(D**2 - 3*D + 2)*H**2,
                  (1, 1, 1, 0): 2*D/(D - 1)*H}
    for lab, c2b in (("printed Table XII: c2 = -(D-2)(D(D-4)-4)/512", -(D - 2)*(D*(D - 4) - 4)/512),
                     ("sign-flipped: c2 = +(D-2)(D(D-4)-4)/512", (D - 2)*(D*(D - 4) - 4)/512)):
        res = local_part(c1b, c2b, b2ops)
        show(res, f"beta2 f_beta2 local part, {lab}")
        for k, v in printed_b2.items():
            d = sp.factor(sp.simplify(res.get(k, 0) - v))
            print(f"      vs printed Tables III-V entry for key {k}: derived - printed = {d}")
