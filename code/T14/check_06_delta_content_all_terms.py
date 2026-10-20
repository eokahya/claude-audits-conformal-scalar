"""check_06_delta_content_all_terms.py -- T14 (sequential pass, resumed): delta content of ALL nine terms
of B (62) with constant coincident propagators.

Purpose
    The first version of the T14 hand-off "hidden delta content of the normal parts" listed only the terms
    2, 8 and 9 (those whose INNER pair is d0 d0'). Terms 3-7 also contain delta functions in the canonical
    split, because there an OUTER time derivative meets the INNER time derivative on the scalar line
    (term 3: outer d0' with inner d0'; terms 5-7 likewise with B). This script fixes the complete list.

What is checked (Paper B = arXiv:1704.05880v3, rescaled frame)
    (a) Constant-propagator kernel from the vertex, independent of the nine-term bookkeeping: with constant
        i Delta_I = A_I the graviton line carries no momentum, so P = Q = i p at x and P' = Q' = -i p at x'.
        -V^{mu nu} V'^{rho sigma} T^I_{mu nu rho sigma}, V_{mu nu} = P_(mu Q_nu) - (1/2) eta_{mu nu} P.Q,
        T^I = B (42)-(44), is evaluated by explicit index sums with symbolic momenta in D = 4, 5, 6 and
        compared with the sum of the nine terms of (62) (each translated to momentum space).
    (b) Canonical split (delta terms + terms with at most one time derivative on i Delta_cf) of each term,
        by polynomial division in p0 (d_mu -> i p_mu on functions of x - x', i Delta_cf -> -i/p^2,
        p^2 = -p0^2 + |p|^2). The local part of each term = its inner delta (the delta of (60), outer
        derivatives acting on A_c delta) + its "hidden" delta content.
    (c) The same with a delta engine in position space (copied from check_05; G = i Delta_cf,
        d0^2 G = lap G - i delta, d0' = -d0 and d_i' = -d_i on G), term by term.
    (d) Totals with the coincidence limits B (49)-(51) (A_c = -k Pc, B_c = -k/(D-2), C_c = k/((D-2)(D-3)),
        Pc = pi cot(pi D/2)), Laurent parts at D = 4, and the T10 classification (all hidden terms are
        H^2 lap delta = S4, the c4 form).

Expected result (per kappa^2; delta = delta^D(x-x'))
    term 1: 0 | term 2: inner -i C_A A_c d0^2, hidden -i C_A A_c lap | terms 3, 4: hidden +i A_c lap each |
    terms 5, 6, 7: hidden -i B_c lap each | term 8: inner -i B_c lap, hidden 0 |
    term 9: inner +i C_C C_c d0^2, hidden +i C_C C_c lap.
    Hidden total: i k {(C_A - 2) Pc + 2/(D-3)^2 + 3/(D-2)} lap delta  ->  i k (2/eps - 1/2) lap delta.
    Complete delta content of the constant parts: i k {X (d0^2 + lap) + [4/(D-2) - 2 Pc] lap} delta,
    X = C_A Pc + 2/(D-3)^2.  Every comparison prints True.

Runtime
    about 5 s (sympy; single process).
"""
import itertools

import sympy as sp

I = sp.I
D = sp.Symbol('D')
Pc, k, eps = sp.symbols('Pc k eps')
Ac, Bc, Cc = sp.symbols('A_c B_c C_c')
CA, CC = (D - 1)/(D - 3), 2*(D - 2)/(D - 3)
X = CA*Pc + 2/(D - 3)**2
SUB = {Ac: -k*Pc, Bc: -k/(D - 2), Cc: k/((D - 2)*(D - 3))}


def banner(s):
    print("== " + s + " ==")


# ---------------------------------------------------------------------------------------------
# the nine terms of (62) in momentum space, constant propagators.
# Outer and inner derivatives both act on i Delta_cf only:  d_mu -> i p_mu,  d'_mu -> -i p_mu.
# Spatial sums: d_i d'_i -> |p|^2 = s ; d_0 d'_0 -> p0^2 ; d_i d'_0 (x) d_i d'_0 -> s p0^2, etc.
p0, s = sp.symbols('p0 s')
NINE = [  # (label, propagator constant, coefficient in (62), momentum-space monomial of the 4 derivatives)
    ('term 1', Ac, -1, s*s),        # -d_i d'_i [A d_j d'_j F]
    ('term 2', Ac, CA, p0**4),      # +C_A d0 d0' [A d0 d0' F]
    ('term 3', Ac, -1, s*p0**2),    # -d_i d0' [A d_i d0' F]
    ('term 4', Ac, -1, s*p0**2),    # -d0 d_i' [A d0 d_i' F]
    ('term 5', Bc, 1, s*p0**2),     # +d0 d0' [B d_i d_i' F]
    ('term 6', Bc, 1, s*p0**2),     # +d_i d0' [B d0 d_i' F]
    ('term 7', Bc, 1, s*p0**2),     # +d0 d_i' [B d_i d0' F]
    ('term 8', Bc, 1, s*p0**2),     # +d_i d_i' [B d0 d0' F]
    ('term 9', Cc, -CC, p0**4),     # -C_C d0 d0' [C d0 d0' F]
]
# each pair (d_mu)(d'_mu) -> (i p)(-i p) = +p p, so the monomials carry sign +1.

banner("(a) constant-propagator kernel from the vertex (explicit index sums) == sum of the nine terms")


def kernel_from_vertex(Dv):
    R = range(Dv)
    ps = sp.symbols('q0:%d' % Dv)                      # lower-index momentum components p_mu
    eta = [-1 if m == 0 else 1 for m in R]
    u = [1] + [0]*(Dv - 1)
    eb = [[(eta[m] if m == n else 0) + u[m]*u[n] for n in R] for m in R]
    T = {}
    for m, n, r, t in itertools.product(R, R, R, R):
        tA = eb[m][r]*eb[t][n] + eb[m][t]*eb[r][n] - sp.Rational(2, Dv - 3)*eb[m][n]*eb[r][t]
        tB = -(u[m]*eb[n][r]*u[t] + u[m]*eb[n][t]*u[r] + u[n]*eb[m][r]*u[t] + u[n]*eb[m][t]*u[r])
        tC = (sp.Rational(2, (Dv - 3)*(Dv - 2))*((Dv - 3)*u[m]*u[n] + eb[m][n])*((Dv - 3)*u[r]*u[t] + eb[r][t]))
        T[m, n, r, t] = Ac*tA + Bc*tB + Cc*tC
    P = [I*ps[m] for m in R]                          # P = Q = i p at x
    Pp = [-I*ps[m] for m in R]                        # P' = Q' = -i p at x'

    def Vup(Pv, Qv):
        PQ = sum(eta[m]*Pv[m]*Qv[m] for m in R)
        Vl = [[sp.Rational(1, 2)*(Pv[m]*Qv[n] + Pv[n]*Qv[m]) - (sp.Rational(1, 2)*eta[m]*PQ if m == n else 0)
               for n in R] for m in R]
        return [[eta[m]*eta[n]*Vl[m][n] for n in R] for m in R]
    V, Vp = Vup(P, P), Vup(Pp, Pp)
    K = -sum(V[m][n]*Vp[r][t]*T[m, n, r, t] for m, n, r, t in itertools.product(R, R, R, R))
    ssum = sum(ps[i]**2 for i in range(1, Dv))
    nine = sum(sp.sympify(co).subs(D, Dv)*c*mono for _, c, co, mono in NINE).subs({p0: ps[0], s: ssum})
    return sp.expand(K - nine) == 0


for Dv in (4, 5, 6):
    print(f"  D = {Dv}: -V V' T^I (constant A_I, P = Q = ip, P' = Q' = -ip) == sum of the nine terms :",
          kernel_from_vertex(Dv))

# ---------------------------------------------------------------------------------------------
banner("(b) canonical split of each term by polynomial division in p0 (momentum space)")
psq = -p0**2 + s


def local_ops(num):
    """num * (-i/p^2) = polynomial + remainder (degree <= 1 in p0); polynomial -> {d0^2, lap} on delta."""
    q, r = sp.div(sp.Poly(sp.expand(num), p0), sp.Poly(psq, p0))
    assert sp.Poly(r, p0).degree() <= 1
    loc = sp.Poly(sp.expand(-I*q.as_expr()), p0, s)
    if loc.is_zero:
        return {'d0^2': sp.Integer(0), 'lap': sp.Integer(0)}
    assert set(loc.monoms()) <= {(2, 0), (0, 1)}, loc.monoms()
    return {'d0^2': sp.simplify(-loc.coeff_monomial(p0**2)), 'lap': sp.simplify(-loc.coeff_monomial(s))}


# inner delta (the local part as defined by B / KW07): only terms with inner d0 d0'
INNER = {'term 2': {'d0^2': -I*CA*Ac, 'lap': 0}, 'term 8': {'d0^2': 0, 'lap': -I*Bc},
         'term 9': {'d0^2': I*CC*Cc, 'lap': 0}}
HIDDEN_EXP = {'term 1': 0, 'term 2': -I*CA*Ac, 'term 3': I*Ac, 'term 4': I*Ac, 'term 5': -I*Bc,
              'term 6': -I*Bc, 'term 7': -I*Bc, 'term 8': 0, 'term 9': I*CC*Cc}
okb = True
hidden_mom = {}
for lab, c, co, mono in NINE:
    ops = local_ops(co*c*mono)
    inner = INNER.get(lab, {'d0^2': 0, 'lap': 0})
    hid = {kk: sp.simplify(ops[kk] - inner[kk]) for kk in ops}
    hidden_mom[lab] = hid['lap']
    good = sp.simplify(hid['d0^2']) == 0 and sp.simplify(hid['lap'] - HIDDEN_EXP[lab]) == 0
    okb = okb and good
    print(f"  {lab}: local = {ops}   hidden (local - inner) = {hid}   as expected: {good}")
print("  all nine terms as expected (hidden content is pure lap delta):", okb)

# ---------------------------------------------------------------------------------------------
banner("(c) the same, term by term, with a position-space delta engine")


class Kern:
    """sum g[(n,l)] d0^n lap^l G + sum dl[(n,l)] d0^n lap^l delta, constant coefficients; G = i Delta_cf."""

    def __init__(self, g=None, dl=None):
        self.g = dict(g or {})
        self.dl = dict(dl or {})

    def reduced(self):
        out = Kern({}, self.dl)
        todo = list(self.g.items())
        while todo:
            (n, l), c = todo.pop()
            if n >= 2:                                    # d0^n G = d0^(n-2) (lap G - i delta)
                todo.append(((n - 2, l + 1), c))
                out.dl[(n - 2, l)] = out.dl.get((n - 2, l), 0) - I*c
            else:
                out.g[(n, l)] = out.g.get((n, l), 0) + c
        return out

    def d0(self, sgn=1):                                  # sgn = -1: d0' (on G and on delta(x - x'))
        out = Kern()
        for (n, l), c in self.g.items():
            out.g[(n + 1, l)] = out.g.get((n + 1, l), 0) + sgn*c
        for (n, l), b in self.dl.items():
            out.dl[(n + 1, l)] = out.dl.get((n + 1, l), 0) + sgn*b
        return out.reduced()

    def lap(self, sgn=1):                                 # sgn = -1: d_i d'_i (summed) = -lap
        return Kern({(n, l + 1): sgn*c for (n, l), c in self.g.items()},
                    {(n, l + 1): sgn*b for (n, l), b in self.dl.items()})

    def scale(self, c):
        return Kern({kk: c*v for kk, v in self.g.items()}, {kk: c*v for kk, v in self.dl.items()})


G = Kern({(0, 0): 1})
# the nine terms (constant propagator constants pulled out); spatial pairs: outer and inner d_i combine into
# +lap (d_i ... d_i), and d'_i into -d_i on G.
terms_pos = {
    'term 1': G.lap(-1).lap(-1).scale(-Ac),                       # -A d_i d_i' d_j d_j' G
    'term 2': G.d0(-1).d0().d0(-1).d0().scale(CA*Ac),             # C_A A d0 d0' d0 d0' G
    'term 3': G.d0(-1).lap(1).d0(-1).scale(-Ac),                  # -A d_i d0' d_i d0' G = -A d0' lap d0' G
    'term 4': G.d0().lap(1).d0().scale(-Ac),                      # -A d0 d_i' d0 d_i' G = -A d0 lap d0 G
    'term 5': G.lap(-1).d0(-1).d0().scale(Bc),                    # B d0 d0' d_i d_i' G
    'term 6': G.d0().lap(-1).d0(-1).scale(Bc),                    # B d_i d0' d0 d_i' G = -B d0' lap d0 G
    'term 7': G.d0(-1).lap(-1).d0().scale(Bc),                    # B d0 d_i' d_i d0' G = -B d0 lap d0' G
    'term 8': G.d0(-1).d0().lap(-1).scale(Bc),                    # B d_i d_i' d0 d0' G
    'term 9': G.d0(-1).d0().d0(-1).d0().scale(-CC*Cc),            # -C_C C d0 d0' d0 d0' G
}
okc = True
for lab, kern in terms_pos.items():
    dl = {kk: sp.simplify(v) for kk, v in kern.dl.items() if sp.simplify(v) != 0}
    tot = {'d0^2': dl.get((2, 0), 0), 'lap': dl.get((0, 1), 0)}
    assert set(dl) <= {(2, 0), (0, 1)}, dl
    inner = INNER.get(lab, {'d0^2': 0, 'lap': 0})
    hid = sp.simplify(tot['lap'] - inner['lap'])
    good = sp.simplify(tot['d0^2'] - inner['d0^2']) == 0 and sp.simplify(hid - HIDDEN_EXP[lab]) == 0
    okc = okc and good
    print(f"  {lab}: delta part {tot}   hidden lap coefficient {hid}   agrees with (b): {good}")
print("  position-space engine agrees with the momentum-space split for all nine terms:", okc)

# ---------------------------------------------------------------------------------------------
banner("(d) totals with the coincidence limits (49)-(51), Laurent parts, T10 classification")
hid_tot = sp.factor(sp.simplify(sum(HIDDEN_EXP.values()).subs(SUB)))
hid_claim = I*k*((CA - 2)*Pc + 2/(D - 3)**2 + 3/(D - 2))
print("  hidden total (coefficient of lap delta, per kappa^2) =", hid_tot)
print("     == i k {(C_A - 2) Pc + 2/(D-3)^2 + 3/(D-2)} :", sp.simplify(hid_tot - hid_claim) == 0)
print("     of which terms 2, 8, 9 (the first T14 hand-off):",
      sp.factor(sp.simplify((HIDDEN_EXP['term 2'] + HIDDEN_EXP['term 9']).subs(SUB))),
      "; terms 3-7 (added here):",
      sp.factor(sp.simplify(sum(HIDDEN_EXP[t] for t in ('term 3', 'term 4', 'term 5', 'term 6', 'term 7')).subs(SUB))))


def laurent(x):
    ex = sp.sympify(x).subs(Pc, 2/eps - sp.pi**2*eps/6).subs(D, 4 + eps)
    ser = sp.expand(sp.series(sp.simplify(ex), eps, 0, 1).removeO())
    return (sp.simplify(ser.coeff(eps, -1)), sp.simplify(ser.coeff(eps, 0)))


print("  hidden total / (i k), Laurent (1/eps residue, finite):", laurent(hid_tot/(I*k)))
d0sq_tot = sp.simplify(sum(v['d0^2'] for v in INNER.values()).subs(SUB))
lap_tot = sp.simplify((sum(v['lap'] for v in INNER.values()) + sum(HIDDEN_EXP.values())).subs(SUB))
print("  complete delta content of the constant parts: d0^2 coefficient == i k X :",
      sp.simplify(d0sq_tot - I*k*X) == 0,
      "; lap coefficient == i k {X + 4/(D-2) - 2 Pc} :",
      sp.simplify(lap_tot - I*k*(X + 4/(D - 2) - 2*Pc)) == 0)
# T10 basis: -i M^2 = i kappa^2 (k/H^2) sum_j d_j S_j delta; d0^2 = -(a^2 Box + (D-2) H a d0 - lap):
# X d0^2 -> d2 = -X, d6 = -(D-2) X, d4 += X ; lap terms -> d4.
d_hidden = sp.simplify(hid_tot/(I*k))
print("  T10 classification: the hidden content is pure S4 = H^2 lap delta (c4 vertex), d4 share =",
      sp.factor(d_hidden), "; Laurent:", laurent(d_hidden))
d4_all = sp.simplify(X + 1/(D - 2) + d_hidden)
print("  d4 of the complete constant-part delta content (inner + hidden) =", sp.factor(d4_all),
      "; Laurent:", laurent(d4_all), "; d2 = -X, d6 = (D-2) d2 unchanged (row test holds)")

# ---------------------------------------------------------------------------------------------
banner("(e) canonical remainder of the constant parts; sum with T13's corrected 4-point shares")
rem_tot = 0
for lab, c, co, mono in NINE:
    q, r = sp.div(sp.Poly(sp.expand(co*c*mono), p0), sp.Poly(psq, p0))
    rr = sp.expand(r.as_expr())                       # remainder numerator: only s^2 (-> lap^2 i Delta_cf)
    assert sp.Poly(rr, p0).degree() <= 0
    rem_tot += sp.simplify(rr/s**2)
rem_tot = sp.factor(sp.simplify(rem_tot))
rem_claim = (CA - 3)*Ac + 4*Bc - CC*Cc
print("  remainder of the nine constant-part terms = kappa^2 R lap^2 i Delta_cf, R =", rem_tot,
      "== (C_A - 3) A_c + 4 B_c - C_C C_c :", sp.simplify(rem_tot - rem_claim) == 0)
Rk = sp.simplify(rem_tot.subs(SUB)/k)
print("  with (49)-(51): R / k =", sp.factor(Rk), " == -[(C_A - 3) Pc + 4/(D-2) + 2/(D-3)^2] :",
      sp.simplify(Rk + ((CA - 3)*Pc + 4/(D - 2) + 2/(D - 3)**2)) == 0, "; Laurent (residue, finite):", laurent(Rk),
      "-> the remainder is O(D-4) x lap^2 i Delta_cf")
# T10 shares (units k/H^2) of the complete constant-part delta content of the 3-point part
d3pt = {'d2': -X, 'd6': -(D - 2)*X, 'd4': X + 1/(D - 2) + d_hidden, 'd3': sp.Integer(0)}
# T13 corrected output (5), kinetic 4-point shares
d4pt = {'d2': D*(D - 1)/4*Pc - D*(D - 4)/(2*(D - 2)*(D - 3)), 'd3': -D*(D - 1)/4,
        'd4': -D*Pc + (D - 1)*(D - 4)/((D - 2)*(D - 3))}
d4pt['d6'] = (D - 2)*d4pt['d2']
tot_sh = {kk: laurent(d4pt[kk] + d3pt[kk]) for kk in ('d2', 'd6', 'd4', 'd3')}
print("  4-point (T13) + complete constant-part delta content of the 3-point part, Laurent:", tot_sh)
print("  no pole survives in d2, d6, d4, d3 :", all(v[0] == 0 for v in tot_sh.values()))
