"""check_symmetry.py -- x <-> x' symmetry of the local kernels (T23): a test that is independent of the
localization identities and shows which H^3 a d0 terms are required.

Purpose
    -iM^2(x;x') is symmetric under x <-> x'.  A local kernel O_x delta^D(x-x'), O = sum c(eta) d0^m Lap^j, is
    symmetric iff O equals its flat-measure formal adjoint O^+ (int f O g = int g O^+ f).  We test:
    (1) every derived row of Tables III-V (ten operators, with the H^3 a d0 column) and the derived totals;
    (2) the printed rows and printed totals of Tables III-V (no H^3 a d0 column);
    (3) the printed (57) and (67) (a^{D/2} -> a^2): pole parts, and the finite constants at D = 4;
    (4) the printed counterterm vertices (132)-(134), (136), and the literal second variation of the
        Lagrangian Delta L2 of (131), i c2 kappa^2 H^2 d^mu d_mu delta (computed here);
    (5) sequential pass: the rows and totals from the corrected Totals (T17), and the non-log local shares
        of the corrected inputs (T13 4-point, T16-14 addition, T15 log part); the ln(aa') parts are
        ln(aa') S delta with S = d^mu d_mu or Lap, symmetric because ln(aa') and S are.
    Basic facts used in the interpretation: H^2 a^2 Box alone is not symmetric; H^2 a^2 Box + (D-2) H^3 a d0
    = H^2 d^mu d_mu is.
Method: operators act on a generic g(t, x) (one spatial coordinate suffices: only Lap appears, and the
    friction term carries D as a parameter), a = -1/(H t).  The coefficients c(t) of every derivative
    d_t^m d_x^{2j} g are extracted and O^+ g = sum (-d_t)^m [c d_x^{2j} g] is compared with O g.
Expected result: see expected_output/check_symmetry.txt.  Derived rows and totals: True.  Printed rows
    that contain H^2 a^2 Box or H a d0 Box without the H^3 a d0 entry: False.  Corrected rows, totals and
    shares: True.   Runtime: about 30 s.
"""
import sympy as sp
from printed_inputs import D, EQ57, EQ67
import printed_targets as PT
from derived import assemble, CORRECTED_INPUTS
import corrected_inputs as CI

H = sp.Symbol('H', positive=True)
t = sp.Symbol('t', negative=True)
x = sp.Symbol('x', real=True)
a = -1/(H*t)
g = sp.Function('g')(t, x)
lap = lambda f: sp.diff(f, x, 2)
box = lambda f: -sp.diff(f, t, 2)/a**2 - (D - 2)*H/a*sp.diff(f, t) + lap(f)/a**2
S = {
    'B2': lambda f: a**2*box(box(f)), 'HB': lambda f: H**2*a**2*box(f), 'H4': lambda f: H**4*a**2*f,
    'L': lambda f: H**2*lap(f), 'dB': lambda f: H*a*sp.diff(box(f), t), 'H3d': lambda f: H**3*a*sp.diff(f, t),
    'LB': lambda f: lap(box(f)), 'Ld': lambda f: H/a*sp.diff(lap(f), t),
}

def clean(e):
    return sp.expand(sp.powsimp(sp.expand(e), force=True))

def is_symmetric(coeffs, Dval=None):
    """coeffs: {structure: coefficient}.  True iff the local kernel sum c_k S_k delta is x<->x' symmetric."""
    Og = 0
    for k, c in coeffs.items():
        term = c*S[k](g)
        Og += term
    if Dval is not None:
        Og = Og.subs(D, Dval)
    Og = clean(Og)
    if Og == 0:
        return True
    adj, rest = 0, Og
    for dv in Og.atoms(sp.Derivative):
        c = rest.coeff(dv)
        rest = clean(rest - c*dv)
        counts = dict(dv.variable_count)
        m, nx = counts.get(t, 0), counts.get(x, 0)
        inner = sp.diff(g, x, nx) if nx else g
        adj += (-1)**(m + nx)*sp.diff(c*inner, t, m) if m else (-1)**nx*c*inner
    c0 = sp.simplify(rest/g)
    adj += c0*g
    return sp.simplify(clean(adj - Og)) == 0

if __name__ == '__main__':
    R = assemble()
    print('== (1) derived rows (printed inputs, ten operators) and derived totals ==')
    for X, r in R['rows'].items():
        if r:
            print(f'  {X:7s} symmetric: {is_symmetric(r)}')
    tot = dict(R['totals'])
    print('  derived totals (all eight columns) symmetric:', is_symmetric(tot))
    print('  derived totals without the H^3 a d0 column symmetric:', is_symmetric({k: v for k, v in tot.items() if k != 'H3d'}))

    print('== (2) printed rows and totals of Tables III-V (no H^3 a d0 column) ==')
    rowsP = {}
    for k, rows in PT.TABLES.items():
        for X, v in rows.items():
            rowsP.setdefault(X, {})[k] = v
    for X, r in rowsP.items():
        print(f'  printed {X:7s} row symmetric: {is_symmetric(r)}')
    print('  printed totals symmetric:', is_symmetric(dict(PT.TABLE_TOTALS)))
    fix = dict(rowsP['alpha']); fix['H3d'] = R['rows']['alpha']['H3d']
    print('  printed alpha row + derived H^3 a d0 entry symmetric:', is_symmetric(fix))
    fix = dict(rowsP['gamma2']); fix['H3d'] = R['rows_folded']['gamma2']['H3d']
    print('  printed gamma2 row + derived (folded) H^3 a d0 entry 2-D symmetric:', is_symmetric(fix))
    print('  printed (151) local part symmetric:', is_symmetric(dict(PT.EQ151_LOCAL)))

    print('== (3) printed (57), (67) with a^{D/2} -> a^2 ==')
    for name, eq in (('(57)', EQ57), ('(67)', EQ67)):
        pole = {k: v[0] for k, v in eq.items()}
        const = {k: v[1] for k, v in eq.items() if v[1] != 0}
        print(f'  {name} pole part symmetric: {is_symmetric(pole)} ; finite constants {const} symmetric at D=4: {is_symmetric(const, 4)}')
    pole_sum = {}
    for eq in (EQ57, EQ67):
        for k, v in eq.items():
            pole_sum[k] = pole_sum.get(k, 0) + v[0]
    print('  (57)+(67) pole part symmetric:', is_symmetric(pole_sum))

    print('== (4) counterterm vertices ==')
    print('  (132) a^2 Box^2 + (D-2) H^2 a^2 Box + 2(D-2) H a d0 Box :', is_symmetric({'B2': 1, 'HB': D - 2, 'dB': 2*(D - 2)}))
    print('  (133) H^2 a^2 Box                                       :', is_symmetric({'HB': 1}))
    print('  (134) H^4 a^2 ; (136) H^2 Lap                           :', is_symmetric({'H4': 1}), is_symmetric({'L': 1}))
    EL = clean(H**2*(-sp.diff(g, t, 2) + lap(g)))       # Euler-Lagrange operator of Delta L2 (flat eta, rescaled phi)
    cHB, cH3 = sp.symbols('cHB cH3')
    eqs = clean(EL - (cHB*S['HB'](g) + cH3*S['H3d'](g)))
    sol = sp.solve([eqs.coeff(sp.diff(g, t, 2)), eqs.coeff(sp.diff(g, t)), eqs.coeff(sp.diff(g, x, 2))], [cHB, cH3], dict=True)
    print('  literal vertex of Delta L2 of (131): H^2 d^mu d_mu = cHB H^2 a^2 Box + cH3 H^3 a d0 with', sol,
          '; symmetric:', is_symmetric({'HB': 1, 'H3d': D - 2}))

    print('== (5) sequential pass: corrected inputs ==')
    Rc = assemble(CORRECTED_INPUTS)
    for X, r in Rc['rows'].items():
        if r:
            print(f'  corrected {X:7s} row symmetric: {is_symmetric(r)}')
    print('  corrected totals symmetric:', is_symmetric(dict(Rc['totals'])))
    for name, sh in CI.SHARES.items():
        nl = {k: v for k, v in sh['nonlog'].items()}
        lnp = {k: v for k, v in sh['ln'].items()}
        # Pc enters only as a D-dependent constant: replace it by a symbol for the test
        Pcs = sp.Symbol('Pcs')
        nl = {k: sp.sympify(v).subs(sp.pi*sp.cot(sp.pi*D/2), Pcs) for k, v in nl.items()}
        print(f'  {name:9s} non-log share symmetric: {is_symmetric(nl)} ; ln(aa\') operator symmetric: {is_symmetric(lnp) if lnp else "none"}')
