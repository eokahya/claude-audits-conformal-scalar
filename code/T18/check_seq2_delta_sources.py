"""check_seq2_delta_sources.py -- T18 (sequential pass, resumed): complete enumeration of the delta-function sources
of the twelve terms of the cross part (B.104'), in the kink convention of B (60).

Purpose
    The first sequential pass listed only (i) the inner deltas of B's local part (d_0 d_0 on one graviton line,
    terms 2, 5, 6) and (ii) the 'hidden' deltas where the outer time derivative of the kinetic vertex meets the inner
    time derivative on i Delta_cf (terms 3-6).  This script enumerates EVERY delta source of every term, including
    (iii) the outer time derivative meeting a single inner time derivative on the graviton line (terms 7, 8: outer
    d_0 with d'_0 d'_i i Delta_B, and the mirror), and classifies each delta by its origin.
Equations checked
    B (104) (as derived, (B.104') of the chapter), with the twelve terms' derivative placements; B (106)-(108);
    the hidden-delta hand-off of the chapter.
Method
    Time-only kink calculus with sympy.  A kink sits at |eta - eta'| = 0 in every propagator (B (31): y depends on
    eta - eta' only through (|eta-eta'| - i delta)^2).  The two lines get SEPARATE kink functions so that every delta
    can be traced to its origin:  scalar line  s = S_lab(AbsS(t - tp))  (flat: no other t, t' dependence);
    graviton line  g = G_lab(AbsG(t - tp), t, tp)  (a, a' dependence kept general).  AbsX' = SgnX, SgnX' = 2 DeltaX,
    DeltaX' = DeltaX1.  Spatial derivatives never produce deltas; they only label the functions (inner spatial
    derivative -> S label, spatial part of Z -> G label) and the outer spatial derivative acts after the fact.
    For each term the time part  Dout[ Din(s) * DZ(g) ]  is expanded; on the support of a delta, SgnX^2 -> 1,
    SgnX(0) -> 0, AbsX(0) -> 0, t' -> t.  Classes:
        S   : one scalar-line kink delta, times the graviton line at coincidence (survives: the 'hidden' delta);
        G   : one graviton-line kink delta, times the scalar line (S value or derivative) at coincidence;
        SG  : a product of the two kink deltas (delta^D(0) delta^D);
        d'  : a derivative of a delta (outer derivative acting on an inner delta).
    Dimensional regularization: i Delta_cf is a pure D-dependent power of Delta x^2, so it and all its derivatives
    vanish at coincidence, and delta^D(0) = 0.  Hence classes G, SG and the d'-terms (which all carry a scalar-line
    factor at coincidence or a delta(0)) vanish, and only class S survives.
Expected result
    S only in terms 3, 4, 5, 6;  G in terms 2, 5, 6 (inner) and 7, 8 (outer-inner pair on i Delta_B);  SG and d' only
    in terms 5, 6;  no delta at all in terms 1, 9, 10, 11, 12.  Normalization of class S: 2 S'(0) delta(t - t') is the
    kink of the flat propagator, = -i delta^D (check_seq_hidden_delta.py (a)), so class S = -i [Z i Delta_I](x;x) delta^D.
Runtime
    About 5 s.
"""
import sympy as sp

t, tp = sp.symbols('t tp', real=True)


# ------------------------------------------------------------------ kink functions with separate origins
def make_kink(tag):
    """Return (Abs, Sgn, Delta, Delta1) function classes for one line; derivative chain Abs' = Sgn, Sgn' = 2 Delta."""
    class Delta1(sp.Function):
        nargs = 1
        def fdiff(self, argindex=1):
            return sp.Function('Delta2' + tag)(self.args[0])

    class Delta(sp.Function):
        nargs = 1
        def fdiff(self, argindex=1):
            return Delta1(self.args[0])

    class Sgn(sp.Function):
        nargs = 1
        def fdiff(self, argindex=1):
            return 2 * Delta(self.args[0])

    class Abs_(sp.Function):
        nargs = 1
        def fdiff(self, argindex=1):
            return Sgn(self.args[0])

    Delta1.__name__ = 'Delta1' + tag
    Delta.__name__ = 'Delta' + tag
    Sgn.__name__ = 'Sgn' + tag
    Abs_.__name__ = 'Abs' + tag
    return Abs_, Sgn, Delta, Delta1


AbsS, SgnS, DelS, DelS1 = make_kink('S')
AbsG, SgnG, DelG, DelG1 = make_kink('G')
X = t - tp


def scalar(lab):
    return sp.Function('S_' + lab)(AbsS(X))


def graviton(lab):
    return sp.Function('G_' + lab)(AbsG(X), t, tp)


def D(expr, comps):
    """apply time derivatives; comps is a list of 't' / 'tp' (spatial derivatives are labels only)."""
    for c in comps:
        expr = sp.diff(expr, t if c == 't' else tp)
    return expr


# ------------------------------------------------------------------ the twelve terms of (B.104')
# Each sub-term: ordering, outer derivative (point, kind), inner derivative on i Delta_cf (kind), Z on i Delta_I.
# Kinetic vertex point: x (t) for K3, x' (tp) for 3K.  Conformal vertex point: the other one.
# kind '0' = time derivative, 'i'/'j' = spatial.  Z is a pair of kinds at the conformal point.
TERMS = [
    # (term, ordering, outer, inner, Z, graviton propagator)
    (1, '3K', 'i', 'i', ('i', 'i'), 'A'), (1, 'K3', 'i', 'i', ('i', 'i'), 'A'),
    (2, '3K', 'i', 'i', ('0', '0'), 'A'), (2, 'K3', 'i', 'i', ('0', '0'), 'A'),
    (3, 'K3', '0', '0', ('i', 'i'), 'A,C'),
    (4, '3K', '0', '0', ('i', 'i'), 'A,C'),
    (5, 'K3', '0', '0', ('0', '0'), 'A-C'),
    (6, '3K', '0', '0', ('0', '0'), 'A-C'),
    (7, 'K3', '0', 'i', ('i', '0'), 'B'),
    (8, '3K', '0', 'i', ('i', '0'), 'B'),
    (9, 'K3', 'i', '0', ('i', '0'), 'B'),
    (10, '3K', 'i', '0', ('i', '0'), 'B'),
    (11, 'K3', 'i', 'j', ('i', 'j'), 'A'),
    (12, '3K', 'i', 'j', ('i', 'j'), 'A'),
]


def build(term):
    n, order, outer, inner, Z, prop = term
    pK, pC = ('t', 'tp') if order == 'K3' else ('tp', 't')
    s = scalar(inner if inner != '0' else 'none')
    zlab = ''.join(z for z in Z if z != '0') or 'none'
    g = graviton(zlab)
    s_in = D(s, [pK] if inner == '0' else [])
    g_Z = D(g, [pC for z in Z if z == '0'])
    prod = s_in * g_Z
    expr = D(prod, [pK]) if outer == '0' else prod        # outer spatial derivative: no kinks, applied afterwards
    return sp.expand(expr)


def support(expr):
    """evaluate a delta coefficient on the support t' = t (SgnX^2 -> 1 first, then SgnX(0) = AbsX(0) = 0)."""
    expr = expr.replace(lambda e: e.is_Pow and e.base.func in (SgnS, SgnG) and e.exp == 2, lambda e: sp.Integer(1))
    expr = expr.subs(tp, t)
    expr = expr.replace(lambda e: e.func in (SgnS, SgnG), lambda e: sp.Integer(0) if e.args[0] == 0 else e)
    expr = expr.replace(lambda e: e.func in (AbsS, AbsG), lambda e: sp.Integer(0) if e.args[0] == 0 else e)
    return sp.simplify(expr)


def classify(expr):
    """split an expanded expression into its delta classes."""
    dS, dG, dS1, dG1 = sp.symbols('dS dG dS1 dG1')
    e = expr.replace(lambda q: q.func == DelS, lambda q: dS).replace(lambda q: q.func == DelG, lambda q: dG)
    e = e.replace(lambda q: q.func == DelS1, lambda q: dS1).replace(lambda q: q.func == DelG1, lambda q: dG1)
    e = sp.expand(e)
    poly = sp.Poly(e, dS, dG, dS1, dG1)
    out = {'S': 0, 'G': 0, 'SG': 0, "d'": 0}
    for mon, coeff in poly.terms():
        a, b, c, d = mon
        if (a, b, c, d) == (0, 0, 0, 0):
            continue                                          # pointwise part: no delta
        if c or d:
            out["d'"] += coeff * dS**a * dG**b * dS1**c * dG1**d
        elif a == 1 and b == 0:
            out['S'] += coeff
        elif a == 0 and b == 1:
            out['G'] += coeff
        else:
            out['SG'] += coeff * dS**a * dG**b
    out['S'] = support(out['S']) if out['S'] != 0 else 0
    out['G'] = support(out['G']) if out['G'] != 0 else 0
    return out


def scalar_factor_only(expr):
    """True if every monomial of a class-G coefficient carries a scalar-line function S_lab evaluated at 0 (value or
    derivative), i.e. the scalar line at coincidence, and no scalar kink strength."""
    if expr == 0:
        return True
    for mon in sp.Add.make_args(sp.expand(expr)):
        has_S = any(str(f).startswith('S_') or ('S_' in str(f)) for f in mon.atoms(sp.Function, sp.Subs, sp.Derivative))
        if not has_S:
            return False
    return True


def main():
    print('== T18 (sequential pass, resumed): delta-function sources of the twelve terms of (B.104\') ==')
    print('kink convention of B (60); spatial derivatives are labels; outer spatial derivatives act after the fact\n')
    found = {}
    for term in TERMS:
        n, order, outer, inner, Z, prop = term
        cl = classify(build(term))
        tags = [k for k in ('S', 'G', 'SG', "d'") if cl[k] != 0]
        found.setdefault(n, set()).update(tags)
        zs = ''.join('d0' if z == '0' else 'd' + z for z in Z)
        print('term %2d (%s): outer d_%s, inner d_%s on iDcf, Z = %s on iDelta_%s -> delta classes: %s'
              % (n, order, outer, inner, zs, prop, tags if tags else 'none'))
        if cl['S'] != 0:
            print('        S : %s' % cl['S'])
        if cl['G'] != 0:
            print('        G : %s   [scalar line at coincidence: %s]' % (cl['G'], scalar_factor_only(cl['G'])))
        if cl['SG'] != 0:
            print('        SG: %s' % cl['SG'])
        if cl["d'"] != 0:
            print("        d': %s" % sp.factor(cl["d'"]))
    print()
    expS = {3, 4, 5, 6}
    expG = {2, 5, 6, 7, 8}
    expSG = {5, 6}
    gotS = {n for n, s in found.items() if 'S' in s}
    gotG = {n for n, s in found.items() if 'G' in s}
    gotSG = {n for n, s in found.items() if 'SG' in s or "d'" in s}
    none = sorted(n for n, s in found.items() if not s)
    print('class S  (scalar-line kink x graviton line at coincidence; survives):', sorted(gotS), ' expected', sorted(expS))
    print('class G  (graviton-line kink x scalar line at coincidence; 0 in dim reg):', sorted(gotG), ' expected', sorted(expG))
    print("classes SG, d' (delta(0), or outer derivative of the inner delta; 0 in dim reg):", sorted(gotSG),
          ' expected', sorted(expSG))
    print('terms without any delta:', none, ' expected [1, 9, 10, 11, 12]')
    ok = (gotS == expS and gotG == expG and gotSG == expSG and none == [1, 9, 10, 11, 12])
    # the class-S coefficient of term 4 (3K: outer d'_0, inner d'_0, Z = nabla^2) is 2 S'(0) G(x;x):
    pick = lambda num: next(tm for tm in TERMS if tm[0] == num)
    xi = sp.Symbol('xi')
    Sp0 = sp.Subs(sp.Derivative(sp.Function('S_none')(xi), xi), xi, 0)           # scalar kink strength S'(0)
    cl4 = classify(build(pick(4)))
    want4 = 2 * Sp0 * sp.Function('G_ii')(0, t, t)
    ok4 = sp.simplify(cl4['S'] - want4) == 0 and cl4['G'] == 0
    print('\nterm 4, class S coefficient:', cl4['S'], ' [= 2 S\'(0) G_ii(0,t,t): %s]' % ok4)
    print('  = 2 S\'(0) x [graviton factor at coincidence]; with 2 S\'(0) delta(t-t\') = -i delta^D (flat kink, '
          'check_seq_hidden_delta (a)) this is -i [nabla^2 i Delta_I](x;x) delta^D, the hidden delta of the chapter.')
    # the class-G coefficient of term 7 multiplies S_i(0): the spatial gradient of i Delta_cf at coincidence
    cl7 = classify(build(pick(7)))
    Gp0 = sp.Subs(sp.Derivative(sp.Function('G_i')(xi, t, t), xi), xi, 0)        # graviton kink strength
    want7 = -2 * sp.Function('S_i')(0) * Gp0
    ok7 = sp.simplify(cl7['G'] - want7) == 0 and cl7['S'] == 0
    print('term 7, class G coefficient:', cl7['G'], ' [= -2 S_i(0) G_i\'(0): %s]' % ok7)
    print('  multiplies S_i(0) = [d_i i Delta_cf] at coincidence (odd in Delta x, pure D-dependent power): 0 in dim reg.')
    ok = ok and ok4 and ok7
    print('\nconsequence: every graviton-line delta (inner, terms 2, 5, 6; outer-inner, terms 7, 8) multiplies the scalar')
    print('line or its derivatives at coincidence and vanishes in dimensional regularization, so B (108) = 0 holds')
    print('independently of the A-C cancellation of (106)-(107); the only surviving deltas are the class-S (hidden)')
    print('deltas of terms 3-6, which belong to the normal and log parts.')
    print('\nall checks passed:', ok)


if __name__ == '__main__':
    main()
