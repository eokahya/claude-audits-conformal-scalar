"""tables.py -- T30: Tables IV-VII of Paper C, derived versus printed.

Purpose
    For K = 1, 2, 3, 4 and f = 1/x, ln x/x, ln x, ln^2 x compare
      (A) the generating-function route (skint.S; no use of (45)-(46)),
      (B) the identity route: S_K[1/x] = Dop S_K[ln x],  S_K[ln x/x] = Dop(S_K[ln^2 x]/2 - S_K[ln x]) + 3 S_K[ln x]
          with the constants of (45)-(46) and Dop = Box/H^2|_{k=0} derived from (12) (derived.assemble),
      (C) the copied, previously verified KW08 engine (engine_kw08.W for ln x, ln^2 x; (45)-(46) for the rest),
    with each other, and with the printed entries truncated at the printed order (Tables IV-VI through
    O(1/a), Table VII through O(a^0)).  Also
      - the printed remainder O(.) versus the true first omitted term;
      - Tables VI, VII versus KW08 Tables 2, 3 (as retyped in the prior audit);
      - internal consistency of the PRINTED rows: Dop(printed ln x row) vs printed 1/x row, and
        Dop(printed ln^2 x row/2 - printed ln x row) + 3 printed ln x row vs printed ln x/x row.
Expected result
    all route differences 0; 'printed - derived = 0' for all 16 entries; Tables VI-VII identical to KW08;
    remainder mismatches (a log missing in the O-symbol) for Table IV ln^2 x, all of Table V, Table VII ln x/x.
Runtime: ~3 s.
"""
import sympy as sp
import skint
from skint import a, La
import derived
import printed_inputs as P
import engine_kw08 as E

FUNCS = derived.FUNCS
ORDER = 5


def kw08_route(K, f):
    if f == 'lnx':
        return E.W(K, 'ln', order=ORDER)
    if f == 'ln2x':
        return E.W(K, 'ln2', order=ORDER)
    if f == '1/x':
        return E.Dop(E.W(K, 'ln', order=ORDER))
    return sp.expand(E.Dop(E.W(K, 'ln2', order=ORDER)/2 - E.W(K, 'ln', order=ORDER)) + 3*E.W(K, 'ln', order=ORDER))


def remainder_symbol(t):
    """O-class of the leading omitted term: 'ln^m a/a^n'."""
    t = sp.expand(t)
    terms = sp.Add.make_args(t)
    n = -max(skint.apower(x) for x in terms)
    m = max(sp.degree(x, La) if x.has(La) else 0 for x in terms)
    lg = '' if m == 0 else ('ln a' if m == 1 else f'ln^{m} a')
    den = 'a' if n == 1 else f'a^{n}'
    return (lg + '/' + den) if lg else ('1/' + den)


def canon_rem(sym):
    return sym.replace('ln(a)', 'ln a').replace('^2', '^2')


if __name__ == '__main__':
    res = derived.assemble({'order': ORDER})
    gen, idr = res['tables_gen'], res['tables_id']
    nbad = 0
    for K in (1, 2, 3, 4):
        print(f'=== K = {K}  [{P.TABLE_SRC[K]}], printed through a^-{P.KEEP[K]}')
        for f in FUNCS:
            g = gen[K][f]
            kw = skint.truncate(kw08_route(K, f), ORDER)
            dAC = sp.simplify(g - kw)
            dAB = sp.simplify(g - idr[K][f]) if f in idr[K] else 'n/a'
            mine = skint.truncate(g, P.KEEP[K])
            pval, prem = P.PRINTED_TABLES[K][f]
            diff = sp.simplify(sp.expand(pval) - mine)
            nbad += diff != 0
            lead = skint.leading_dropped(g, P.KEEP[K])
            rs = remainder_symbol(lead)
            ok_rem = (rs == prem.replace('ln a', 'ln a'))
            print(f'  {f:6s}: derived      = {mine}')
            print(f'          printed - derived = {diff}    [A-B: {dAB}, A-C(KW08 engine): {dAC}]')
            print(f'          first omitted term = {lead}  -> O({rs});  printed O({prem})  '
                  f'{"OK" if ok_rem else "MISMATCH (printed remainder too small)"}')
    print(f'\nentries with printed - derived != 0: {nbad}')

    print('\n=== Tables VI, VII versus KW08 Tables 2, 3 (printed entries, prior audit retyping)')
    for K in (3, 4):
        for f in FUNCS:
            print(f'  K={K} {f:6s}: Paper C - KW08 = {sp.simplify(P.PRINTED_TABLES[K][f][0] - P.KW08_TABLES[K][f])}')

    print('\n=== internal consistency of the printed rows through (45)-(47) (Dop from (12))')
    Dop = derived.make_Dop(2)
    for K in (1, 2, 3, 4):
        pl, pl2 = P.PRINTED_TABLES[K]['lnx'][0], P.PRINTED_TABLES[K]['ln2x'][0]
        p1x, plx = P.PRINTED_TABLES[K]['1/x'][0], P.PRINTED_TABLES[K]['lnx/x'][0]
        c1 = skint.truncate(Dop(pl), P.KEEP[K]) - p1x
        c2 = skint.truncate(Dop(pl2/2 - pl) + 3*pl, P.KEEP[K]) - plx
        print(f'  K={K}: Dop(lnx row) - (1/x row) = {sp.simplify(c1)};   '
              f'Dop(ln2x/2 - lnx) + 3 lnx - (lnx/x row) = {sp.simplify(c2)}')
