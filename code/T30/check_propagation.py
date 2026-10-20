"""check_propagation.py -- T30: exercise derived.assemble() with modified inputs.

Purpose
    Show that the targets can be recomputed from an inputs dictionary:
      (i)  default inputs (printed (12), (20)): Tables IV-VII as derived;
      (ii) a_init = a(eta_i) changed from 1 to 2 (a different initial time): only subleading terms and the
           constants that come from the lower limit change; the identity route still agrees with the
           generating-function route;
      (iii) box_friction c changed from 2 to 3 (a hypothetical misprint of (12)): (45)-(46) no longer have the
           printed form, (47) changes, and the identity route departs from the direct route -- i.e. the
           tables depend on (12) only through the consistency of (45)-(47).
Expected result
    (i) agreement; (ii) agreement of the two routes, shifted constants; (iii) printed form of (45)-(46) lost.
Runtime: ~3 s.
"""
import sympy as sp
import skint
import derived

if __name__ == '__main__':
    for label, inp in [('default', {}), ('a_init = 2', {'a_init': sp.Integer(2)}),
                       ('box_friction = 3', {'box_friction': sp.Integer(3)})]:
        r = derived.assemble(dict(inp, order=2))
        print(f'=== {label}')
        print('   (45),(46) constants:', r['identities'])
        print('   (47) coefficients  :', r['C47'])
        for K in (2, 3):
            for f in ('1/x', 'lnx/x', 'lnx'):
                g = skint.truncate(r['tables_gen'][K][f], 1)
                line = f'   K={K} {f:6s}: {g}'
                if f in r['tables_id'][K]:
                    line += f'   [identity - direct: {sp.simplify(skint.truncate(r["tables_id"][K][f], 1) - g)}]'
                print(line)
