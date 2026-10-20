"""variant_inputs.py -- diagnostic variants of the PRINTED inputs for derived.assemble() (T23).

Purpose
    The step check uses the printed inputs (printed_inputs.DEFAULT_INPUTS).  A few readings of the print
    are ambiguous; these variants show how the step values depend on them.  They are diagnostics of the
    paper's own bookkeeping, not corrections (the corrected inputs are in corrected_inputs.py).

    'printed'            the printed inputs; a^{D/2} -> a^2 as in (152)-(157); Tables enter with +kappa^2.
    'printed_eps3_0'     as 'printed' but with the (1/y)^(D-1) term of the Table XIX Total dropped
                         (Table V has no eps3 row, i.e. the paper effectively did this; T17-4 shows the
                         term is spurious).
    'printed_literal_a'  as 'printed' but with the printed powers a^{D/2}, a^{D/2-1} of (57), (67) kept
                         (they add finite ln a terms; T14-2 classifies the powers as a typo).
    'printed_sign103'    as 'printed' but with the literal overall sign -kappa^2 of (103) for the Tables
                         (T16-6: the tables correspond to +kappa^2).

Expected output: expected_output/variant_inputs.txt (listing).  Runtime < 1 s.
"""
import copy
import sympy as sp
from printed_inputs import DEFAULT_INPUTS


def _v(**changes):
    d = copy.deepcopy(DEFAULT_INPUTS)
    d.update(changes)
    return d


_tot_e3 = copy.deepcopy(DEFAULT_INPUTS['totals'])
_tot_e3['eps3'] = (sp.Integer(0), _tot_e3['eps3'][1])

VARIANTS = {
    'printed': _v(),
    'printed_eps3_0': _v(totals=_tot_e3),
    'printed_literal_a': _v(a_reading='literal'),
    'printed_sign103': _v(tables_sign=-1),
}

if __name__ == '__main__':
    for name, inp in VARIANTS.items():
        diff = [k for k in inp if inp[k] != DEFAULT_INPUTS[k]]
        print(f'{name:18s} differs from printed in: {diff}')
