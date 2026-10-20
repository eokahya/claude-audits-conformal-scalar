"""corrected_inputs.py -- T30 (sequential pass): the inputs of T30 after the corrections ledger.

Purpose
    Record which T30 inputs are touched by earlier ledger entries and what the corrected values are.
    The key integrals themselves (C (12), (13), (15)-(16), (20), (23), (54)) are unaffected; the
    ledger changes only the factors that multiply them in (55) and the tables they are applied to.

Entries (ledger item -> effect on T30)
    T29-1  : C (27) left-hand operator wrong, right-hand side -a^-2 int deta' u0 int d^3x' M~^2_1 confirmed.
             (55) is built from the right-hand side only -> unchanged.  The conversion source -> u~1 uses the
             corrected rules of T29 (3) (owner T32), not (28)-(33).
    T29-4  : -iM~^2_{+-} = -[nonlocal part of -iM~^2_{++}]_{y -> y+-}, no delta terms.  This is the sign
             reversal built into f(y++/4) - f(y+-/4) in (49), (50), (55).  Confirmed, not counted again.
    T29-5  : y_{pm pm}(x;x) -> (x;x').  Not counted again.
    T04-1, T11-5, T08-1, T12 : C Table I' = 0; its multiplier would be -4 kappa~^2, i.e. nu_I = -1/36 at D=4
             (printed headers imply +1/144).  Moot.
    T18-1, T28-5 : Table III weight kappa~~^2 = kappa kappa~ -> nu_III = 1/12 (C v3 / Erratum item 3). Confirmed.
    T15-4, T19-4, T24, T26 : the corrected Tables II', III' carry no ln(aa') entries, so the weights a'^K ln a'
             (not covered by Tables IV-VII) are never needed.
    T24, T26 : corrected nonlocal tables used for the hand-off computation (check_corrected_sources.py).
Runtime: import only.
"""
import sympy as sp

R = sp.Rational

NU = {'I': R(-1, 36), 'II': R(1), 'III': R(1, 12)}      # kappa^2-unit weights at D=4 (Table I' = 0 anyway)
NU_PRINTED_IMPLICIT = {'I': R(1, 144), 'II': R(1), 'III': R(1, 12)}

SK_RULE = 'M~^2_{+-} = -[nonlocal M~^2_{++}](y -> y+-), no delta terms (T29-4)'
RHS_27 = '-a^-2 int deta\' u0(eta\',k) int d^3x\' M~^2_1 e^{ik.(x\'-x)} (confirmed, T29-1)'

# corrected nonlocal tables (units kappa^2 H^4/(4pi)^4 for VI', kappa kappa~ H^4/(4pi)^4 for X'),
# rows: (kind, N, {f: coeff}); kind 'p3' = (aa')^3 (Box/H^2)^N H^4, 'p2s' = (aa')^2(a^2+a'^2)(Box/H^2)^N H^4,
# f: 'L' = ln x/x, 'W' = 1/x, 'W2' = 1/x^2.  nabla^2 rows omitted (they vanish under (54)).
TABLE_VI_CANONICAL = [('p3', 3, {'L': R(-5, 4)}), ('p3', 2, {'L': 8, 'W': R(-5, 4)}),
                      ('p3', 1, {'L': -17, 'W': R(11, 2)}), ('p3', 0, {'L': 12, 'W': -6}),
                      ('p2s', 3, {'L': R(5, 8)}), ('p2s', 2, {'L': R(-5, 2), 'W': R(5, 8)}),
                      ('p2s', 1, {'L': R(5, 2), 'W': R(-5, 4)})]                      # T24 (4)
TABLE_X_CANONICAL = [('p3', 3, {'L': 2}), ('p3', 2, {'L': 4, 'W': 2}),
                     ('p3', 1, {'L': -40, 'W': 8}), ('p3', 0, {'L': 48, 'W': -24})]   # T26 (2)
