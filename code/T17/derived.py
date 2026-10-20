"""derived.py -- recompute every T17 target (the Totals of Paper B Tables XI-XX) from an inputs dictionary.

Purpose
    assemble(inputs) evaluates the ten kinetic coefficient functions f_X with the exact power-series engine
    (engine.py), in general D, and returns for each X
      c_D   : coefficient of (1/y)^D         (exact in D; unit U = H^{2D-4} pi^{-D} Gamma(D/2-1)^2)
      c_Dm1 : coefficient of (1/y)^{D-1}     (exact in D; unit U)
      c_Dm2 : coefficient of (1/y)^{D-2}     (exact in D; unit U)
      pole  : the 1/(D-4) residue of the 1/y slot (must vanish)
      fin   : finite D=4 coefficient of 1/y    (unit H^4/pi^4)
      log   : finite D=4 coefficient of ln(y)/y (unit H^4/pi^4)
      extra : any other slot more singular than 1/y at D=4 (should be empty)
    The 1/y slot at D=4 receives  a(D) y^{3-D}  (half x half, unit U) and  b(D) y^{1-D/2}  (half x
    integer part, unit U*G1/g, G1/g = Gamma(D+1)/(Gamma(D/2+1)Gamma(D/2-1)4^{D/2})).  It is expanded at
    D = 4 + eps with pi cot(pi D/2) = 2/eps - pi^2 eps/6 + O(eps^3).

Inputs (dictionary)
    'source': 'printed' (default; the first-draft evaluation of the printed rows) or 'derived' (the
              corrected rows of T16, corrected_rows.py; header -C_C, ledger T16-7..T16-12).
    For 'printed': C_A, C_C (sympy expressions in D), s_C (+1 header sign, -1 sign of (62)), variant
              (reading switches), optionally 'rows' (replacement rows), or 'groups' (a dict of printed_groups
              keyword arguments: alpha_factor, XIX_C, XIX_glyph, gamma1_B, eps2_yBFprime) to evaluate the
              typo-corrected printed rows with header -C_C.
    CORRECTED_INPUTS = {'source': 'derived'}  (sequential pass: our corrected rows).
    PRINTED_INPUTS   = printed_inputs.DEFAULT_INPUTS (printed rows, header sign).

Equations: Paper B Tables XI-XX (rows, headers), (32), (46)-(48), (62), (63); T16 derived rows.
Expected result: see expected_output/derived.txt.   Runtime: about 30 s.
"""
import sympy as sp
from engine import Fn, K, toK, to_expr, F_fn, prop, evaluate, D, P, y, contains_derivative_of_integral
import printed_inputs as pi_

eps = sp.Symbol("epsilon")
Ly = sp.Symbol("L")   # ln y
G1_over_g = sp.gamma(D + 1) / (sp.gamma(D / 2 + 1) * sp.gamma(D / 2 - 1) * 4 ** (D / 2))


def eval_row(expr, which, rowset, Fs, scal):
    if expr == 0:
        return Fn()
    if contains_derivative_of_integral(expr):
        raise RuntimeError("derivative acting on an integral: integration constants would matter")
    Xs = prop(which)
    return evaluate(expr, Xs, Fs, scal)


def f_series(op, inputs, rowset=None):
    """Return the Fn of f_op, and the three pieces (C_A fA, fB, s_C C_C fC)."""
    rowset = rowset or inputs.get("rows") or pi_.rows(inputs.get("variant"))
    r = rowset[op]
    CA = toK(inputs["C_A"])
    CC = toK(inputs["C_C"])
    scal = {pi_.CAi: 1 / inputs["C_A"], pi_.CA: inputs["C_A"]}
    Fs = F_fn()
    fA = eval_row(r["A"], "A", rowset, Fs, scal).scale(CA)
    fB = eval_row(r["B"], "B", rowset, Fs, scal)
    fC = eval_row(r["C"], "A" if r.get("C_uses_A") else "C", rowset, Fs, scal).scale(CC * inputs["s_C"])
    return fA + fB + fC, (fA, fB, fC)


def finite_part(a, b):
    """a, b: field elements (in D, P).  Return (pole, fin, log) of a y^{3-D} + b (G1/g) y^{1-D/2} at D=4."""
    ae, be = to_expr(a), to_expr(b)
    Pser = 2 / eps - sp.pi**2 * eps / 6
    ratio = sp.series(G1_over_g.subs(D, 4 + eps), eps, 0, 3).removeO()
    expr = (ae.subs({P: Pser, D: 4 + eps}) * sp.exp(-eps * Ly)
            + be.subs({P: Pser, D: 4 + eps}) * ratio * sp.exp(-eps * Ly / 2))
    s = sp.series(expr, eps, 0, 1).removeO()
    s = sp.expand(s)
    pole = sp.simplify(s.coeff(eps, -1))
    fin0 = sp.simplify(s.coeff(eps, 0))
    log = sp.simplify(fin0.coeff(Ly, 1))
    fin = sp.simplify(fin0.subs(Ly, 0))
    return pole, fin, log


def targets_of(f):
    t = {}
    t["c_D"] = sp.factor(to_expr(f.coeff(-2, 0)))
    t["c_Dm1"] = sp.factor(to_expr(f.coeff(-2, 1)))
    t["c_Dm2"] = sp.factor(to_expr(f.coeff(-2, 2)))
    pole, fin, log = finite_part(f.coeff(-2, 3), f.coeff(-1, 1))
    t["pole"], t["fin"], t["log"] = pole, fin, log
    extra = {}
    for (m, j), v in f.t.items():
        if (m == -2 and j < 0) or (m == -1 and j < 1):
            extra[(m, j)] = sp.factor(to_expr(v))
    t["extra"] = extra
    return t


def f_from_groups(groups_kw):
    """Typo-corrected printed rows in the group layout, header -C_C (ledger T16-7)."""
    import diagnose_groups as dg
    fns = dg.printed_group_fns(**groups_kw)
    out = {}
    for op in pi_.OPERATORS:
        g = fns[op]
        out[op] = g["A_CA"].scale(dg.CA) + g["A_unit"] + g["B"] + g["C"].scale(-dg.CC)
    return out


def assemble(inputs=None):
    """Recompute all T17 targets from an inputs dictionary (default: printed rows, header sign)."""
    inputs = inputs or {}
    if inputs.get("source") == "derived":
        import corrected_rows as cr
        fs = cr.derived_f()
        return {op: targets_of(fs[op]) for op in pi_.OPERATORS}
    if "groups" in inputs:
        fs = f_from_groups(inputs["groups"])
        return {op: targets_of(fs[op]) for op in pi_.OPERATORS}
    inp = dict(pi_.DEFAULT_INPUTS)
    inp.update(inputs)
    rowset = inp.get("rows") or pi_.rows(inp.get("variant"))
    out = {}
    for op in pi_.OPERATORS:
        f, _ = f_series(op, inp, rowset)
        out[op] = targets_of(f)
    return out


PRINTED_INPUTS = dict(pi_.DEFAULT_INPUTS)
CORRECTED_INPUTS = {"source": "derived"}
TYPO_CORRECTED_PRINTED = {"groups": {"alpha_factor": 1, "XIX_C": "corrected", "XIX_glyph": 1,
                                     "gamma1_B": sp.Rational(1, 4), "eps2_yBFprime": True}}


def c_l(t):
    """finite D=4 part as [c + l ln(y/4)]/y  (unit H^4/pi^4)"""
    l = t["log"]
    return sp.nsimplify(sp.expand(sp.simplify(t["fin"] + 2 * l * sp.log(2)))), l


def corrected_outputs():
    """T17 corrected Totals (from the T16 derived rows; header -C_C; overall +kappa^2 sum_X X[f_X])."""
    import corrected_rows as cr
    fs = cr.derived_f()
    out = {}
    for op in pi_.OPERATORS:
        t = targets_of(fs[op])
        c, l = c_l(t)
        out[op] = {"c_D": t["c_D"], "c_Dm1": t["c_Dm1"], "c_Dm2": t["c_Dm2"], "c_fin": c, "l_fin": l,
                   "pole": t["pole"], "extra": t["extra"],
                   # exact-D 1/y slot: a y^{3-D} (unit U) + b y^{1-D/2} (unit U*G1/g); P = pi cot(pi D/2)
                   "a_slot": sp.factor(to_expr(fs[op].coeff(-2, 3))),
                   "b_slot": sp.factor(to_expr(fs[op].coeff(-1, 1)))}
    return out


def fmt(t):
    return ("(1/y)^D: %s | (1/y)^{D-1}: %s | (1/y)^{D-2}: %s | 1/y pole: %s | 1/y fin: %s | ln y/y: %s | extra: %s"
            % (t["c_D"], t["c_Dm1"], t["c_Dm2"], t["pole"], t["fin"], t["log"], t["extra"]))


def fmt2(t):
    c, l = c_l(t)
    return ("(1/y)^D: %s | (1/y)^{D-1}: %s | (1/y)^{D-2}: %s | 1/y pole: %s | D=4: [%s + (%s) ln(y/4)]/y | extra: %s"
            % (t["c_D"], t["c_Dm1"], t["c_Dm2"], t["pole"], c, l, t["extra"]))


if __name__ == "__main__":
    print("=== CORRECTED Totals (sequential pass): T16 derived rows, header -C_C ===")
    res = assemble(CORRECTED_INPUTS)
    for op in pi_.OPERATORS:
        print("Table %-5s f_%-6s" % (pi_.TABLE_OF[op], op), fmt2(res[op]))
    print("\n=== Printed rows with the ledger typo corrections (T16-7 -C_C, T16-8, T16-9), XIX glyph I^1, gamma1(B) 1/4 ===")
    res = assemble(TYPO_CORRECTED_PRINTED)
    for op in pi_.OPERATORS:
        print("Table %-5s f_%-6s" % (pi_.TABLE_OF[op], op), fmt2(res[op]))
    print("\n=== First draft: literal printed rows ===")
    for sC, lab in [(+1, "header sign +C_C"), (-1, "sign of (62): -C_C")]:
        res = assemble({"s_C": sC, "variant": {"XIX_C": "literal"}})
        print("--- %s, Table XIX C row literal ---" % lab)
        for op in pi_.OPERATORS:
            print("Table %-5s f_%-6s" % (pi_.TABLE_OF[op], op), fmt2(res[op]))
