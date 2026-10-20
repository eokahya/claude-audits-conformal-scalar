"""derived.py -- recompute every T22 target (the Totals of Paper B Tables XXI-XXXI).

Sequential pass: assemble({'source': 'R2'}) (T20/T21 derived rows; = CORRECTED_INPUTS, primary),
{'source': 'R1'} (paper's decomposition minimally completed), {'source': 'R3'} (unique {gamma1, gamma2,
eps2} representation of the corrected kernel), {'source': 'typofixed'}
(printed rows with the typo-corrected readings/headers) and the first-draft default (literal printed
rows and headers).  corrected_outputs() returns the corrected Totals for later tasks (T25, T26).
See corrected_rows.py for the corrected rows.

Purpose
    assemble(inputs) evaluates, for each of the eleven cross operators,
        f_op = sum_{(c, label) in header}  c * f_op(label)[X -> A, B or C]
    with the exact power-series engine (engine.py) in general D, and returns
      c_D   : coefficient of (1/y)^D         (exact in D; unit U = H^{2D-4} pi^{-D} Gamma(D/2-1)^2)
      c_Dm1 : coefficient of (1/y)^{D-1}     (exact in D; unit U)
      c_Dm2 : coefficient of (1/y)^{D-2}     (exact in D; unit U)
      a3    : coefficient of (1/y)^{D-3}     (exact in D; unit U; it becomes 1/y at D=4)
      b1    : coefficient of y^{1-D/2} from (half power) x (integer power) products (unit U*G1/g)
      pole  : the 1/(D-4) residue of the D=4 1/y slot (must vanish)
      fin   : finite D=4 coefficient of 1/y, with logs written as ln(y)   (unit H^4/pi^4)
      log   : finite D=4 coefficient of ln(y)/y                          (unit H^4/pi^4)
      extra : any other slot more singular than 1/y at D=4 (should be empty)
    The D=4 1/y slot receives a3(D) y^{3-D} and b1(D) (G1/g) y^{1-D/2}, G1/g = Gamma(D+1)/
    (Gamma(D/2+1) Gamma(D/2-1) 4^{D/2}); it is expanded at D = 4 + eps with
    pi cot(pi D/2) = 2/eps - pi^2 eps/6 + O(eps^3)   [P is the symbol for pi cot(pi D/2)].

Inputs: a dictionary like printed_inputs.DEFAULT_INPUTS:
    'C'       : {C1: ..., C2: ..., C3: ..., C4: ...}  (default (105))
    'variant' : reading switches (see printed_inputs.VARIANT_DEFAULTS)
    'rows'    : optional {op: {label: expr}} to propagate corrected rows
    'headers' : optional {op: [(coef, label), ...]} to propagate corrected headers
Equations: Paper B Tables XXI-XXXI (rows, headers), (32), (46)-(48), (105).
Expected result: see expected_output/derived.txt.   Runtime: about 1-2 min.
"""
import sympy as sp
from engine import Fn, K, toK, to_expr, F_fn, prop, evaluate, D, P, y, contains_derivative_of_integral
import printed_inputs as pi_

eps = sp.Symbol("epsilon")
Ly = sp.Symbol("L")   # ln y
G1_over_g = sp.gamma(D + 1) / (sp.gamma(D / 2 + 1) * sp.gamma(D / 2 - 1) * 4 ** (D / 2))

_ROW_CACHE = {}


def eval_row(expr, label):
    """Fn of one printed row with X -> its propagator (cached on the expression)."""
    key = (sp.srepr(expr), label)
    if key in _ROW_CACHE:
        return _ROW_CACHE[key]
    if expr == 0:
        r = Fn()
    else:
        if contains_derivative_of_integral(expr):
            raise RuntimeError("derivative acting on an integral: integration constants would matter")
        r = evaluate(expr, prop(pi_.prop_of(label)), F_fn(), {})
    _ROW_CACHE[key] = r
    return r


def f_series(op, inputs, rowset, hdrs):
    Cs = inputs["C"]
    tot = Fn()
    parts = {}
    for coef, label in hdrs[op]:
        c = toK(sp.sympify(coef).subs(Cs))
        lab_prop = "4A" if label == "delta4A" else label
        piece = eval_row(rowset[op][label], lab_prop).scale(c)
        parts[label] = piece
        tot = tot + piece
    return tot, parts


def finite_part(a, b):
    """a, b in QQ(D,P).  Return (pole, fin, log) of a y^{3-D} + b (G1/g) y^{1-D/2} at D=4, ln y form."""
    ae, be = to_expr(a), to_expr(b)
    Pser = 2 / eps - sp.pi**2 * eps / 6
    ratio = sp.series(G1_over_g.subs(D, 4 + eps), eps, 0, 3).removeO()
    expr = (ae.subs({P: Pser, D: 4 + eps}) * sp.exp(-eps * Ly)
            + be.subs({P: Pser, D: 4 + eps}) * ratio * sp.exp(-eps * Ly / 2))
    s = sp.expand(sp.series(expr, eps, 0, 1).removeO())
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
    t["a3"] = sp.factor(to_expr(f.coeff(-2, 3)))
    t["b1"] = sp.factor(to_expr(f.coeff(-1, 1)))
    pole, fin, log = finite_part(f.coeff(-2, 3), f.coeff(-1, 1))
    t["pole"], t["fin"], t["log"] = pole, fin, log
    extra = {}
    for (m, j), v in f.t.items():
        if (m == -2 and j < 0) or (m == -1 and j < 1):
            extra[(m, j)] = sp.factor(to_expr(v))
    t["extra"] = extra
    return t


CORRECTED_INPUTS = {"source": "R2"}        # primary corrected Totals (T20/T21 derived rows)
ALTERNATIVE_INPUTS = {"source": "R1"}      # paper's decomposition, minimally completed
CANONICAL_INPUTS = {"source": "R3"}        # unique {gamma1, gamma2, eps2} form of the corrected kernel
TYPO_CORRECTED_PRINTED = {"source": "typofixed"}


def assemble(inputs=None):
    """Recompute all T22 targets from an inputs dictionary (defaults: printed inputs).
    inputs['source'] in {'R1', 'R2', 'typofixed'} selects the corrected rows of corrected_rows.py."""
    if inputs and inputs.get("source") in ("R1", "R2", "R3", "typofixed"):
        import corrected_rows as cr
        tots = cr.totals(inputs["source"], inputs.get("header_override"))
        return {op: targets_of(tots[op]) for op in pi_.OPERATORS}
    inp = {"C": dict(pi_.C_PRINTED), "variant": dict(pi_.VARIANT_DEFAULTS)}
    inp.update(inputs or {})
    var = dict(pi_.VARIANT_DEFAULTS)
    var.update(inp.get("variant") or {})
    rowset = inp.get("rows") or pi_.rows(var)
    hdrs = inp.get("headers") or pi_.headers(var)
    out = {}
    for op in pi_.OPERATORS:
        f, _ = f_series(op, inp, rowset, hdrs)
        out[op] = targets_of(f)
    return out


def corrected_outputs():
    """Corrected Totals (sequential pass) for T25/T26: R1 (default) and R2, per operator:
    c_D, c_Dm1, c_Dm2, a3 (exact D, unit U), b1 (exact D, unit U G1/g), D=4 1/y as
    (c + l ln(y/4))/y [H^4/pi^4].  Coefficient functions of +kappa kappa~ (T18-1, T20-1)."""
    out = {"convention": "-iM~^2_3ptcross|normal = +kappa kappa~ sum_op op[f_op]; kappa kappa~ = (D-2) kappa^2/(8(D-1))",
           "headers": "+C1 f(1A) - C1 f(2A) - C1 f(7A) + C1 f(B) - C2 f(3A) + C3 f(3C) + C4 f(4A) - C4 f(4C) (every table)"}
    for src in ("R2", "R1", "R3"):
        res = assemble({"source": src})
        out[src] = {}
        for op in pi_.OPERATORS:
            t = res[op]
            l = t["log"]
            c4 = sp.nsimplify(sp.simplify(t["fin"] + 2 * sp.log(2) * l))
            out[src][op] = {k: t[k] for k in ("c_D", "c_Dm1", "c_Dm2", "a3", "b1", "extra")}
            out[src][op].update({"c_fin_ln_y_over_4": c4, "l_fin": l, "pole": t["pole"]})
    return out


def fmt(t):
    return ("(1/y)^D: %s | (1/y)^{D-1}: %s | (1/y)^{D-2}: %s | 1/y pole: %s | 1/y fin: %s | ln y/y: %s | extra: %s"
            % (t["c_D"], t["c_Dm1"], t["c_Dm2"], t["pole"], t["fin"], t["log"], t["extra"]))


def show(res, title):
    print("=== %s ===" % title)
    for op in pi_.OPERATORS:
        t = res[op]
        l = t["log"]
        c4 = sp.nsimplify(sp.simplify(t["fin"] + 2 * sp.log(2) * l))
        print("Table %-6s f_%-6s" % (pi_.TABLE_OF[op], op))
        print("     (1/y)^D     :", t["c_D"])
        print("     (1/y)^{D-1} :", t["c_Dm1"])
        print("     (1/y)^{D-2} :", t["c_Dm2"])
        print("     (1/y)^{D-3} :", t["a3"], "   [y^{1-D/2} half x int:", t["b1"], "]")
        print("     D=4 1/y     : pole %s; [%s + (%s) ln(y/4)]/y; more singular slots: %s" % (t["pole"], c4, l, t["extra"]))


if __name__ == "__main__":
    import time
    t0 = time.time()
    show(assemble(), "first draft: literal printed rows and headers, default readings")
    show(assemble(TYPO_CORRECTED_PRINTED), "printed rows with typo-corrected readings and headers (T20-2, T21-3)")
    show(assemble(CORRECTED_INPUTS), "SEQUENTIAL PASS, R2 = T20/T21 derived rows (PRIMARY corrected Totals)")
    show(assemble(ALTERNATIVE_INPUTS), "SEQUENTIAL PASS, R1 = corrected rows, paper's decomposition minimally completed")
    show(assemble(CANONICAL_INPUTS), "SEQUENTIAL PASS, R3 = unique {gamma1, gamma2, eps2} representation of the corrected kernel")
    print("runtime %.0f s" % (time.time() - t0))
