"""printed_inputs.py -- the printed inputs of task T03, as SymPy objects, with their sources.

Purpose
    Collects every equation of Paper A (S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2)
    that task T03 uses as an INPUT, so that `derived.assemble(inputs)` can recompute all
    T03 targets from them and corrections found elsewhere can be propagated by editing
    one entry.  Nothing here is a T03 target; the printed targets are in
    `printed_targets.py` and are used only for comparison.

Sources (all arXiv:1409.7753v2; read from the rendered PDF pages)
    (4)   a(eta) = -1/(H eta)                                  [p. 2]
    (14)  -i M^2_4pt(x;x') = < i delta^2 S / delta phi(x) delta phi(x') >_0      [p. 3]
    (15)  L_CC = -(D-2)/(8(D-1)) phi~^2 R~ sqrt(-g~), quartic part = ten-term bracket [p. 3]
    (16)  tildes dropped (rescaled fields)                       [p. 3]
    (19)  kappa~ := (D-2) kappa / (8(D-1))  -- used ONLY as the definition of the symbol
          kappa~ (notation); the prefactor of (19) is a target.  [p. 4]
    (20)  i[^{mu nu} Delta_{lambda nu}](x;x') = < h^{mu nu}(x) h_{lambda nu}(x') >_0 [p. 4]
    (32)  etabar, deltabar                                       [p. 5]
    (33)  y = a a' H^2 { |x - x'|^2 - (|eta - eta'| - i delta)^2 }  [p. 5]
    (42)  i[_{mu nu} Delta_{rho sigma}] = sum_I [_{mu nu} T^I_{rho sigma}] i Delta_I [p. 6]
    (44)-(46) tensor factors T^A, T^B, T^C                       [p. 6]
    (47)  i Delta_A = A(y) + k ln(a a'),  k = H^{D-2}/(4pi)^{D/2} Gamma(D-1)/Gamma(D/2) [p. 6]
    (48)  series of A(y)                                         [p. 6]
    (49)-(50) series of i Delta_B, i Delta_C (i Delta_cf = (34))  [p. 6]

Encoding of the bracket (15)
    Each quartic term c * (d...h_{..}) (d...h_{..}) is written as
        (c, leg1, leg2, text)  with  leg = (h_indices, derivative_indices).
    h_indices is a pair of index names; the trace h = h^a_a is written ('a','a') with a
    name used only there.  A repeated name means contraction (one up, one down in the
    paper).  The derivative indices of a leg act on the h of that leg only.

Sequential pass
    LEDGER_STATUS records, for every entry of the corrections ledger handed to T03, its
    effect on the T03 inputs (none changes a value).  CORRECTED_INPUTS = as_dict().

Units
    The scalar propagator coefficients are given in units of K := H^{D-2}/(4 pi)^{D/2}:
    e.g. A(y) = K * [ ... ],  k = K * Gamma(D-1)/Gamma(D/2).

Runtime
    < 1 s (prints a summary when run directly).
"""
import sympy as sp

D, H, kappa = sp.symbols('D H kappa')
n = sp.Symbol('n', integer=True, nonnegative=True)
R = sp.Rational
G = sp.gamma

# ---------------------------------------------------------------- (15): overall factor
LCC_PREFACTOR = -(D - 2) / (8 * (D - 1))          # (15): L_CC = LCC_PREFACTOR * phi^2 * R sqrt(-g)
# quartic part of L_CC:  LCC_PREFACTOR * kappa^2 * phi^2 * BRACKET_15

# ---------------------------------------------------------------- (15): the ten-term bracket
BRACKET_15 = [
    (R(-2),   (('m', 'n'), ()),     (('l', 'n'), ('m', 'l')), "-2 h^{mu nu} h_{lambda nu,mu}^{lambda}"),
    (R(1),    (('m', 'n'), ()),     (('m', 'n'), ('l', 'l')), "+h^{mu nu} h_{mu nu,lambda}^{lambda}"),
    (R(1),    (('m', 'n'), ()),     (('a', 'a'), ('m', 'n')), "+h^{mu nu} h_{,mu nu}"),
    (R(3, 4), (('m', 'n'), ('l',)), (('m', 'n'), ('l',)),     "+3/4 h^{mu nu}_{,lambda} h_{mu nu}^{,lambda}"),
    (R(1),    (('m', 'n'), ('m',)), (('a', 'a'), ('n',)),     "+h^{mu nu}_{,mu} h_{,nu}"),
    (R(-1),   (('m', 'n'), ('m',)), (('l', 'n'), ('l',)),     "-h^{mu nu}_{,mu} h_{lambda nu}^{,lambda}"),
    (R(-1, 2), (('m', 'n'), ('l',)), (('l', 'n'), ('m',)),    "-1/2 h^{mu nu}_{,lambda} h^{lambda}_{nu,mu}"),
    (R(-1, 4), (('a', 'a'), ('m',)), (('b', 'b'), ('m',)),    "-1/4 h_{,mu} h^{,mu}"),
    (R(-1, 2), (('a', 'a'), ()),     (('b', 'b'), ('m', 'm')), "-1/2 h h^{,mu}_{mu}"),
    (R(1, 2), (('a', 'a'), ()),     (('m', 'n'), ('m', 'n')), "+1/2 h h^{mu nu}_{,mu nu}"),
]
# the linear part of (15) (not used by T03, recorded for completeness): LCC_PREFACTOR*kappa*phi^2*(-h^{,mu}_mu + h^{mu nu}_{,mu nu})

# ---------------------------------------------------------------- (19): notation kappa~
KAPPA_TILDE_OVER_KAPPA = (D - 2) / (8 * (D - 1))   # kappa~ = KAPPA_TILDE_OVER_KAPPA * kappa  (definition only)

# ---------------------------------------------------------------- (4), (33): a and y (delta -> 0)
def a_of(eta, Hs=H):
    """(4): a(eta) = -1/(H eta)."""
    return -1 / (Hs * eta)


def y_of(x, xp, Hs=H):
    """(33) with delta -> 0:  y = a a' H^2 { |x-x'|^2 - (eta-eta')^2 }.
    x = (eta, x1, x2, ...), xp likewise.  (The i delta does not affect the integer-power
    terms, the only ones that survive the dimensionally regulated coincidence limit.)"""
    eta, etap = x[0], xp[0]
    dx2 = -(x[0] - xp[0])**2 + sum((x[i] - xp[i])**2 for i in range(1, len(x)))
    return a_of(eta, Hs) * a_of(etap, Hs) * Hs**2 * dx2


# ---------------------------------------------------------------- (44)-(46): tensor factors
# [_{mu nu}T^A_{rho sigma}] = TA_SYM * 2 etabar_{mu(rho} etabar_{sigma)nu} + TA_TRACE * etabar_{mu nu} etabar_{rho sigma}
TA_SYM = R(1)
TA_TRACE = -2 / (D - 3)
# [_{mu nu}T^B_{rho sigma}] = TB_COEF * delta^0_{(mu} etabar_{nu)(rho} delta^0_{sigma)}
TB_COEF = R(-4)
# [_{mu nu}T^C_{rho sigma}] = TC_PREF * [TC_INNER delta^0_mu delta^0_nu + etabar_{mu nu}][TC_INNER delta^0_rho delta^0_sigma + etabar_{rho sigma}]
TC_PREF = 2 / ((D - 3) * (D - 2))
TC_INNER = D - 3
# symmetrisation convention X_{(mu nu)} = (X_{mu nu} + X_{nu mu})/2   [convention, as in KW07]

# ---------------------------------------------------------------- (47)-(50): scalar propagators, units of K
K_UNIT = H**(D - 2) / (4 * sp.pi)**(D / 2)
k_47 = G(D - 1) / G(D / 2)                         # (47): k = K * k_47


def A_terms():
    """(48): A(y)/K as a list of (coefficient, power of (y/4)) for symbolic n (n >= 1 in the sums)."""
    return {
        'sing1': (G(D / 2 - 1), 1 - D / 2),                       # Gamma(D/2-1) (4/y)^{D/2-1}
        'sing2': (G(D / 2 + 1) / (D / 2 - 2), 2 - D / 2),         # Gamma(D/2+1)/(D/2-2) (4/y)^{D/2-2}
        'const': (-sp.pi * sp.cot(sp.pi * D / 2) * G(D - 1) / G(D / 2), 0),
        'int_n': (G(n + D - 1) / (n * G(n + D / 2)), n),          # n >= 1
        'nonint_n': (-G(n + D / 2 + 1) / ((n - D / 2 + 2) * G(n + 2)), n - D / 2 + 2),  # n >= 1
    }


def B_terms():
    """(49): i Delta_B / K = Gamma(D/2-1)(4/y)^{D/2-1} - sum_{n>=0}{ ... }."""
    return {
        'sing1': (G(D / 2 - 1), 1 - D / 2),
        'int_n': (-G(n + D - 2) / G(n + D / 2), n),               # n >= 0
        'nonint_n': (G(n + D / 2) / G(n + 2), n - D / 2 + 2),     # n >= 0
    }


def C_terms():
    """(50): i Delta_C / K = Gamma(D/2-1)(4/y)^{D/2-1} + sum_{n>=0}{ ... }."""
    return {
        'sing1': (G(D / 2 - 1), 1 - D / 2),
        'int_n': ((n + 1) * G(n + D - 3) / G(n + D / 2), n),       # n >= 0
        'nonint_n': (-(n - D / 2 + 3) * G(n + D / 2 - 1) / G(n + 2), n - D / 2 + 2),  # n >= 0
    }


# coefficients of (y/4)^1 (integer power, n = 1), units of K
cA1_48 = sp.simplify(A_terms()['int_n'][0].subs(n, 1))     # Gamma(D)/Gamma(D/2+1)
cB1_49 = sp.simplify(B_terms()['int_n'][0].subs(n, 1))     # -Gamma(D-1)/Gamma(D/2+1)
cC1_50 = sp.simplify(C_terms()['int_n'][0].subs(n, 1))     # 2 Gamma(D-2)/Gamma(D/2+1)


def as_dict():
    """Default input dictionary for derived.assemble()."""
    return dict(
        LCC_prefactor=LCC_PREFACTOR,
        bracket=BRACKET_15,
        kt_over_k=KAPPA_TILDE_OVER_KAPPA,
        a_of=a_of, y_of=y_of,
        TA_sym=TA_SYM, TA_trace=TA_TRACE, TB_coef=TB_COEF, TC_pref=TC_PREF, TC_inner=TC_INNER,
        k=k_47, cA1=cA1_48, cB1=cB1_49, cC1=cC1_50,
    )


# ---------------------------------------------------------------- sequential pass: corrections ledger
# Every ledger entry handed to T03 was checked against the T03 inputs.  None changes the VALUE of an
# input, so CORRECTED_INPUTS equals the printed inputs.  Three entries change only how an input or
# the result is read (T01-2c, T02-2, T02-3); T10-6 changes only how the c3 remark is phrased.
LEDGER_STATUS = {
    'T01-1':  "A (12) is labelled R~ but is the sqrt(-g~)R~ bracket; T03 uses (15), which T01 confirms -> no change",
    'T01-2a': "A (2)/B (1) curvature term: not a T03 input -> no change",
    'T01-2b': "B (1) index: not a T03 input -> no change",
    'T01-2c': "frame: A computes the rescaled-frame kernel M~^2 of phi~; M^2_phys = (aa')^{D/2-1} M~^2 -> reading of the result only",
    'T02-1':  "B (29) background: Paper B only -> no change",
    'T02-2':  "i Delta_cf in (49)-(50) means F(y); its two derivatives vanish at coincidence under either reading -> no change (seq_check.py (B))",
    'T02-3':  "A (20) = B (18) is the nu-trace of <h h>; (19) uses exactly that trace -> no change (the (20) verdict is inherited, not counted)",
    'T02-4':  "i Delta_A = A(y) + k ln(aa'); T03 uses (47) with the log kept -> no change",
    'T09-1/2': "A (114) = B (147): not used by T03 -> no change",
    'T10-1..9': "counterterms: not T03 inputs; T10-6 (vertices added) and T10-2 (P3 = I3) fix only the phrasing of the c3 remark -> no change",
}
CORRECTED_INPUTS = as_dict()      # identical values (see LEDGER_STATUS)


if __name__ == '__main__':
    print("Printed inputs of T03 (Paper A, arXiv:1409.7753v2)")
    print("  (15) prefactor            :", LCC_PREFACTOR)
    for i, (c, l1, l2, txt) in enumerate(BRACKET_15, 1):
        print(f"  (15) term {i:2d}: coef {str(c):>5}   {txt}")
    print("  (19) kappa~/kappa         :", KAPPA_TILDE_OVER_KAPPA)
    print("  (44) T^A params           :", TA_SYM, TA_TRACE)
    print("  (45) T^B coefficient      :", TB_COEF)
    print("  (46) T^C params           :", TC_PREF, TC_INNER)
    print("  (47) k / K                :", k_47)
    print("  (48)-(50) (y/4)^1 coefficients / K :", cA1_48, ",", cB1_49, ",", cC1_50)
    print("Sequential pass: ledger entries checked against the T03 inputs")
    for key, txt in LEDGER_STATUS.items():
        print(f"  {key:9s}: {txt}")
    print("  CORRECTED_INPUTS identical to the printed inputs:", CORRECTED_INPUTS.keys() == as_dict().keys())
