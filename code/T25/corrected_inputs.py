"""
corrected_inputs.py -- T25 (sequential pass): the CORRECTED inputs of T25 (corrected outputs of earlier tasks).

Purpose
    Data only.  Every corrected input that T25 uses, with its source in the ledger / corrected outputs:
      * R2: the corrected Totals of Tables XXI-XXXI (T22 corrected output (2), representation R2 = T20/T21 derived
        rows, the PRIMARY representation for localization).  Transcribed by machine from
        code/T22/expected_output/derived.txt (section "SEQUENTIAL PASS, R2"); check_inputs.py re-reads that file
        and verifies every entry when it is present.
      * R3: the unique {gamma1, gamma2, eps2} representation of the same kernel (T22 corrected output (1)),
        used only as an independent cross-check of the localization (check_R3.py).
      * the cross weight kappa kappa~ / kappa^2 = (D-2)/(8(D-1)) (T18-1) and the sign + (T20-1);
      * the explicit local term of the cross logarithm part (T19-3);
      * the hidden delta of the normal part, terms 3-6 (T18 corrected output (5)), used only as a check.

Conventions (T22)
    f_X = U [ c_Dp1 (1/y)^(D+1) + c_D (1/y)^D + c_Dm1 (1/y)^(D-1) + c_Dm2 (1/y)^(D-2) + a3 (1/y)^(D-3) ]
        + U (G1/g) [ h0 y^(-D/2) + b1 y^(1-D/2) ] + (more regular terms),
    U = H^(2D-4) pi^-D Gamma(D/2-1)^2,  G1/g = Gamma(D+1)/(Gamma(D/2+1) Gamma(D/2-1) 4^(D/2)).
    D=4 1/y slot: [c4 + l4 ln(y/4)] / y in units H^4/pi^4.
    -iM~^2_3ptcross|normal = + kappa kappa~ sum_X X[f_X]   (T18-1, T20-1).

Run:  python3 corrected_inputs.py   (prints the inputs; < 1 s)
"""
import sympy as sp

D = sp.Symbol('D')


def S(s):
    return sp.sympify(s, locals={'D': D})


SOURCE_R2 = "T22 corrected output (2): code/T22/expected_output/derived.txt, section 'SEQUENTIAL PASS, R2'"
SOURCE_R3 = "T22 corrected output (1): code/T22/expected_output/derived.txt, section 'SEQUENTIAL PASS, R3'"

R2 = {
    'alpha': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('0'),
        'a3': S('0'),
        'b1': S('0'),
        'h0': S('0'),
        'c4': S('0'), 'l4': S('0')},
    'beta1': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('(D - 6)*(D - 1)/4'),
        'a3': S('(D - 1)*(D**3 - 14*D**2 + 68*D - 104)/(32*(D - 3))'),
        'b1': S('2/(D - 2)'),
        'h0': S('0'),
        'c4': S('3/2'), 'l4': S('0')},
    'beta2': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('-(D - 2)**2/8'),
        'c_Dm2': S('-D*(D - 2)*(D - 1)/64'),
        'a3': S('-D*(D - 2)**2*(D - 1)*(D + 2)/(1024*(D - 3))'),
        'b1': S('(D - 1)/(2*D)'),
        'h0': S('0'),
        'c4': S('0'), 'l4': S('0')},
    'gamma1': {
        'c_Dp1': S('D*(D - 2)**2*(D + 1)'),
        'c_D': S('(D - 2)**2*(D**3 - 14*D**2 + 11*D + 8)/8'),
        'c_Dm1': S('(D - 2)**2*(D**4 - 27*D**3 + 110*D**2 + 188*D - 424)/128'),
        'c_Dm2': S('(D**7 - 42*D**6 + 371*D**5 - 20*D**4 - 13788*D**3 + 70976*D**2 - 132000*D + 75264)/3072'),
        'a3': S('(D**9 - 54*D**8 + 601*D**7 + 928*D**6 - 66392*D**5 + 614464*D**4 - 2828784*D**3 + 6995584*D**2 - 8557056*D + 3833856)/(98304*(D - 3))'),
        'b1': S('-(5*D**6 + 7*D**5 - 79*D**4 + 215*D**3 - 388*D**2 - 132*D + 432)/(2*D*(D - 2)*(D - 1)*(D + 2)*(D + 4))'),
        'h0': S('-(D - 2)*(D**3 + 2*D**2 - 9*D - 6)/(D*(D - 1)*(D + 2))'),
        'c4': S('-3'), 'l4': S('0')},
    'gamma2': {
        'c_Dp1': S('-D*(D - 2)**2*(D + 1)/2'),
        'c_D': S('-(D - 2)**3*(D**2 - 10*D - 5)/16'),
        'c_Dm1': S('-(D - 2)**2*(D**4 - 23*D**3 + 86*D**2 - 72*D - 64)/256'),
        'c_Dm2': S('-(D - 2)*(D**6 - 34*D**5 + 207*D**4 + 28*D**3 - 4228*D**2 + 11328*D - 6912)/6144'),
        'a3': S('-(D - 2)**2*(D**7 - 42*D**6 + 245*D**5 + 1636*D**4 - 27204*D**3 + 115856*D**2 - 195456*D + 110592)/(196608*(D - 3))'),
        'b1': S('-(D**5 + 3*D**4 - 4*D**3 + 68*D**2 - 176*D - 64)/(8*D*(D + 2)*(D + 4))'),
        'h0': S('(D - 2)*(D**3 + 2*D**2 - 9*D - 6)/(2*D*(D - 1)*(D + 2))'),
        'c4': S('0'), 'l4': S('0')},
    'gamma3': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('-(D - 2)**2*(D - 1)/4'),
        'c_Dm2': S('-D*(D - 2)**2*(D - 1)/32'),
        'a3': S('-D*(D - 2)**2*(D - 1)*(D + 2)/512'),
        'b1': S('(D - 2)*(D - 1)/(2*D)'),
        'h0': S('0'),
        'c4': S('0'), 'l4': S('0')},
    'delta': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('(D - 2)/(16*(D - 1))'),
        'a3': S('(D - 4)*(D - 2)**2/(128*(D - 3)*(D - 1))'),
        'b1': S('0'),
        'h0': S('0'),
        'c4': S('0'), 'l4': S('0')},
    'eps1': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('-(D - 3)*(D - 2)**2/(8*(D - 1))'),
        'c_Dm2': S('-(D - 2)*(D**3 - 14*D**2 + 49*D - 62)/(64*(D - 1))'),
        'a3': S('-(D - 2)*(D**5 - 24*D**4 + 149*D**3 - 574*D**2 + 952*D - 576)/(1024*(D - 3)*(D - 1))'),
        'b1': S('-2/D'),
        'h0': S('0'),
        'c4': S('5/8'), 'l4': S('0')},
    'eps2': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('(D - 2)**2/(8*(D - 1))'),
        'c_Dm2': S('-(4*D**3 - 17*D**2 + 8*D + 12)/(32*(D - 1))'),
        'a3': S('-(D - 2)*(17*D**4 - 187*D**3 + 582*D**2 - 400*D - 128)/(1024*(D - 3)*(D - 1))'),
        'b1': S('-2/(D*(D - 2))'),
        'h0': S('0'),
        'c4': S('-1/6'), 'l4': S('0')},
    'eps3': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('-(D - 6)*(D - 2)**2/(64*(D - 1))'),
        'a3': S('-D*(D - 2)**2*(D + 4)/(512*(D - 1))'),
        'b1': S('0'),
        'h0': S('0'),
        'c4': S('-1/12'), 'l4': S('0')},
    'zeta': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('0'),
        'a3': S('-(D - 2)/(32*(D - 3))'),
        'b1': S('0'),
        'h0': S('0'),
        'c4': S('-1/16'), 'l4': S('0')},
}
R3 = {
    'alpha': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('0'),
        'a3': S('0'),
        'b1': S('0'),
        'h0': S('0'),
        'c4': S('0'), 'l4': S('0')},
    'beta1': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('0'),
        'a3': S('0'),
        'b1': S('0'),
        'h0': S('0'),
        'c4': S('0'), 'l4': S('0')},
    'beta2': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('0'),
        'a3': S('0'),
        'b1': S('0'),
        'h0': S('0'),
        'c4': S('0'), 'l4': S('0')},
    'gamma1': {
        'c_Dp1': S('0'),
        'c_D': S('-D*(D - 2)**2*(D - 1)/2'),
        'c_Dm1': S('-(D - 2)**2*(D - 1)*(D**2 - 8*D + 24)/16'),
        'c_Dm2': S('-(D - 2)*(D - 1)*(D**4 - 16*D**3 + 140*D**2 - 544*D + 768)/256'),
        'a3': S('-(D - 2)**2*(D - 1)*(D**4 - 18*D**3 + 224*D**2 - 1200*D + 2304)/6144'),
        'b1': S('(D**2 - 4*D + 12)/(D*(D + 2))'),
        'h0': S('D - 2'),
        'c4': S('0'), 'l4': S('0')},
    'gamma2': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('D*(D - 4)*(D - 2)**2/32'),
        'c_Dm2': S('(D - 6)*(D - 2)*(D - 1)*(D**2 - 20*D + 48)/256'),
        'a3': S('(D - 8)*(D - 2)**2*(D - 1)*(D**3 - 38*D**2 + 192*D - 288)/(4096*(D - 3))'),
        'b1': S('-(D - 2)/2'),
        'h0': S('-(D - 2)/2'),
        'c4': S('0'), 'l4': S('0')},
    'gamma3': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('0'),
        'a3': S('0'),
        'b1': S('0'),
        'h0': S('0'),
        'c4': S('0'), 'l4': S('0')},
    'delta': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('0'),
        'a3': S('0'),
        'b1': S('0'),
        'h0': S('0'),
        'c4': S('0'), 'l4': S('0')},
    'eps1': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('0'),
        'a3': S('0'),
        'b1': S('0'),
        'h0': S('0'),
        'c4': S('0'), 'l4': S('0')},
    'eps2': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('-(D - 4)*(11*D**2 - 26*D + 16)/(64*(D - 1))'),
        'a3': S('-(D - 6)*(D - 2)*(11*D**2 - 52*D + 48)/(512*(D - 3))'),
        'b1': S('-1/(D - 2)'),
        'h0': S('0'),
        'c4': S('-1/4'), 'l4': S('0')},
    'eps3': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('0'),
        'a3': S('0'),
        'b1': S('0'),
        'h0': S('0'),
        'c4': S('0'), 'l4': S('0')},
    'zeta': {
        'c_Dp1': S('0'),
        'c_D': S('0'),
        'c_Dm1': S('0'),
        'c_Dm2': S('0'),
        'a3': S('0'),
        'b1': S('0'),
        'h0': S('0'),
        'c4': S('0'), 'l4': S('0')},
}

# ---------------------------------------------------------------------------------------------------------------
# Other corrected inputs
# ---------------------------------------------------------------------------------------------------------------
WEIGHT_KK = (D - 2) / (8 * (D - 1))         # kappa kappa~ / kappa^2 (T18-1); printed (130): kappa~^2 -> ((D-2)/(8(D-1)))^2
SIGN = 1                                    # -iM~^2_cross|normal = + kappa kappa~ sum X f_X (T20-1)
# T19-3: explicit local term of the cross log part, -iM~^2 > i kappa^2 (k/H^2) s3 H^4 a^2 delta^D, units k/H^2,
#        k = H^(D-2) Gamma(D-1)/((4pi)^(D/2) Gamma(D/2))
S_LOG = {'S3': -(D - 2) / (D - 3)}
# T18 corrected output (5): hidden delta of the normal part (terms 3+4 and 5+6, kink convention), units k/H^2, S3
HIDDEN_NORMAL_T18 = (D**2 - 2 * D + 2) / D + 1
HIDDEN_LOG_T18 = -(D - 2) / (D - 3)
# T10: allowed local divergences span{V[P1], V[P2], S3, S4}; V[P1] = S1 + (D-2) S2 + 2(D-2) S5, V[P2] = S2 + (D-2) S6
VP1 = {'S1': 1, 'S2': D - 2, 'S5': 2 * (D - 2)}
VP2 = {'S2': 1, 'S6': D - 2}
OPS = ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2', 'gamma3', 'delta', 'eps1', 'eps2', 'eps3', 'zeta']


def totals(rep='R2'):
    """{X: {k: c_k}} for the integer powers (1/y)^(D-k), k = -1, 0, 1, 2 (the divergent powers)."""
    src = R2 if rep == 'R2' else R3
    return {X: {-1: src[X]['c_Dp1'], 0: src[X]['c_D'], 1: src[X]['c_Dm1'], 2: src[X]['c_Dm2']} for X in OPS}


if __name__ == '__main__':
    for name, src in (('R2', R2), ('R3', R3)):
        print('=== %s ===' % name)
        for X in OPS:
            r = src[X]
            print('  %-7s' % X, {k: v for k, v in r.items() if v != 0})
    print('weight kappa kappa~/kappa^2 =', WEIGHT_KK, '; sign', SIGN)
    print('T19-3 local log share (units k/H^2):', S_LOG)
    print('T18 hidden delta, normal part (units k/H^2):', sp.factor(HIDDEN_NORMAL_T18))
