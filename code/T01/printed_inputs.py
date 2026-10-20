"""printed_inputs.py -- T01: printed inputs and printed targets, as sympy objects.

Purpose
    Record every printed item that task T01 uses, with its source (paper,
    equation, version, page), so that later corrections can be propagated
    mechanically through derived.assemble().  Two dictionaries:

      INPUTS   items used as inputs of the T01 derivation (printed or taken from
               the prior, verified KW07 audit).  Allowed inputs per the plan:
               A (3) = B (3) = C (1); A (4)-(6), (31); A (7) = B (7) ~ C (7);
               prior audit Ch. 1 (KW07 (I.4)-(I.6), verified) and the
               definition-sign machinery of prior Ch. 2 Task 3 (KW07 (I.168)).
      PRINTED  the printed TARGETS of T01, transcribed from page renders
               (200-400 dpi).  They are NOT used in any derivation; derived.py
               and the check scripts only compare against them.

Sources (versions)
    A = arXiv:1409.7753v2 (stamp 21 Dec 2014; PDF dated Nov 8, 2018), pages 1-5.
    B = arXiv:1704.05880v3 (stamp 6 Aug 2017; PDF dated Sep 24, 2018), pages 1-5.
    C = arXiv:1708.01831v3 (stamp 10 Jul 2018; PDF dated July 12, 2018), pages 2-5, 8.
        The T01 targets of C ((6)-(9), (57)) are not touched by the Erratum
        (Phys. Rev. D 98, 029903(E)), whose items concern the d_i (35)-(39),
        (56), (58), the normalization of Tables I and III (Appendix A), the
        captions of Tables VIII and X (Appendix D) and the acknowledgements.

Sequential pass (2026-10-19)
    T01 is layer L0 of the propagation plan and has no upstream task.  The
    corrections ledger handed to T01 was empty, so every input below is used
    as printed (or as verified in the prior KW07 audit); LEDGER_IN is empty and
    no input variant is needed.  All printed targets and inputs were re-read
    from fresh page renders in this pass (A pp. 1-5 at 150 dpi, crops of (12)
    and (15) at 300 dpi; B pp. 1-5 at 150 dpi, crops of (1) at 400 dpi and of
    (12), (14), (15) at 300 dpi; C pp. 2-4, 8 at 150 dpi and the top of p. 5
    at 200 dpi).  CONTEXT lists printed items read only to support the frame
    identification and the pointers to other tasks; they are neither inputs
    nor targets of T01.

Conventions of the encoding
    Basis of the ten O(kappa^2) structures of the conformal-coupling bracket
    (all indices of h moved with eta; d = partial derivative):
        S1 = h^{mn} d_m d^l h_{ln}       [printed: h^{mu nu} h_{lambda nu, mu}^{lambda}]
        S2 = h^{mn} d^2 h_{mn}           [h^{mu nu} h_{mu nu, lambda}^{lambda}]
        S3 = h^{mn} d_m d_n h            [h^{mu nu} h_{, mu nu}]
        S4 = d_l h_{mn} d^l h^{mn}       [h^{mu nu}_{, lambda} h_{mu nu}^{, lambda}]
        S5 = d_m h^{mn} d_n h            [h^{mu nu}_{, mu} h_{, nu}]
        S6 = d_m h^{mn} d^l h_{ln}       [h^{mu nu}_{, mu} h_{lambda nu}^{, lambda}]
        S7 = d_l h_{mn} d^m h^{ln}       [h^{mu nu}_{, lambda} h^{lambda}_{nu, mu}]
        S8 = d_m h d^m h                 [h_{, mu} h^{, mu}]
        S9 = h d^2 h                     [h h^{, mu}_{mu}]
        S10 = h d_m d_n h^{mn}           [h h^{mu nu}_{, mu nu}]
    Linear structure: R1 = d_m d_n h^{mn} - d^2 h   [printed: -h^{,mu}_mu + h^{mu nu}_{,mu nu}].
    Kinetic bracket (KW07 (I.6) form, a^{D-2} -> 1) in the basis
        K0 = eta^{mn}, K1a = h^{mn}, K1b = eta^{mn} h,
        K2a = eta^{mn} h^2, K2b = eta^{mn} h^{rs} h_{rs}, K2c = h h^{mn}, K2d = h^{mr} h_r^n.

Run
    python3 printed_inputs.py      (prints both dictionaries)
"""
import sympy as sp

D, kappa, H, eta_t = sp.symbols('D kappa H eta')
R = sp.Rational

# ----------------------------------------------------------------------------
# Sequential pass: corrections ledger entries that affect T01 inputs
# ----------------------------------------------------------------------------
LEDGER_IN = []          # empty: T01 is layer L0, no upstream task

# ----------------------------------------------------------------------------
# INPUTS of the derivation
# ----------------------------------------------------------------------------
INPUTS = {
    'kin_coeff': {
        'value': R(-1, 2),
        'meaning': 'coefficient of d_mu phi d_nu phi g^{mu nu} sqrt(-g) in L',
        'source': 'A (3) p.2 = B (3) p.2 = C (1) p.2, all versions as above'},
    'xi_coeff': {
        'value': -(D - 2) / (8 * (D - 1)),
        'meaning': 'coefficient of phi^2 R sqrt(-g) in L (i.e. -xi/2 with xi=(D-2)/(4(D-1)))',
        'source': 'A (3) p.2 = B (3) p.2 = C (1) p.2'},
    'Lambda': {
        'value': (D - 1) * H ** 2,
        'meaning': 'cosmological constant (gravity sector; not used by T01)',
        'source': 'A (3)'},
    'scale_factor': {
        'value': -1 / (H * eta_t),
        'meaning': 'a(eta) of the background ds^2 = a^2(-deta^2 + dx^2)',
        'source': 'A (4) p.2 = B (4) = C (2)'},
    'Rhat': {
        'value': D * (D - 1) * H ** 2,
        'meaning': 'background Ricci scalar (also re-derived in check_weyl_identity.py)',
        'source': 'A (31) p.5'},
    'metric_split': {
        'value': 'g_{mu nu} = a^2 (eta_{mu nu} + kappa h_{mu nu}), kappa^2 = 16 pi G',
        'source': 'A (6) p.2 = B (6) = C (3)'},
    'weyl_exponent_metric': {
        'value': sp.Integer(2),
        'meaning': 'g = Omega^p g~ with p = 2',
        'source': 'A (7) p.2 = B (7); C (7) p.2 writes g~ = Omega^{-2} g'},
    'weyl_exponent_phi': {
        'value': (2 - D) / 2,
        'meaning': 'phi = Omega^s phi~ with s = (2-D)/2',
        'source': 'A (7) p.2 = B (7); C (7): phi~ = Omega^{(D-2)/2} phi'},
    'Omega': {
        'value': 'Omega = a',
        'source': 'A text before (9), B text before (9), C text before (8)'},
    'KW07_I6_bracket': {
        'value': {'K0': 1, 'K1a': -1, 'K1b': R(1, 2),
                  'K2a': R(1, 8), 'K2b': R(-1, 4), 'K2c': R(-1, 2), 'K2d': 1},
        'meaning': 'a^{-(D-2)} sqrt(-g) g^{mu nu} for g = a^2(eta + kappa h), to O(kappa^2)',
        'source': 'KW07 (I.6), verified in prior audit ch01 (Task 1); used with a^{D-2} -> 1'},
    'KW07_I4_I5': {
        'value': 'g^{mu nu} = a^{-2}(eta - k h + k^2 h h); sqrt(-g) = a^D(1 + k h/2 + k^2 h^2/8 - k^2 hh/4)',
        'source': 'KW07 (I.4), (I.5), verified in prior audit ch01; used with a -> 1'},
    'definition_sign': {
        'value': 'Gamma[phi] = S[phi] - (1/2) int int phi M^2 phi + ..., -iM^2 = delta^2(i Gamma_1)/delta phi delta phi',
        'source': 'KW07 (I.168); prior audit ch02 Task 3 (G3), Lemma A; A (2) has the same form'},
}

# ----------------------------------------------------------------------------
# PRINTED TARGETS (comparison only)
# ----------------------------------------------------------------------------
QUAD_PRINTED = {'S1': -2, 'S2': 1, 'S3': 1, 'S4': R(3, 4), 'S5': 1, 'S6': -1,
                'S7': R(-1, 2), 'S8': R(-1, 4), 'S9': R(-1, 2), 'S10': R(1, 2)}
LIN_PRINTED = {'d_m d_n h^{mn}': 1, 'd^2 h': -1}

PRINTED = {
    'A1': {'value': {'Delta2_R': 'lim (k^3/2pi^2) 4 pi G |v|^2 ~ G H^2/(pi eps)',
                     'Delta2_h': 'lim (k^3/2pi^2) 64 pi G |u|^2 ~ 16 G H^2/pi'},
           'source': 'A (1) p.1 (literature, never used later)'},
    'A2': {'value': {'kinetic': 'd_mu(sqrt(-g) g^{mu nu} d_nu phi)',
                     'curvature': '-(1/6) R phi   [no sqrt(-g)]',
                     'kernel': '-int d^4x\' M^2(x;x\') phi(x\')',
                     'frame': 'not stated (written with g, phi: physical frame)'},
           'source': 'A (2) p.1 and the unnumbered restatement after (3), p.2 (identical)'},
    'B1': {'value': {'kinetic': 'd_mu(sqrt(-g) g^{mu nu} d_mu phi)   [index typo]',
                     'curvature': '-(1/6) R phi   [no sqrt(-g)]',
                     'kernel': '-int d^4x\' M^2(x;x\') phi(x\')'},
           'source': 'B (1) p.1'},
    'A7': {'value': {'g': 'Omega^2 g~', 'phi_exponent': (2 - D) / 2}, 'source': 'A (7) p.2 = B (7) p.2'},
    'C7': {'value': {'g~': 'Omega^{-2} g', 'phi~_exponent': (D - 2) / 2}, 'source': 'C (7) p.2'},
    'A8': {'value': 'L_Mat(phi, g) = L_Mat(phi~, g~)  [no total derivative shown]',
           'source': 'A (8) p.2 = B (8) p.2; C (6) p.2'},
    'A9': {'value': 'g~ = eta + kappa h', 'source': 'A (9) = B (9) = C (8) = A (16) = B (16)'},
    'A10': {'value': {'eta^{mn}': 1, 'h^{mn}': -1, 'h^m_r h^{rn}': 1},
            'source': 'A (10) p.3 = B (10) p.2'},
    'A11': {'value': {'1': 1, 'h': R(1, 2), 'h^2': R(1, 8), 'h^{rs}h_{rs}': R(-1, 4)},
            'source': 'A (11) p.3 = B (11) p.2'},
    'A12': {'value': {'label': 'R~', 'linear': LIN_PRINTED, 'quadratic': QUAD_PRINTED},
            'source': 'A (12) p.3; B (12) p.3 identical (same ten O(kappa^2) terms)'},
    'A13': {'value': '-iM^2_3pt(x;x\') = < i dS/dphi(x) i dS/dphi(x\') >_0',
            'source': 'A (13) p.3; B (13) p.3 (first line)'},
    'A14': {'value': '-iM^2_4pt(x;x\') = < i d^2S/dphi(x)dphi(x\') >_0',
            'source': 'A (14) p.3; B (13) p.3 (second line)'},
    'A15': {'value': {'prefactor': -(D - 2) / (8 * (D - 1)), 'linear': LIN_PRINTED,
                      'quadratic': QUAD_PRINTED, 'object': 'phi~^2 R~ sqrt(-g~)'},
            'source': 'A (15) p.3; B (15) p.3 identical'},
    'A22': {'value': {'coupling': (D - 2) * kappa / (8 * (D - 1)), 'form': '-kappa~ phi^2 (-d^2 h + d_m d_n h^{mn})'},
            'source': 'A (22) p.4; B (19) p.4; kappa~ defined after A (19) and after B (19)'},
    'A28': {'value': {'coupling': kappa, 'form': '-(1/2) kappa d_m phi d_n phi (-h^{mn} + (1/2) eta^{mn} h)'},
            'source': 'A (28) p.5; B (21) p.4'},
    'B14': {'value': {'K0': 1, 'K1a': -1, 'K1b': R(1, 2),
                      'K2a': R(1, 8), 'K2b': R(-1, 4), 'K2c': R(-1, 2), 'K2d': 1},
            'source': 'B (14) p.3'},
    'C9': {'value': {'kinetic': 'd_mu(sqrt(-g~) g~^{mu nu} d_nu) phi~',
                     'curvature': '-(1/6) phi~ R~   [no sqrt(-g~)]',
                     'kernel': '-int d^4x\' M^2(x;x\') phi~(x\')'},
           'source': 'C (9) p.2'},
    'C57': {'value': {'phi': 'phi~/a', 'u': 'u~/a'}, 'source': 'C (57) p.8 (D = 4)'},
}


# ----------------------------------------------------------------------------
# CONTEXT (read for the frame identification and the pointers; not T01 targets)
# ----------------------------------------------------------------------------
CONTEXT = {
    'A23-A26': {'value': '(23)-(25): -iM^2_3pt = < sum_{a,b} i dS_3a/dphi(x) i dS_3b/dphi(x\') >_0 with '
                         'dS_3a/dphi = -kappa~[-2 phi d^2 h], dS_3b/dphi = -kappa~[2 phi d_m d_n h^{mn}]; '
                         '(26) prints the prefactor -kappa~^2 i Delta_cf {...}',
                'source': 'A (23)-(26) p.4 (owner T04)'},
    'A27': {'value': "i Delta_cf(x;x') = < phi(x) phi(x') >_0  (phi = rescaled field)", 'source': 'A (27) p.5 (owner T02)'},
    'A29': {'value': 'cross terms: conformal vertex at x, kinetic vertex at x\' only', 'source': 'A (29) p.5 (owner T18)'},
    'B22text': {'value': "i Delta_cf = < phi phi' >_0 = (aa')^{D/2-1} F(y)", 'source': 'text after B (22) p.4'},
    'B26-B27': {'value': 'dS_K3c/dphi(x\') = -kappa~ d\'_m[d\'_n phi h^{mn}], dS_K3d/dphi(x\') = (kappa~/2) d\'_m[d\'^m phi h] '
                         '(coupling kappa~, while B (21) has kappa)',
                'source': 'B (26)-(27) p.5 (owner T18)'},
    'B29': {'value': 'g^ = eta, R^ = 0 (rescaled-frame background)', 'source': 'B (29) p.5 (owner T02)'},
    'B32': {'value': "i Delta_cf = Gamma(D/2-1)/(4 pi)^{D/2} (4/Dx^2)^{D/2-1} = (aa')^{D/2-1} F(y)",
            'source': 'B (32) p.5 (owner T02)'},
    'C19-C20': {'value': "Gamma[phi~+, phi~-] = S[phi~+] - S[phi~-] - (1/2) int int phi~_a M^2_{ab} phi~_b; "
                         "(20) = (9) with M^2 -> M^2_{++} + M^2_{+-} (rescaled frame)",
                'source': 'C (19)-(20) p.4 (owner T29)'},
    'C24-C26': {'value': "d^2 Phi~_1 - int M^2_1 Phi~_0 = 0;  (-d_eta^2 - k^2) u~_1 = int d eta' u~_0 int d^3x' M^2_1 e^{ik.(x'-x)}",
                'source': 'C (24), (26) p.4 (owner T29)'},
    'C27': {'value': "[d_t^2 + 3H d_t + k^2/a^2] u~_1 = -(1/a^2) int d eta' u~_0 int d^3x' M^2_1 e^{ik.(x'-x)}",
            'source': 'C (27) p.5 (owner T29)'},
    'B2': {'value': 'u_0(t,k) = sqrt(1/2k) exp[-ik int_{t_i}^t dt\'/a(t\')]/a(t)', 'source': 'B (2) p.1'},
}


if __name__ == '__main__':
    print('LEDGER_IN (corrections ledger entries affecting T01 inputs):', LEDGER_IN, ' -> all inputs as printed')
    print('INPUTS used by T01:')
    for k, v in INPUTS.items():
        print(f'  {k:22s} = {v["value"]}   [{v["source"]}]')
    print('\nPRINTED targets (comparison only):')
    for k, v in PRINTED.items():
        print(f'  {k:5s} = {v["value"]}   [{v["source"]}]')
    print('\nCONTEXT (read for the frame identification and the pointers; not T01 targets):')
    for k, v in CONTEXT.items():
        print(f'  {k:8s} = {v["value"]}   [{v["source"]}]')
